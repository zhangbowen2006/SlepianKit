"""Check the shipped streaming CLI against an independent dense SciPy analysis."""
import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import platform
import subprocess
import tempfile
from time import perf_counter

import numpy as np
import scipy
from scipy.signal import csd
from scipy.signal.windows import dpss

from ndbc_sample import CSV, EPOCH, FIELDS, INTERVAL, ROOT, STOP, URL

SHA = "81b761d4d50c0e93d9697c4854814da0244d0791a6ea06544a77e83c6d5f4fd0"
FS, FRAME, HOP, NFFT, NW, K = 1 / INTERVAL, 256, 64, 256, 2.5, 4
BLOCKS = (1, 37, 256, 1021)
MODULUS = 1_000_000_007
ATOL, RTOL = 2e-9, 2e-8  # Same tolerances as the pre-existing matrix oracle.


def observations():
    raw = CSV.read_bytes().replace(b"\r\n", b"\n")
    if hashlib.sha256(raw).hexdigest() != SHA:
        raise ValueError("unexpected NDBC sample; compare it with tools/ndbc_sample.py --fetch")
    reader = csv.reader(io.StringIO(raw.decode("ascii")))
    if tuple(next(reader)) != FIELDS:
        raise ValueError("NDBC channel order changed")
    # This independent batch reference deliberately uses random access and a
    # dense grid. It does not call the production timestamp or window code.
    size = (STOP - EPOCH) // INTERVAL
    grid = np.full((size, len(FIELDS)-1), np.nan, dtype=np.float64)
    present = np.zeros(size, dtype=bool)
    previous = -1
    for row in reader:
        tick, offset = divmod(int(row[0]) - EPOCH, INTERVAL)
        if offset or not previous < tick < size or len(row) != len(FIELDS):
            raise ValueError(f"unexpected observation at {row[0]}")
        grid[tick] = [float(field) if field else np.nan for field in row[1:]]
        present[tick] = True
        previous = tick
    valid = np.isfinite(grid).all(axis=1)
    invalid = present & ~valid
    starts = np.arange(0, size - FRAME + 1, HOP)
    indices = starts[:, None] + np.arange(FRAME)
    has_gap = ~present[indices].all(axis=1)
    has_invalid = invalid[indices].any(axis=1)
    accepted = ~(has_gap | has_invalid)
    counts = {
        "rows": int(present.sum()), "missing_ticks": int((~present).sum()),
        "invalid_rows": int(invalid.sum()), "accepted": int(accepted.sum()),
        "rejected": int((~accepted).sum()), "tail": int(size - starts[-1] - FRAME),
        "accepted_start_mod": int(starts[accepted].sum()) % MODULUS,
    }
    edges = np.diff(np.r_[False, ~present, False].astype(int))
    gaps = [{"start_tick": int(a), "length": int(b-a)}
            for a, b in zip(np.flatnonzero(edges == 1), np.flatnonzero(edges == -1))]
    extra = {
        "grid_ticks": size, "usable_rows": int(valid.sum()), "gaps": gaps,
        "invalid_field_counts": dict(zip(FIELDS[1:], np.isnan(grid[present]).sum(axis=0).tolist())),
        "valid_zero_wind_rows": int(np.count_nonzero(valid & (grid[:, 0] == 0))),
        "windows_gap_only": int(np.count_nonzero(has_gap & ~has_invalid)),
        "windows_invalid_only": int(np.count_nonzero(has_invalid & ~has_gap)),
        "windows_both": int(np.count_nonzero(has_gap & has_invalid)),
        "accepted_start_ticks": starts[accepted].tolist(),
    }
    if not present[0] or not present[-1]:
        raise ValueError("the quarter no longer spans the expected clock endpoints")
    return grid[indices[accepted]], counts, extra


def reference(frames):
    windows, weights = dpss(FRAME, NW, K, sym=True, norm=2, return_ratios=True)
    pairs = {}
    for i in range(frames.shape[2]):
        for j in range(i, frames.shape[2]):
            individual = []
            for taper in windows:
                freq, density = csd(frames[:, :, i], frames[:, :, j], fs=FS, window=taper,
                                    nperseg=FRAME, noverlap=0, nfft=NFFT, detrend="constant",
                                    scaling="density", return_onesided=True, axis=-1)
                individual.append(density)
            # Each accepted frame contributes equal weight. Within a frame
            # each taper is weighted by its independently computed ratio.
            pairs[i, j] = np.average(individual, axis=0, weights=weights).mean(axis=0)
    return freq, pairs


def invoke(source, block, counts):
    args = ["node", "tools/stream.mjs", str(source), "--fs", str(FS), "--epoch", str(EPOCH),
            "--frame", str(FRAME), "--hop", str(HOP), "--nfft", str(NFFT), "--nw", str(NW),
            "--k", str(K), "--block", str(block)]
    tic = perf_counter()
    run = subprocess.run(args, cwd=ROOT, capture_output=True, encoding="utf8", timeout=120)
    wall_ms = (perf_counter() - tic) * 1000
    if run.returncode:
        raise RuntimeError(f"stream CLI exited {run.returncode}: {run.stderr[-1000:]}")
    data = json.loads(run.stdout)
    actual = data["report"]
    for key, expected in {**counts, "buffer_capacity": FRAME, "channels": len(FIELDS) - 1,
                          "nfft": NFFT, "max_block": block}.items():
        if actual[key] != expected:
            raise AssertionError(f"block {block}: {key}={actual[key]}, expected {expected}")
    if not 0 < actual["peak_buffered"] <= FRAME:
        raise AssertionError("invalid streaming buffer high-water mark")
    stats = {"block": block, "peak_buffered": actual["peak_buffered"],
             "elapsed_ms": data["elapsed_ms"], "wall_ms": round(wall_ms, 3),
             "peak_rss_bytes": data["peak_rss_bytes"]}
    if any(not math.isfinite(v) or v <= 0 for v in stats.values()):
        raise AssertionError("invalid measured runtime or resource usage")
    return data, stats


def compare(data, freq, pairs):
    actual_freq = np.asarray(data["frequencies"], dtype=float)
    if actual_freq.shape != freq.shape or not np.isfinite(actual_freq).all():
        raise AssertionError("wrong number of frequencies or invalid grid")
    np.testing.assert_allclose(actual_freq, freq, rtol=2e-14, atol=1e-18)
    observed = {(p["i"], p["j"]): p for p in data["pairs"]}
    if len(observed) != len(data["pairs"]) or observed.keys() != pairs.keys():
        raise AssertionError("duplicate, missing, or unexpected channel pair")
    errors = {}
    values = []
    largest_fraction = 0.0
    for (i, j), target in pairs.items():
        pair_errors = {}
        for name in ("real", "imag"):
            arr = np.asarray(observed[i, j][name], dtype=float)
            expected = getattr(target, name)
            if arr.shape != expected.shape or not np.isfinite(arr).all():
                raise AssertionError(f"invalid values for ({i},{j}) {name}")
            np.testing.assert_allclose(arr, expected, atol=ATOL, rtol=RTOL,
                                       err_msg=f"cross-spectrum ({i},{j}) {name}")
            difference = np.abs(arr-expected)
            pair_errors[name] = float(np.max(difference))
            fraction = float(np.max(difference/(ATOL + RTOL*np.abs(expected))))
            largest_fraction = max(largest_fraction, fraction)
            values.append(arr)
        errors[f"{i},{j}"] = pair_errors
    return np.stack(values), errors, largest_fraction


def physical_readout(data):
    """Read the wind/pressure pair from the actual upper triangle at bin 2."""
    pairs = {(p["i"], p["j"]): p for p in data["pairs"]}
    power_wind = pairs[0, 0]["real"][2]
    power_pressure = pairs[1, 1]["real"][2]
    cross = complex(pairs[0, 1]["real"][2], pairs[0, 1]["imag"][2])
    return {"bin": 2, "frequency_hz": 2*FS/NFFT,
            "wind_pressure_real": cross.real, "wind_pressure_imag": cross.imag,
            "coherence": float(abs(cross)**2/(power_wind*power_pressure)),
            "phase_rad": float(np.angle(cross))}


def stress(counts, freq, pairs):
    # A short explicit gap at each join places the next quarter back on the
    # window lattice. Therefore every window at a join must be rejected, and
    # the expected aggregate remains that of one copy (up to roundoff).
    copies = 8
    size = (STOP-EPOCH) // INTERVAL
    stride = math.ceil(size/HOP)*HOP
    if stride <= size:
        raise ValueError("stress fixture requires a gap between copies")
    total = (copies-1)*stride + size
    expected = {k: copies*counts[k] for k in ("rows", "invalid_rows", "accepted")}
    offsets = sum(copy*stride for copy in range(copies))
    expected["accepted_start_mod"] = (
        copies*counts["accepted_start_mod"] + offsets*counts["accepted"]
    ) % MODULUS
    expected.update(missing_ticks=copies*counts["missing_ticks"] + (copies-1)*(stride-size),
                    rejected=1 + (total-FRAME)//HOP - expected["accepted"], tail=(total-FRAME)%HOP)
    with tempfile.TemporaryDirectory(dir=ROOT/"_build", prefix="synthetic-repeat-") as folder:
        path = Path(folder)/"repeat.csv"
        with path.open("w", encoding="ascii", newline="") as out:
            out.write(",".join(FIELDS) + "\n")
            for copy in range(copies):
                with CSV.open(encoding="ascii") as src:
                    next(src)
                    for line in src:
                        stamp, rest = line.split(",", 1)
                        out.write(f"{int(stamp) + copy*stride*INTERVAL},{rest}")
        result, stats = invoke(path, 256, expected)
        _, errors, fraction = compare(result, freq, pairs)
    return {"source": "synthetic repetition with inserted gaps", "copies": copies,
            "inserted_ticks_per_join": stride-size, "counts": expected, "measurement": stats,
            "max_abs_numerical_error": max(max(v.values()) for v in errors.values()),
            "max_fraction_of_allowed_error": fraction}


def run(prepare):
    frames, counts, extra = observations()
    freq, pairs = reference(frames)
    summary = {
        "source": URL, "csv_sha256_lf": SHA, "station": "NOAA/NWS NDBC 41001",
        "sample": "observed 2023 Q2, original missing timestamps and field codes",
        "config": {"columns": FIELDS, "epoch_unix_s": EPOCH, "fs_hz": FS, "frame": FRAME,
                   "hop": HOP, "nfft": NFFT, "nw": NW, "k": K},
        "expected": counts, "audit": extra, "reference": "scipy.signal.csd per frame and DPSS taper",
        "scipy": scipy.__version__, "numpy": np.__version__, "frequency_bins": len(freq),
        "absolute_tolerance": ATOL, "relative_tolerance": RTOL,
    }
    if prepare:
        return summary
    subprocess.run(["moon", "build", "--release", "--target", "js", "--deny-warn"],
                   cwd=ROOT, check=True, timeout=180)
    runs = []
    first = None
    for block in BLOCKS:
        data, stats = invoke(CSV, block, counts)
        matrix, errors, fraction = compare(data, freq, pairs)
        if first is None:
            first = matrix
            summary["max_abs_error_by_pair"] = errors
            summary["max_abs_error"] = max(max(v.values()) for v in errors.values())
            summary["max_fraction_of_allowed_error"] = fraction
            summary["scalars_per_run"] = int(first.size)
            summary["wind_pressure"] = physical_readout(data)
        else:
            np.testing.assert_array_equal(first, matrix, err_msg="different results across input block sizes")
        runs.append(stats)
    summary.update(pass_by_block=True, observations=runs, synthetic_stress=stress(counts, freq, pairs),
                   node=subprocess.check_output(["node","--version"], encoding="ascii").strip(),
                   platform=platform.system() + " " + platform.machine())
    summary["pass"] = True
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--report", type=Path)
    parser.add_argument("--prepare", action="store_true", help="only compute the offline SciPy reference")
    opts = parser.parse_args()
    if opts.prepare and opts.report:
        parser.error("--prepare omits MoonBit verification and cannot emit an acceptance report")
    output = json.dumps(run(opts.prepare), indent=2, allow_nan=False)
    if opts.report:
        opts.report.write_text(output + "\n", encoding="utf8", newline="\n")
    print(output)

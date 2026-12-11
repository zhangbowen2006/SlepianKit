#!/usr/bin/env python3
"""Validate the compiled Wasm API against independently generated SciPy results.

Run from any directory after building the Wasm bridge. Synthetic records are
generated here, never by the library under test. No fixture download is needed.
The program reads the actual Wasm result through tools/dump.mjs over JSON and
exits with 0 on success or 1 on a comparison/bridge failure.
"""

import argparse
import json
from pathlib import Path
import platform
import subprocess
import sys

import numpy as np
import scipy
from scipy.signal import periodogram
from scipy.signal.windows import dpss


ROOT = Path(__file__).resolve().parents[1]
FIELDS = ("frequencies", "vectors", "ratios", "density", "dof")
SEED = 20261211


def cases():
    """Parameters deliberately include odd N, zero padding and endpoints."""
    rng = np.random.default_rng(SEED)
    yield "minimum-length", "Two unequal samples, no centering", [2.0, -0.25], 11., .45, 1, 2, "equal", False
    yield "constant-centered", "Exactly representable constant", [7.] * 17, 12., 2., 4, 32, "adaptive", True
    yield "nyquist", "Alternating signs at the Nyquist frequency with a DC offset", 7 + (-1.) ** np.arange(64), 64., 2.25, 5, 64, "equal", False
    yield "pulse", "Unit impulse near the left edge", np.eye(1, 127, 9)[0], 800., 2.75, 7, 256, "eigen", False
    x = rng.standard_normal(97)
    x[1:] += .6 * x[:-1].copy()
    for mode in ("equal", "eigen", "adaptive"):
        yield f"colored-{mode}", "Seeded moving-average noise with offset, identical input for all modes", x + 3.5, 127.5, 2., 6, 256, mode, True
    n = np.arange(311)
    tone = 1.6 * np.sin(.39 * n) + .25 * np.cos(.43 * n) + .18 * rng.standard_normal(len(n))
    yield "tones", "Two off-grid tones and a seeded broadband component", tone, 500., 3.5, 6, 1024, "adaptive", True
    chirp = np.cos(.0007 * n**2 + .017 * n) + 4 + .2 * rng.standard_normal(len(n))
    yield "chirp", "Quadratic phase with DC retained", chirp, 96., 2.5, 5, 512, "adaptive", False
    yield "single-taper", "Gaussian noise with one adaptive taper", rng.normal(size=63), 48000., 1.5, 1, 64, "adaptive", False
    yield "many-tapers", "Thirty-two tapers, including low-concentration orders", rng.normal(size=129), 2000., 13.5, 32, 256, "eigen", True
    yield "maximum-padding", "Short record on the maximum supported Fourier grid", rng.normal(size=113), 128., 2., 3, 65536, "equal", True
    yield "maximum-record", "8192 Gaussian samples at the supported record limit", rng.normal(size=8192), 200., 3.5, 6, 8192, "adaptive", True


def reference(samples, fs, nw, k, nfft, mode, demean):
    x = np.asarray(samples, dtype=np.float64)
    if demean:
        x = x - x.mean()
    windows, lam = dpss(len(x), nw, Kmax=k, sym=True, norm=2, return_ratios=True)
    # SciPy's periodogram handles one-sided normalization, edge bins and
    # scaling to Hz. Specify detrend=False because centering has already run.
    periods = []
    for window in windows:
        f, p = periodogram(x, fs=fs, window=window, nfft=nfft,
                           detrend=False, return_onesided=True, scaling="density")
        periods.append(p)
    psd = np.array(periods)
    fold = np.full(len(f), 2.0)
    fold[[0, -1]] = 1.0
    iterations = 0
    converged = True
    if mode == "adaptive":
        # Thomson fixed point. Work in unfolded power per cycle/sample so
        # local spectral power and the broadband noise floor share units.
        eigenspectra = psd * fs / fold
        s = np.mean(eigenspectra[:2], axis=0)
        noise = np.mean(x*x)
        r = np.clip(lam, 0, 1)[:, None]
        active = np.ones(len(f), dtype=bool)
        dof = np.empty(len(f))
        for iterations in range(1, 101):
            ids = np.flatnonzero(active)
            old = s[ids]
            denominator = r * old + (1 - r) * noise
            if noise == 0:
                weights = np.broadcast_to(r, denominator.shape)
            else:
                # Use the limiting normalized coefficients if both old power
                # and leakage vanish. Positive-power columns use Thomson's
                # squared amplitude weights. Their common S² cancels.
                with np.errstate(divide="ignore", invalid="ignore"):
                    weights = r / denominator**2
                perfect = (denominator == 0) & (r > 0)
                at_limit = np.any(perfect, axis=0)
                weights[:, at_limit] = np.where(perfect[:, at_limit], r, 0)
            w = weights / weights.sum(axis=0)
            new = (w * eigenspectra[:, ids]).sum(axis=0)
            dof[ids] = fold[ids] / np.sum(w*w, axis=0)
            s[ids] = new
            active[ids] = abs(new - old) > 1e-8 * np.maximum(new, old)
            if not np.any(active):
                break
        converged = not np.any(active)
        density = s * fold / fs
    else:
        w = np.ones(k) if mode == "equal" else lam.copy()
        w /= w.sum()
        density = w @ psd
        dof = fold / np.sum(w*w)
    return dict(frequencies=f, vectors=windows, ratios=lam, density=density,
                dof=dof, iterations=iterations, converged=converged)


def wasm(samples, fs, nw, k, nfft, mode, demean):
    request = dict(samples=np.asarray(samples).tolist(), fs=fs, nw=nw, k=k,
                   nfft=nfft, weighting=mode, demean=demean)
    proc = subprocess.run(["node", "tools/dump.mjs"], cwd=ROOT, text=True,
                          encoding="utf-8", input=json.dumps(request, allow_nan=False),
                          capture_output=True, timeout=180)
    if proc.returncode:
        raise RuntimeError(f"node exited with {proc.returncode}: {proc.stderr[-1400:]}")
    return json.loads(proc.stdout)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--report", type=Path, help="Also save UTF-8 JSON at this path")
    opts = parser.parse_args()
    counts = {f: 0 for f in FIELDS}
    maxima = {f: 0. for f in FIELDS}
    errors = []
    records = []
    flag_checks = 0
    # Point-by-point tolerance uses absolute + relative parts, never a mean.
    # Adaptive fixed point can terminate before the last few digits settle.
    tolerances = {"frequencies": (1e-12, 2e-14), "vectors": (3e-9, 2e-8),
                  "ratios": (3e-10, 1e-9), "density": (2e-11, 1e-6),
                  "dof": (2e-7, 2e-7)}
    for name, description, *params in cases():
        row = {"case": name, "source": description, "samples": len(params[0]),
               "k": params[3], "nfft": params[4], "weighting": params[5]}
        try:
            exp, obs = reference(*params), wasm(*params)
            row["max_abs_error"] = {}
            for f in FIELDS:
                target = np.array(exp[f], dtype=float)
                measured = np.asarray(obs[f], dtype=float)
                if measured.shape != target.shape or not np.all(np.isfinite(measured)):
                    raise ValueError(f"{f}: expected finite {target.shape}, got {measured.shape}")
                # Real eigenvectors have free global sign. Align each entire
                # row once; this does not hide basis swaps or local errors.
                if f == "vectors":
                    measured = measured * np.where((target*measured).sum(1) < 0, -1., 1.)[:, None]
                delta = abs(measured-target)
                mx = float(delta.max())
                row["max_abs_error"][f] = mx
                maxima[f] = max(maxima[f], mx)
                counts[f] += target.size
                atol, rtol = tolerances[f]
                bad = delta > atol + rtol * abs(target)
                if bad.any():
                    ix = tuple(np.argwhere(bad)[0])
                    errors.append(f"{name}/{f}{ix}: {measured[ix]} vs {target[ix]}")
            row["iterations"] = int(obs["iterations"])
            row["reference_iterations"] = int(exp["iterations"])
            row["converged"] = obs["converged"]
            flag_checks += 2
            # For exact, deterministic inputs these are part of the API.
            # Store all iterations for diagnosis if a platform rounds differently.
            if type(obs["converged"]) is not bool or obs["converged"] != exp["converged"]:
                errors.append(f"{name}: inconsistent convergence flag")
            if type(obs["iterations"]) is not int or obs["iterations"] != exp["iterations"]:
                errors.append(f"{name}: iteration count {obs['iterations']} vs {exp['iterations']}")
        except (AssertionError, ValueError, RuntimeError, KeyError, OSError,
                FloatingPointError, subprocess.TimeoutExpired) as e:
            errors.append(f"{name}: {e}")
        records.append(row)
    report = {"pass": not errors, "exit_code": int(bool(errors)), "seed": SEED,
              "python": platform.python_version(), "numpy": np.__version__,
              "scipy": scipy.__version__, "cases": records, "compared": counts,
              "diagnostic_fields_checked": flag_checks, "max_abs_error": maxima,
              "tolerances_abs_rel": tolerances, "errors": errors}
    payload = json.dumps(report, indent=2, ensure_ascii=False, allow_nan=False)
    if opts.report:
        opts.report.write_text(payload + "\n", encoding="utf-8")
    print(payload)
    return int(bool(errors))


if __name__ == "__main__":
    sys.exit(main())

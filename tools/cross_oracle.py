"""Cross-check the compiled Wasm cross spectrum with scipy.signal.csd.

Each record pair is generated independently of the MoonBit library. For each
SciPy DPSS taper we evaluate one full-record CSD and its two auto-spectra.
Coherence is formed after averaging these spectra to preserve cross-channel
phase. Use --report PATH to save all measured maximum errors as JSON.
"""
import argparse
import json
from pathlib import Path
import platform
import subprocess

import numpy as np
import scipy
from scipy.signal import csd
from scipy.signal.windows import dpss


ROOT = Path(__file__).resolve().parents[1]
SEED = 2026121102
LIMITS = {
    "frequencies": (1e-12, 2e-14),
    "real": (2e-11, 2e-8),
    "imag": (2e-11, 2e-8),
    "coherence": (5e-9, 5e-8),
}


def cases():
    rng = np.random.default_rng(SEED)
    x = np.array([1., -1., 2., 4.])
    yield "small-nyquist", x, x[::-1], 8., 1.25, 2, 4, False
    x = rng.normal(size=47)
    yield "unrelated-odd", x, rng.normal(size=47), 120., 2.5, 5, 64, True
    y = rng.normal(size=171)
    x = np.r_[np.zeros(3), y[:-3]] + .1*rng.normal(size=171)
    yield "lagged-channel", x, y, 1000., 4., 7, 512, True
    yield "identical-gain", y, -3.125*y, 128., 2.5, 4, 256, False
    yield "constant-demeaned", np.full(171, 7.), y, 32., 2.25, 4, 256, True
    yield "constant-retained", np.full(171, 7.), y + .025, 32., 2.25, 4, 256, False
    t = np.arange(513) / 512.
    x = np.sin(2*np.pi*44.3*t) + .4*np.cos(2*np.pi*106.2*t) + .08*rng.normal(size=t.size)
    y = np.sin(2*np.pi*44.3*t - .6) + .2*np.cos(2*np.pi*179.7*t) + .07*rng.normal(size=t.size)
    yield "shared-and-local-tones", x, y, 512., 3.5, 6, 2048, True
    yield "mixed-channel-units", 1e12*x, 1e-12*y, 512., 3.5, 6, 1024, True
    x = rng.normal(size=8192)
    yield "maximum-record", x, .7*x+.6*rng.normal(size=x.size), 16000., 4., 8, 8192, True


def reference(x, y, fs, nw, k, nfft, demean):
    h, weights = dpss(len(x), nw, Kmax=k, sym=True, norm=2, return_ratios=True)
    args = dict(fs=fs, nperseg=len(x), noverlap=0, nfft=nfft,
                detrend="constant" if demean else False,
                scaling="density", return_onesided=True)
    def avg(a, b):
        estimates = [csd(a, b, window=row, **args) for row in h]
        return estimates[0][0], np.average([s for _, s in estimates], axis=0, weights=weights)
    f, p = avg(x, y)
    _, px = avg(x, x)
    _, py = avg(y, y)
    known = (px > 0) & (py > 0)
    coherence = np.full(len(f), np.nan)
    coherence[known] = np.abs(p[known])**2 / (px[known] * py[known])
    return {"frequencies": f, "real": p.real, "imag": p.imag, "coherence": coherence}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--report", type=Path)
    args = ap.parse_args()
    result = {"seed": SEED, "python": platform.python_version(),
              "numpy": np.__version__, "scipy": scipy.__version__,
              "reference": "scipy.signal.windows.dpss + scipy.signal.csd, positive-lambda weighted",
              "absolute_relative_tolerance": LIMITS, "cases": [],
              "total_bins": 0, "coherence_none_bins": 0, "pass": False}
    for name, x, y, fs, nw, k, nfft, demean in cases():
        row = {"name": name, "n": len(x), "fs": fs, "nw": nw, "k": k,
               "nfft": nfft, "demean": demean, "max_abs_error": {}, "pass": False}
        result["cases"].append(row)
        try:
            req = {"samples": x.tolist(), "paired": y.tolist(), "fs": fs,
                   "nw": nw, "k": k, "nfft": nfft, "weighting": "eigen", "demean": demean}
            cmd = subprocess.run(["node", "tools/dump.mjs"], input=json.dumps(req),
                                 cwd=ROOT, capture_output=True, text=True, encoding="utf8",
                                 timeout=180, check=False)
            if cmd.returncode:
                raise RuntimeError(cmd.stderr[-1200:])
            observed = json.loads(cmd.stdout)["cross"]
            expected = reference(x, y, fs, nw, k, nfft, demean)
            for key, target in expected.items():
                values = observed[key]
                if len(values) != len(target):
                    raise AssertionError(f"{key}: expected {len(target)} frequency bins")
                missing = np.array([v is None for v in values])
                if not np.array_equal(missing, np.isnan(target)):
                    raise AssertionError(f"{key}: undefined-bin mask differs")
                valid = ~missing
                if key == "coherence":
                    result["coherence_none_bins"] += int(missing.sum())
                actual = np.asarray(values, dtype=float)[valid]
                if not np.all(np.isfinite(actual)):
                    raise AssertionError(f"{key}: non-finite value")
                delta = np.abs(actual-target[valid])
                row["max_abs_error"][key] = float(delta.max(initial=0.))
                a, r = LIMITS[key]
                if np.any(delta > a + r*np.abs(target[valid])):
                    j = np.flatnonzero(valid)[np.flatnonzero(delta > a + r*np.abs(target[valid]))[0]]
                    raise AssertionError(f"{key}: outside tolerance at bin {j}")
            result["total_bins"] += len(expected["real"])
            row["pass"] = True
        except (AssertionError, ValueError, KeyError, RuntimeError, subprocess.SubprocessError) as exc:
            row["error"] = str(exc)
    result["pass"] = all(r["pass"] for r in result["cases"])
    report = json.dumps(result, indent=2, allow_nan=False)
    if args.report:
        args.report.write_text(report+"\n", encoding="utf8")
    print(report)
    return 0 if result["pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())

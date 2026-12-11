"""Run a reproducible tide-gauge example through the actual MoonBit Wasm API."""

import argparse
import csv
from datetime import datetime, timezone, timedelta
import hashlib
import io
import json
from pathlib import Path

import numpy as np
from oracle import ROOT, reference, wasm


CSV = ROOT / "examples" / "noaa-9414290-hourly.csv"
SOURCE = ROOT / "examples" / "noaa-9414290-hourly.json"
START = datetime(2023, 1, 1, tzinfo=timezone.utc)
COUNT = 16 * 24
FS, NW, K, NFFT = 24., 2.5, 4, 2048
URL = ("https://api.tidesandcurrents.noaa.gov/api/prod/datagetter?"
       "begin_date=20230101&end_date=20230116&station=9414290&product=hourly_height"
       "&datum=MLLW&time_zone=gmt&units=metric&format=json")


def rows_from_noaa(path):
    obj = json.loads(path.read_text(encoding="utf-8-sig"))
    if obj["metadata"]["id"] != "9414290":
        raise ValueError("Unexpected NOAA station ID")
    rows = []
    for rec in obj["data"]:
        if rec.get("f") != "0,0":
            raise ValueError(f"QC flags in NOAA record at {rec['t']}")
        ts = datetime.strptime(rec["t"], "%Y-%m-%d %H:%M")
        rows.append([ts.strftime("%Y-%m-%dT%H:%M:%SZ"), rec["v"]])
    return rows


def validate(rows):
    if len(rows) != COUNT:
        raise ValueError(f"Expected {COUNT} hourly measurements, got {len(rows)}")
    values = []
    for index, (stamp, value) in enumerate(rows):
        dt = datetime.strptime(stamp, "%Y-%m-%dT%H:%M:%SZ").replace(tzinfo=timezone.utc)
        expected = START + timedelta(hours=index)
        if dt != expected:
            raise ValueError(f"Unexpected timestamp at row {index+2}: {stamp}")
        val = float(value)
        if not np.isfinite(val):
            raise ValueError(f"Missing/non-finite water level at {stamp}")
        values.append(val)
    return values


def canonical(rows):
    stream = io.StringIO(newline="")
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(["time_utc", "height_m"])
    writer.writerows(rows)
    return stream.getvalue().encode("utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-json", type=Path, default=SOURCE,
                        help="NOAA API response to verify against the CSV (bundled snapshot by default)")
    parser.add_argument("--report", type=Path, help="Also write JSON to this path")
    args = parser.parse_args()
    with CSV.open(encoding="utf-8", newline="") as file:
        reader = csv.reader(file)
        if next(reader) != ["time_utc", "height_m"]:
            raise ValueError("Expected time_utc,height_m CSV")
        rows = list(reader)
    values = validate(rows)
    imported = rows_from_noaa(args.source_json)
    validate(imported)
    if canonical(rows) != canonical(imported):
        raise ValueError("Bundled timestamps or values differ from the supplied NOAA response")
    # The time base here is days. One sample per hour gives 24 samples/day.
    params = values, FS, NW, K, NFFT, "eigen", True
    actual, expected = wasm(*params), reference(*params)
    f = np.array(actual["frequencies"])
    density = np.array(actual["density"])
    if f.shape != (NFFT // 2 + 1,) or density.shape != f.shape:
        raise ValueError("Incorrect number of frequency bins")
    np.testing.assert_allclose(f, expected["frequencies"], atol=1e-14, rtol=1e-14)
    np.testing.assert_allclose(density, expected["density"], atol=2e-11, rtol=5e-8)
    peaks = {}
    for band, lower, upper in (("diurnal", .7, 1.3), ("semidiurnal", 1.65, 2.25)):
        ids = np.flatnonzero((f >= lower) & (f <= upper))
        idx = int(ids[np.argmax(density[ids])])
        if idx in (ids[0], ids[-1]) or idx != ids[np.argmax(expected["density"][ids])]:
            raise AssertionError(f"No consistent interior maximum in the {band} band")
        peaks[band] = {"searched_cycles_per_day": [lower, upper], "bin": idx,
                       "cycles_per_day": float(f[idx]), "period_hours": float(24 / f[idx]),
                       "density_m2_per_cycle_per_day": float(density[idx])}
    report = {"pass": True, "source_url": URL, "station": "9414290 San Francisco",
              "product": "verified hourly_height", "datum": "MLLW",
              "csv_sha256_utf8_lf": hashlib.sha256(canonical(rows)).hexdigest(),
              "source_json_checked": True, "source_qc_flags": "0,0 on every hourly record",
              "count": len(values), "from_utc": rows[0][0], "through_utc": rows[-1][0],
              "every_interval_seconds": 3600, "fs_samples_per_day": FS,
              "height_range_m": [min(values), max(values)], "demean": True, "weighting": "eigen",
              "nw": NW, "k": K, "nfft": NFFT, "grid_cycles_per_day": FS/NFFT,
              "rayleigh_cycles_per_day": FS/len(values),
              "half_bandwidth_cycles_per_day": NW * FS / len(values),
              "full_bandwidth_cycles_per_day": 2 * NW * FS / len(values),
              "bins_compared": len(f), "max_absolute_density_difference":
                  float(np.max(np.abs(expected["density"] - density))), "peaks": peaks}
    text = json.dumps(report, indent=2, allow_nan=False)
    if args.report:
        args.report.write_text(text + "\n", encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()

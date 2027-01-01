"""Recreate the real Q2 2023 station 41001 fixture from NOAA/NDBC's annual archive."""
import argparse
import csv
import datetime as dt
import gzip
import hashlib
import io
from pathlib import Path
import urllib.request

ROOT = Path(__file__).resolve().parents[1]
CSV = ROOT / "examples/ndbc-41001-2023-q2.csv"
URL = "https://www.ndbc.noaa.gov/data/historical/stdmet/41001h2023.txt.gz"
ARCHIVE_TEXT_SHA256 = "65cdd12c2fed8fb5577e58cb945a6ef19691f4b4e5e2b813070c145a4ac064b3"
FIELDS = ("time", "wspd_m_s", "pres_hpa", "atmp_c")
EPOCH = int(dt.datetime(2023, 4, 1, tzinfo=dt.UTC).timestamp())
STOP = int(dt.datetime(2023, 7, 1, tzinfo=dt.UTC).timestamp())
INTERVAL = 600


def extract(raw):
    plain = gzip.decompress(raw) if raw.startswith(b"\x1f\x8b") else raw
    if hashlib.sha256(plain).hexdigest() != ARCHIVE_TEXT_SHA256:
        raise ValueError("different NDBC archive revision; review the upstream change before replacing data")
    lines = iter(plain.decode("ascii").splitlines())
    columns = next(lines).split()
    units = next(lines).split()
    selected = [(columns.index(field), sentinel) for field, sentinel in
                (("WSPD", "99.0"), ("PRES", "9999.0"), ("ATMP", "999.0"))]
    if [units[i] for i, _ in selected] != ["m/s", "hPa", "degC"]:
        raise ValueError("unexpected measurement units")
    output = io.StringIO(newline="")
    writer = csv.writer(output, lineterminator="\n")
    writer.writerow(FIELDS)
    previous = None
    for line in lines:
        data = line.split()
        stamp = int(dt.datetime(*map(int, data[:5]), tzinfo=dt.UTC).timestamp())
        if not EPOCH <= stamp < STOP:
            continue
        if (stamp - EPOCH) % INTERVAL or (previous is not None and stamp <= previous):
            raise ValueError(f"off-grid or out-of-order station timestamp {stamp}")
        previous = stamp
        # Preserve the published decimals and absent timestamps. An empty field
        # represents a reported missing code, never an observed zero.
        writer.writerow([stamp] + ["" if data[i] == marker else data[i] for i, marker in selected])
    return output.getvalue().encode("ascii")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--source", type=Path, help="archived NDBC .txt.gz or decompressed .txt")
    source.add_argument("--fetch", action="store_true", help="download the pinned annual file from NOAA")
    parser.add_argument("--write", type=Path, help="create a new CSV here instead of comparing the bundled sample")
    args = parser.parse_args()
    if args.fetch:
        with urllib.request.urlopen(URL, timeout=60) as response:
            raw = response.read()
    else:
        raw = args.source.read_bytes()
    canonical = extract(raw)
    if args.write is None:
        if canonical != CSV.read_bytes().replace(b"\r\n", b"\n"):
            raise ValueError("bundled CSV differs from the selected upstream observations")
    else:
        with args.write.open("xb") as dest:
            dest.write(canonical)
    rows = len(canonical.splitlines()) - 1
    print(f"{rows} rows, SHA-256 {hashlib.sha256(canonical).hexdigest()}")


if __name__ == "__main__":
    main()

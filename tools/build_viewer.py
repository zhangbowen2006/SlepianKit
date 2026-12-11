"""Build the offline Chinese spectrum workbench using only the standard library."""
import base64
import csv
from datetime import datetime, timedelta
from html import escape
import json
import math
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
WEB = ROOT / "web"


def built_in_tide():
    path = ROOT / "examples" / "noaa-9414290-hourly.csv"
    if not path.exists():
        return None
    with path.open(encoding="utf-8-sig", newline="") as f:
        rd = csv.DictReader(f)
        if rd.fieldnames != ["time_utc", "height_m"]:
            raise ValueError("Unexpected NOAA schema")
        rows = list(rd)
    if not 2 <= len(rows) <= 8192:
        raise ValueError("Invalid NOAA sample count")
    stamps = [datetime.strptime(row["time_utc"], "%Y-%m-%dT%H:%M:%SZ") for row in rows]
    if any(b - a != timedelta(hours=1) for a, b in zip(stamps, stamps[1:])):
        raise ValueError("NOAA time axis is not contiguous hourly data")
    values = [float(r["height_m"]) for r in rows]
    if not all(math.isfinite(v) for v in values):
        raise ValueError("NOAA height contains nonfinite samples")
    return {"values": values, "first": rows[0]["time_utc"], "last": rows[-1]["time_utc"]}


def main():
    html = (WEB / "viewer.template.html").read_text(encoding="utf-8")
    engine = (WEB / "engine.mjs").read_text(encoding="utf-8")
    public = "export async function loadEngine("
    if engine.count(public) != 1 or "</script" in engine.lower():
        raise ValueError("Unexpected engine.mjs entry point")
    wasm = (WEB / "slepiankit.wasm").read_bytes()
    if not wasm.startswith(b"\0asm"):
        raise ValueError("Expected an actual Wasm binary; run python tools/build_wasm.py first")
    substitutions = {
        "__EMBED_ENGINE__": engine.replace(public, "async function loadEngine("),
        "__EMBED_WASM__": base64.b64encode(wasm).decode("ascii"),
        "__EMBED_TIDE__": json.dumps(built_in_tide(), ensure_ascii=True, allow_nan=False,
                                    separators=(",", ":")).replace("<", "\\u003c"),
        "__EMBED_LICENSES__": "".join(
            "<h3>" + escape(str(rel)) + "</h3><pre>" +
            escape((ROOT / rel).read_text(encoding="utf-8-sig")) + "</pre>"
            for rel in ["LICENSE", "licenses/MoonBit-Core-LICENSE.txt",
                        "licenses/MoonBit-Core-NOTICE.txt"]
        ),
    }
    for key, value in substitutions.items():
        if html.count(key) != 1:
            raise ValueError(f"Expected one template marker {key}")
        html = html.replace(key, value)
    out = WEB / "viewer.html"
    out.write_text(html, encoding="utf-8", newline="\n")
    print(f"Wrote {out.name} ({out.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()

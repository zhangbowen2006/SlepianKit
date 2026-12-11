"""Build the standalone offline workbench using the installed MoonBit compiler."""
import argparse
import base64
import hashlib
from html import escape
from pathlib import Path
import subprocess

from build_viewer import built_in_tide


ROOT = Path(__file__).resolve().parents[1]
WEB = ROOT / "web"


def build(compile_modules=True):
    text = (WEB / "lab.template.html").read_text(encoding="utf-8")

    def fill(marker, value):
        nonlocal text
        token = "@@" + marker + "@@"
        if text.count(token) != 1:
            raise ValueError(f"Missing or repeated {token}")
        text = text.replace(token, value)

    for name, package, fn in [
        ("ANALYSIS", "analysisio", "analyze"),
        ("RECORD", "tools/recording_host", "inspect_record"),
    ]:
        if compile_modules:
            subprocess.run(["moon", "build", "--target", "js", "--release", package],
                           cwd=ROOT, check=True)
        folder = Path(package)
        path = ROOT / "_build/js/release/build" / folder / (folder.name + ".js")
        source = path.read_bytes()
        if b"export" not in source or fn.encode() not in source:
            raise ValueError(f"Missing expected module export {fn} in {path}")
        fill(name, base64.b64encode(source).decode("ascii"))
    if not built_in_tide():
        raise ValueError("Missing the required NOAA fixture")
    csv = (ROOT / "examples/noaa-9414290-hourly.csv").read_text(encoding="utf-8-sig")
    if "</script" in csv.lower():
        raise ValueError("Unexpected NOAA CSV content")
    fill("NOAA", csv.strip())
    parts = []
    for label, name in [("SlepianKit 许可", "LICENSE"),
                        ("MoonBit Core 许可", "licenses/MoonBit-Core-LICENSE.txt"),
                        ("MoonBit Core 声明", "licenses/MoonBit-Core-NOTICE.txt")]:
        body = escape((ROOT / name).read_text(encoding="utf-8"))
        parts.append(f"<details><summary>{label}</summary><pre>{body}</pre></details>")
    fill("LICENSES", "\n".join(parts))
    data = text.replace("\r\n", "\n").encode("utf-8")
    target = WEB / "lab.html"
    target.write_bytes(data)
    print(f"{target.name}: {len(data)} bytes, SHA-256 {hashlib.sha256(data).hexdigest()}")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--no-build", action="store_true", help="Use existing release JS outputs")
    build(not cli.parse_args().no_build)

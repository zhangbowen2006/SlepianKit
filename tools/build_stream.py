"""Package the NDBC instrument data, MoonBit JS module and notices as a file:// app."""
import argparse
import base64
from hashlib import sha256
from html import escape
from pathlib import Path
import subprocess

from ndbc_sample import CSV, FIELDS, ROOT


WEB = ROOT / "web"
MODULE = ROOT / "_build/js/release/build/tools/stream_host/stream_host.js"
DATA_HASH = "81b761d4d50c0e93d9697c4854814da0244d0791a6ea06544a77e83c6d5f4fd0"


def build(compile_module=True):
    if compile_module:
        subprocess.run(["moon", "build", "--target", "js", "--release", "tools/stream_host"],
                       cwd=ROOT, check=True)
    engine = MODULE.read_bytes()
    for symbol in (b"start_stream", b"push_stream", b"finish_stream"):
        if symbol not in engine:
            raise ValueError(f"stream_host is missing {symbol.decode()}")
    data = CSV.read_bytes().replace(b"\r\n", b"\n")
    if sha256(data).hexdigest() != DATA_HASH or data.splitlines()[0].decode() != ",".join(FIELDS):
        raise ValueError("NDBC observations differ from the checked Q2 2023 fixture")
    notices = []
    for label, name in [("SlepianKit 许可", "LICENSE"),
                        ("MoonBit Core 许可", "licenses/MoonBit-Core-LICENSE.txt"),
                        ("MoonBit Core 声明", "licenses/MoonBit-Core-NOTICE.txt")]:
        body = escape((ROOT / name).read_text(encoding="utf8"))
        notices.append(f"<details><summary>{label}</summary><pre>{body}</pre></details>")
    replacements = {
        "SOURCE": data.decode("ascii").strip(),
        "HASH": DATA_HASH,
        "MODULE": base64.b64encode(engine).decode("ascii"),
        "NOTICES": "\n".join(notices),
    }
    template = (WEB / "stream.template.html").read_text(encoding="utf8")
    for key, value in replacements.items():
        tag = "@@" + key + "@@"
        if template.count(tag) != 1:
            raise ValueError(f"Unexpected count of {tag} placeholders")
        template = template.replace(tag, value)
    target = WEB / "stream.html"
    raw = template.encode("utf8")
    target.write_bytes(raw)
    print(f"{target.name}: {len(raw)} bytes, SHA-256 {sha256(raw).hexdigest()}")
    return target


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--no-build", action="store_true", help="Use existing release JS outputs")
    build(not cli.parse_args().no_build)

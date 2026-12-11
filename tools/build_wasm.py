"""Build the standalone, import-free MoonBit module used by the CLI and browser."""
from pathlib import Path
import subprocess
import shutil

ROOT = Path(__file__).resolve().parents[1]
if __name__ == "__main__":
    subprocess.run(["moon", "build", "--release", "--target", "wasm", "bridge"], cwd=ROOT, check=True)
    src = ROOT / "_build/wasm/release/build/bridge/bridge.wasm"
    dst = ROOT / "web/slepiankit.wasm"
    shutil.copyfile(src, dst)
    print(f"{dst.name}  {dst.stat().st_size} bytes")

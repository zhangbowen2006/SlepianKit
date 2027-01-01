"""Install the locked MoonBit SDK locally and run a command with its bin directory first."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tarfile
import tempfile
import time
from urllib.parse import unquote
from urllib.request import urlopen
import zipfile


ROOT = Path(__file__).resolve().parents[1]
LOCK = json.loads(Path(__file__).with_name("toolchain.lock.json").read_text(encoding="utf8"))
BASE = ROOT / "_build" / "toolchain"
EXE = ".exe" if os.name == "nt" else ""


def platform_key():
    if platform.machine().lower() not in ("amd64", "x86_64"):
        raise RuntimeError("The lockfile supports x86-64 only")
    key = platform.system().lower() + "-x86_64"
    if key not in LOCK:
        raise RuntimeError("Select Windows or Linux x86-64 for this lockfile")
    return key


def digest(path):
    with path.open("rb") as file:
        return hashlib.file_digest(file, "sha256").hexdigest()


def fetch(artifact, offline):
    url, expected = artifact["url"], artifact["sha256"]
    directory = BASE / "cache"
    directory.mkdir(parents=True, exist_ok=True)
    cached = directory / unquote(url.rsplit("/", 1)[1])
    if cached.is_file() and digest(cached) == expected:
        return cached
    if offline:
        raise RuntimeError(f"Missing archive or SHA-256 mismatch: {cached}")
    # Publish a verified download atomically, even if another setup runs concurrently.
    with tempfile.TemporaryDirectory(dir=directory) as tmp:
        partial = Path(tmp) / "download"
        for attempt in range(3):
            try:
                with urlopen(url, timeout=120) as response, partial.open("wb") as file:
                    shutil.copyfileobj(response, file, 1024 * 1024)
                break
            except OSError:
                if attempt == 2:
                    raise
                time.sleep(2 ** attempt)
        if digest(partial) != expected:
            raise RuntimeError(f"SHA-256 mismatch: {url}")
        partial.replace(cached)
    return cached


def extract(path, dest):
    if path.suffix == ".zip":
        with zipfile.ZipFile(path) as archive:
            archive.extractall(dest)
    else:
        with tarfile.open(path, "r:gz") as archive:
            archive.extractall(dest, filter="data")


def environment(home):
    env = os.environ.copy()
    env["PATH"] = str(home / "bin") + os.pathsep + env.get("PATH", "")
    env["MOON_TOOLCHAIN_ROOT"] = str(home)
    return env


def validate(home):
    moon = home / "bin" / ("moon" + EXE)
    versions = subprocess.check_output(
        [moon, "version", "--all"], env=environment(home), text=True, encoding="utf8"
    )
    expected = [f"moon {LOCK['moon']} ({LOCK['commit']} ", f"moonc v{LOCK['version']} "]
    if any(not any(line.startswith(prefix) for line in versions.splitlines()) for prefix in expected):
        raise RuntimeError(f"Unexpected MoonBit build in {home}: {versions}")
    return versions


def install(home, offline):
    artifacts = LOCK[platform_key()]
    if home.exists():
        stamp = home / "slepiankit-toolchain.json"
        if not stamp.is_file() or json.loads(stamp.read_text(encoding="utf8")) != artifacts:
            raise RuntimeError(f"Unrecognized installation at {home}. Supply an empty --root path.")
        return validate(home)
    sdk = fetch(artifacts["sdk"], offline)
    core = fetch(artifacts["core"], offline)
    home.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=home.parent, prefix="bootstrap-") as tmp:
        stage = Path(tmp) / "sdk"
        extract(sdk, stage)
        extract(core, stage / "lib")
        binary_dir = stage / "bin"
        moon = binary_dir / ("moon" + EXE)
        if os.name != "nt":
            for tool in [*binary_dir.iterdir(), binary_dir / "internal/tcc"]:
                if tool.is_file():
                    tool.chmod(tool.stat().st_mode | 0o111)
        moonx = binary_dir / ("moonx" + EXE)
        if not moonx.exists():
            os.link(moon, moonx)
        validate(stage)
        env = environment(stage)
        env.pop("MOON_HOME", None)
        for target in (["--all"], ["--target", "wasm-gc", "--quiet"]):
            subprocess.run(
                [moon, "bundle", "--warn-list", "-a", *target],
                cwd=stage / "lib/core", env=env, check=True,
            )
        (stage / "slepiankit-toolchain.json").write_text(json.dumps(artifacts), encoding="utf8")
        try:
            stage.rename(home)
        except OSError:
            if not home.exists():
                raise
            # A concurrent installer finished first. Recheck its version and manifest.
            return install(home, offline)
    return validate(home)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--root", type=Path, default=BASE / "rc3", help="new isolated SDK location")
    cli.add_argument("--offline", action="store_true", help="only use an installed SDK or cached archives")
    cli.add_argument("command", nargs=argparse.REMAINDER, help="command and arguments after --")
    args = cli.parse_args()
    home = args.root.resolve()
    versions = install(home, args.offline)
    command = args.command
    if command[:1] == ["--"]:
        command = command[1:]
    if not command:
        print(versions, end="")
        return 0
    # Windows CreateProcess may resolve the first executable before applying env.
    executable = command[0].removesuffix(".exe")
    if executable in ("moon", "moonc", "moonrun", "moonx"):
        command[0] = str(home / "bin" / (executable + EXE))
    return subprocess.run(command, env=environment(home)).returncode


if __name__ == "__main__":
    sys.exit(main())

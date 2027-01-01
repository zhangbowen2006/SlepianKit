"""Build from committed files in a fresh directory and test the actual deliverables offline."""
import argparse
import hashlib
import io
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import zipfile

from verify_package import compare_source

ROOT = Path(__file__).resolve().parents[1]


def git(*args):
    return subprocess.check_output(["git", "-C", str(ROOT), *args])


def report(path):
    return json.loads(path.read_text(encoding="utf8"))


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output", type=Path, required=True, help="new or empty release directory")
    cli.add_argument("--scratch-parent", type=Path, default=ROOT.parent,
                     help="writable directory outside ignored build trees for the temporary clean source")
    cli.add_argument("--browser", action="store_true", help="also run all three offline Chromium workflows")
    cli.add_argument("--large-wave", action="store_true", help="also exercise sparse files larger than 4 GiB")
    opts = cli.parse_args()
    out = opts.output.resolve()
    if out.exists() and (not out.is_dir() or any(out.iterdir())):
        cli.error("output must be new or empty")
    if git("status", "--porcelain").strip():
        cli.error("commit the intended changes before verifying a source snapshot")
    head = git("rev-parse", "HEAD").decode().strip()
    source = git("archive", "--format=zip", head)
    env = dict(os.environ, PYTHONUTF8="1")
    env.pop("PYTHONOPTIMIZE", None)
    # moon package honors ancestor ignores. A clean source placed underneath
    # the checkout's ignored _build directory can produce an empty archive.
    with tempfile.TemporaryDirectory(prefix="slepian-release-", dir=opts.scratch_parent) as scratch:
        tmp = Path(scratch)
        # A space in the path also exercises quoted workspace paths on Windows.
        repo = tmp / "clean source"
        with zipfile.ZipFile(io.BytesIO(source)) as files:
            files.extractall(repo)
        manifest = (repo/"moon.mod").read_text(encoding="utf8")
        version = re.search(r'^version\s*=\s*"([^"]+)"', manifest, re.M)[1]
        name = re.search(r'^name\s*=\s*"([^"]+)"', manifest, re.M)[1]
        stage = tmp / "artifacts"
        stage.mkdir()
        evidence = tmp / "evidence"
        evidence.mkdir()

        def run(*args):
            subprocess.run([sys.executable, *map(str, args)], cwd=repo, env=env, check=True)

        flags = (["--browser"] if opts.browser else []) + (["--large-wave"] if opts.large_wave else [])
        run("tools/verify.py", *flags, "--report", evidence/"local-run.json", "--receipts", evidence)
        run("tools/source_count.py", "--report", evidence/"source-size.json")
        pkg = stage / (name.replace("/", "-") + "-" + version + ".zip")
        shutil.copyfile(evidence/"consumer.zip", pkg)
        audit = compare_source(source, pkg, head)
        (evidence/"package-content.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf8")
        shutil.copyfile(evidence/"consumer.json", evidence/"packaged.json")
        # Independently reopen the exact saved bytes without rebuilding the ZIP.
        run("tools/consumer.py", "--archive", pkg, "--report", evidence/"reinstalled.json")
        checked = report(evidence/"local-run.json")
        binary = report(evidence/"reinstalled.json")
        original = report(evidence/"packaged.json")
        if not (checked["pass"] and binary["pass"] and original["pass"]
                and binary["version"] == version and binary["module"] == name
                and original["archive_sha256"] == binary["archive_sha256"] == digest(pkg)):
            raise RuntimeError("verified package bytes differ from the release")
        # The verification directory came from a Git archive, so only its creator
        # can attach the exact source revision to those portable command receipts.
        checked["archive_revision"] = head
        (evidence/"local-run.json").write_text(json.dumps(checked, indent=2) + "\n", encoding="utf8")
        history = tmp / "history.bundle"
        branch = git("branch", "--show-current").decode().strip()
        git("bundle", "create", str(history), "HEAD", *(["refs/heads/" + branch] if branch else []))
        git("bundle", "verify", str(history))
        for stem, suffix in [("stream", "stream"), ("lab", "offline"), ("viewer", "viewer")]:
            shutil.copyfile(repo / "web" / (stem + ".html"), stage / f"SlepianKit-{version}-{suffix}.html")
        archive = stage / ("SlepianKit-" + version + ".zip")
        prefix = "SlepianKit/"
        with zipfile.ZipFile(io.BytesIO(source)) as src, zipfile.ZipFile(archive, "w", zipfile.ZIP_DEFLATED) as dest:
            for entry in src.infolist():
                if not entry.is_dir():
                    dest.writestr(prefix + entry.filename, src.read(entry))
            for rel, stat in checked["artifacts"].items():
                if digest(repo/rel) != stat["sha256"]:
                    raise RuntimeError("built artifact changed: " + rel)
                dest.write(repo/rel, prefix + rel)
            for file in sorted(evidence.glob("*.json")):
                dest.write(file, prefix + "evidence/" + file.name)
            dest.write(history, prefix + "history.bundle")
        with zipfile.ZipFile(archive) as packed:
            if packed.testzip() or len(set(packed.namelist())) != len(packed.namelist()):
                raise RuntimeError("invalid source release archive")
        receipt = {"pass": True, "revision": head, "module": name, "version": version,
                   "source": "git archive HEAD, empty build directory", "tests": checked,
                   "separately_reinstalled": binary, "source_size": report(evidence/"source-size.json"),
                   "package_content": audit,
                   "sha256": {p.name: digest(p) for p in sorted(stage.iterdir())}}
        (stage/"release.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf8")
        out.mkdir(parents=True, exist_ok=True)
        for file in stage.iterdir():
            shutil.copyfile(file, out / file.name)
            if digest(file) != digest(out / file.name):
                raise RuntimeError("delivery checksum mismatch")
    print("Release verified", version, head)


if __name__ == "__main__":
    main()

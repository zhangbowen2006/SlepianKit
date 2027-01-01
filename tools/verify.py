"""Verify the library offline with installed MoonBit, Node, NumPy and SciPy.

Use --browser to include the file:// end-to-end checks (requires Playwright
and Chromium). Ordinary runs still build all three offline HTML apps.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import shutil
from time import perf_counter

from toolchain import LOCK

ROOT = Path(__file__).resolve().parents[1]
PY = sys.executable
ORACLES = (
    "oracle", "cross_oracle", "signal_oracle", "inference_oracle",
    "multichannel_oracle", "recording_oracle", "noaa_demo",
    "integration_jobs", "stream_oracle", "stream_host_test", "consumer",
)
DELIVERABLES = ("web/slepiankit.wasm", "web/viewer.html", "web/lab.html", "web/stream.html")


def commands(browser, large_wave=False):
    """Yield the public command and the kind of evidence to verify."""
    yield ["moon", "version", "--all"], "toolchain"
    yield ["moon", "fmt", "--check"], None
    yield ["moon", "check", "--deny-warn", "--target", "all"], None
    for target in ("wasm", "wasm-gc", "js"):
        for profile in ("--debug", "--release"):
            yield ["moon", "build", profile, "--target", target, "--deny-warn"], None
            yield ["moon", "test", profile, "--target", target, "--deny-warn"], "tests"
    yield ["moon", "info"], None
    for demo in ("cmd/demo", "cmd/paired"):
        yield ["moon", "run", demo], None
    yield [PY, "tools/build_wasm.py"], None
    yield ["node", "tools/host_test.mjs"], None
    yield ["node", "--test", "tools/engine_test.mjs"], None
    for name in ORACLES:
        yield [PY, f"tools/{name}.py"], "pass"
    if large_wave:
        yield [PY, "tools/large_wave_check.py"], "pass"
    yield [PY, "tools/build_viewer.py"], None
    yield [PY, "tools/build_lab.py"], None
    yield [PY, "tools/build_stream.py"], None
    if browser:
        yield [PY, "tools/viewer_smoke.py"], "viewer"
        yield [PY, "tools/lab_smoke.py", "--no-build"], "lab"
        yield [PY, "tools/stream_smoke.py", "--no-build"], "viewer"


def compiler_versions(output):
    versions = {}
    for line in output.splitlines():
        match = re.match(r"^(moon|moonc|moonrun) (\S+) \(([^)]+)\)", line)
        if match:
            versions[match[1]] = {"version": match[2], "build": match[3]}
    if (versions.get("moonc", {}).get("version") != "v" + LOCK["version"] or
            any(versions.get(tool, {}).get("version") != LOCK["moon"] or
                not versions[tool]["build"].startswith(LOCK["commit"] + " ")
                for tool in ("moon", "moonrun"))):
        raise ValueError("Unexpected SDK. Run python tools/toolchain.py -- python tools/verify.py")
    return versions


def checkout_revision():
    """Record the local revision only if the project root is a Git checkout."""
    if not (ROOT / ".git").exists():
        return None
    revision = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    if os.environ.get("GITHUB_ACTIONS") == "true" and revision != os.environ.get("GITHUB_SHA"):
        raise ValueError("checkout HEAD differs from the triggering GitHub SHA")
    dirty = subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT)
    return {"sha": revision, "clean": not dirty.strip()}


def test_result(output):
    matches = re.findall(r"Total tests:\s*(\d+),\s*passed:\s*(\d+),\s*failed:\s*(\d+)", output)
    if not matches:
        raise ValueError("missing MoonBit test summary")
    counts = [tuple(map(int, row)) for row in matches]
    if any(passed != total or failed for total, passed, failed in counts):
        raise ValueError("invalid MoonBit test counts")
    total = sum(row[0] for row in counts)
    if total < 68:
        raise ValueError(f"expected 60 baseline and 8 stream tests or more, got {total}")
    return f"Total tests: {total}, passed: {total}, failed: 0."


def check_json(path, kind):
    # Read the script's dedicated JSON file. stdout may include compiler or
    # asset-build output and is not a reliable serialization boundary.
    def reject_invalid(token):
        raise ValueError(f"non-finite JSON token {token}")

    data = json.loads(path.read_text(encoding="utf-8"), parse_constant=reject_invalid)
    if not isinstance(data, dict):
        raise ValueError("expected a JSON object")
    if kind in ("pass", "viewer") and data.get("pass") is not True:
        raise ValueError("missing successful pass flag")
    if kind == "viewer" and (data.get("protocol") != "file://" or
            data.get("uncaught_errors") != 0 or data.get("external_requests") != 0):
        raise ValueError("viewer did not complete the offline smoke checks")
    if kind == "lab" and (data.get("browser_offline") is not True or
            data.get("scheme") != "file" or data.get("page_errors") != [] or
            data.get("http_requests") != []):
        raise ValueError("lab did not complete the offline smoke checks")


def interfaces():
    result = {}
    for root, folders, files in os.walk(ROOT):
        folders[:] = [p for p in folders if not p.startswith(".") and p not in ("_build", "target")]
        for name in files:
            if name.endswith(".mbti"):
                path = Path(root) / name
                result[path.relative_to(ROOT).as_posix()] = path.read_text(encoding="utf8")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--report", type=Path, help="Write a portable aggregate JSON report")
    parser.add_argument("--browser", action="store_true", help="Also run all three Chromium smoke tests")
    parser.add_argument("--large-wave", action="store_true", help="Exercise real >4 GiB sparse RF64/BW64 files on a sparse-capable filesystem")
    parser.add_argument("--receipts", type=Path, help="Keep the tested module ZIP and individual JSON reports in this directory")
    parser.add_argument("--dry-run", action="store_true", help="Print the planned commands without running them or writing evidence")
    args = parser.parse_args()
    steps = list(commands(args.browser, args.large_wave))
    if args.dry_run:
        for cmd, _ in steps:
            print(" ".join("python" if s == PY else s for s in cmd))
        return 0
    records = []
    revision = checkout_revision()
    versions = {}
    passed = True
    env = {**os.environ, "PYTHONUTF8": "1"}
    # The independent checks include Python assertions.
    env.pop("PYTHONOPTIMIZE", None)
    build_dir = ROOT / "_build"
    build_dir.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".verify-", dir=build_dir) as tmp:
        for index, (cmd, kind) in enumerate(steps):
            display = ["python" if part == PY else part for part in cmd]
            if args.receipts and cmd[1] == "tools/consumer.py":
                cmd = [*cmd, "--save-archive", str(args.receipts.resolve() / "consumer.zip")]
                display.extend(["--save-archive", "<receipts>/consumer.zip"])
            record = {"command": display}
            records.append(record)
            print("+", " ".join(display), flush=True)
            dest = Path(tmp) / f"{index}.json"
            actual = cmd + (["--report", str(dest)] if kind in ("pass", "viewer", "lab") else [])
            try:
                old = interfaces() if cmd == ["moon", "info"] else None
                started = perf_counter()
                p = subprocess.run(actual, cwd=ROOT, capture_output=True, text=True,
                                   encoding="utf-8", errors="replace", env=env, timeout=360)
                record["elapsed_seconds"] = round(perf_counter() - started, 3)
                record["exit"] = p.returncode
                if p.returncode:
                    print(p.stdout[-2500:], p.stderr[-2500:], file=sys.stderr)
                    record["error"] = "nonzero exit"
                    passed = False
                    break
                if kind == "toolchain":
                    versions = compiler_versions(p.stdout + "\n" + p.stderr)
                    print(json.dumps(versions, sort_keys=True), flush=True)
                elif kind == "tests":
                    record["result"] = test_result(p.stdout + "\n" + p.stderr)
                    print(record["result"], flush=True)
                elif kind:
                    check_json(dest, kind)
                    record["validated_json"] = True
                    if args.receipts:
                        args.receipts.mkdir(parents=True, exist_ok=True)
                        shutil.copyfile(dest, args.receipts / (Path(cmd[1]).stem + ".json"))
                if old is not None:
                    current = interfaces()
                    changed = [k for k in old.keys() | current.keys() if old.get(k) != current.get(k)]
                    if changed:
                        raise ValueError("outdated generated public interfaces: " + ", ".join(sorted(changed)))
                    record["unchanged_public_interfaces"] = len(current)
            except (OSError, ValueError, subprocess.TimeoutExpired) as exc:
                # Local paths and temporary data may occur in exception messages
                # or child command lines. Keep those diagnostics on stderr only.
                print(str(exc), file=sys.stderr)
                record["error"] = type(exc).__name__
                passed = False
                break
    report = {"pass": passed, "checkout": revision, "toolchain": versions,
              "commands": records, "browser_requested": args.browser,
              "large_wave_requested": args.large_wave}
    if passed:
        artifacts = {}
        for name in DELIVERABLES:
            try:
                content = (ROOT / name).read_bytes()
                if not content:
                    raise ValueError("empty build output")
                artifacts[name] = {"bytes": len(content), "sha256": hashlib.sha256(content).hexdigest()}
            except (OSError, ValueError) as exc:
                report.update({"pass": False, "artifact_error": name})
                print(name, str(exc), file=sys.stderr)
                passed = False
                break
        report["artifacts"] = artifacts
        # Preserve pre-0.2 keys used by existing reports.
        if "web/slepiankit.wasm" in artifacts:
            wasm = artifacts["web/slepiankit.wasm"]
            report.update(wasm_bytes=wasm["bytes"], wasm_sha256=wasm["sha256"])
    if args.report:
        args.report.parent.mkdir(parents=True, exist_ok=True)
        args.report.write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n",
                               encoding="utf-8", newline="\n")
    print("PASS" if passed else "FAIL")
    return 0 if passed else 1


if __name__ == "__main__":
    raise SystemExit(main())

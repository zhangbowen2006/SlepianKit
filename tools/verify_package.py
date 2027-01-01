"""Account for every file between the Git snapshot and the Mooncakes module."""
import argparse
import hashlib
import io
import json
from pathlib import Path
import subprocess

from consumer import payload

# Git metadata and workflow files aren't library inputs. The final two are
# historical receipts excluded explicitly by .moonignore.
OMIT = {".gitattributes", ".github/workflows/verify.yml", ".gitignore", ".moonignore",
        "docs/consumer-results.json", "docs/local-run.json"}


def compare_source(source, archive, head):
    expected = payload(io.BytesIO(source))
    excluded = sorted(OMIT.intersection(expected))
    for path in excluded:
        del expected[path]
    actual = payload(archive)
    if expected != actual:
        changed = sorted(p for p in expected.keys() | actual.keys() if expected.get(p) != actual.get(p))
        raise ValueError(f"Git source / package mismatch: {changed}")
    return {"pass": True, "revision": head, "excluded": excluded, "matched_files": len(actual),
            "archive_sha256": hashlib.sha256(archive.read_bytes()).hexdigest(),
            "payload_sha256": hashlib.sha256(json.dumps(actual, sort_keys=True).encode()).hexdigest()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--report", type=Path)
    opts = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    revision = subprocess.check_output(["git", "rev-parse", "HEAD"], text=True, cwd=root).strip()
    git_zip = subprocess.check_output(["git", "archive", "--format=zip", revision], cwd=root)
    result = json.dumps(compare_source(git_zip, opts.archive, revision), indent=2)
    print(result)
    if opts.report:
        opts.report.parent.mkdir(parents=True, exist_ok=True)
        opts.report.write_text(result + "\n", encoding="utf8")

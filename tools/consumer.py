"""Build a real MoonBit distribution and test it from a separate local module.

The generated workspace has exactly two members, the extracted archive and
the consumer. Its explicit versioned import resolves to the former. No
published namespace, registry download or source-checkout path is needed.
"""
import argparse
import hashlib
import json
from pathlib import Path, PurePosixPath
import re
import subprocess
import tempfile
import zipfile


ROOT = Path(__file__).resolve().parents[1]
CONSUMER = "checks/slepian_consumer"
SMOKE = """
///|
test "public bank returns ordered unit-energy tapers" {
  let bank = @mt.dpss(8, 2.0, 3)
  assert_eq(bank.vectors.length(), 3)
  assert_true(bank.ratios[0] >= bank.ratios[1] && bank.ratios[1] >= bank.ratios[2])
  let mut sum = 0.0
  for v in bank.vectors[1] { sum += v * v }
  assert_true((sum-1.0).abs() < 1.0e-10)
}

///|
test "public spectrum reports a calibrated band and convergence" {
  let x = [1.0,-2.0,0.5,1.0,-2.0,1.0,0.0,2.0]
  let bank = @mt.dpss(8, 2.0, 3)
  let s = @mt.estimate(x, 40.0, bank, 16, Adaptive)
  assert_eq(s.frequencies.length(), 9)
  assert_eq(s.frequencies[8], 20.0)
  assert_true(s.converged)
  assert_true(s.band_power(0.0,20.0)>0.0)
}

///|
test "consumer streams an overlapping sequence and reuses the monitor" {
  let m = @mt.monitor(8,4,40.0,2.0,3,16,Eigen)
  let mut count = 0
  for i in 0..<12 {
    let f = m.push(i.to_double())
    if f is Some(frame) {
      assert_eq(frame.start,(4*count).to_int64())
      assert_eq(frame.spectrum.density.length(),9)
      count += 1
    }
  }
  assert_eq(count,2)
  m.reset()
  assert_eq(m.sample_count(),0L)
}

///|
test "consumer compares two channels and handles undefined coherence" {
  let x = [1.0,-2.0,0.5,1.0,-2.0,1.0,0.0,2.0]
  let bank = @mt.dpss(8,2.0,3)
  let b = @mt.cross_spectrum(x,x.map(t => -3.0*t),64.0,bank,8)
  guard b.coherence[2] is Some(c) else { fail("missing coherence") }
  assert_true((c-1.0).abs()<1.0e-12)
  assert_true(b.real[2] < 0.0 && b.imag[2].abs() < 1.0e-12)
  let z = @mt.cross_spectrum(x,Array::make(8,1.0),64.0,bank,8)
  assert_true(z.coherence[2] is None)
}

///|
test "invalid public parameters throw the documented error" {
  let bank = @mt.dpss(8,2.0,3)
  let rejected = try {
    ignore(@mt.estimate(Array::make(8,0.0),40.0,bank,9,Equal))
    false
  } catch {
    @mt.Invalid(_) => true
    _ => false
  }
  assert_true(rejected)
}
"""


def run(command, cwd):
    p = subprocess.run(command, cwd=cwd, capture_output=True, text=True,
                       encoding="utf-8", errors="replace", timeout=180)
    if p.returncode:
        raise RuntimeError(p.stdout + p.stderr)
    return p.stdout + p.stderr


def extract(archive, library):
    # Use POSIX member names on every OS. Never interpret a drive, an
    # absolute member or '..' relative to the current user's environment.
    with zipfile.ZipFile(archive) as package:
        if package.testzip() is not None:
            raise ValueError("archive CRC mismatch")
        names = set()
        for entry in package.infolist():
            path = PurePosixPath(entry.filename.replace("\\", "/"))
            if path.is_absolute() or not path.parts or any(
                p in (".", "..") or ":" in p for p in path.parts
            ):
                raise ValueError("unexpected archive member path")
            dst = library.joinpath(*path.parts).resolve()
            if not dst.is_relative_to(library.resolve()) or entry.filename in names:
                raise ValueError("invalid or duplicate archive entry")
            names.add(entry.filename)
            if entry.is_dir():
                dst.mkdir(parents=True, exist_ok=True)
            else:
                dst.parent.mkdir(parents=True, exist_ok=True)
                dst.write_bytes(package.read(entry))
    return names


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--report", type=Path, help="save the result in UTF-8 JSON")
    ap.add_argument("--scratch-parent", type=Path, default=ROOT.parent,
                    help="temporary workspace parent outside the checkout; defaults to its parent")
    opts = ap.parse_args()
    report = {"pass": False, "dependency_source": "extracted moon package archive",
              "resolution": "moon.work members and a versioned import, frozen",
              "tested_apis": ["dpss","estimate","band_power","monitor","push","reset",
                              "cross_spectrum","MTError.Invalid"],
              "test_results": {}}
    stage = "package"
    with tempfile.TemporaryDirectory(prefix="slepian-test-", dir=opts.scratch_parent) as tmp:
        work = Path(tmp).resolve()
        try:
            if work.is_relative_to(ROOT):
                raise RuntimeError("consumer temporary directory must be outside the source checkout")
            build = work / "packed"
            run(["moon", "package", "--frozen", "--target-dir", str(build)], ROOT)
            archives = list((build/"publish").glob("*.zip"))
            if len(archives) != 1:
                raise RuntimeError("expected one newly produced package")
            archive = archives[0]
            library = work / "library"
            stage = "extract"
            names = extract(archive, library)
            manifest = (library/"moon.mod").read_text(encoding="utf-8")
            name = re.search(r'^name\s*=\s*"([^"]+)"',manifest,re.M)[1]
            version = re.search(r'^version\s*=\s*"([^"]+)"',manifest,re.M)[1]
            report.update(archive_name=archive.name,archive_files=len(names),module=name,
                          version=version, archive_sha256=hashlib.sha256(archive.read_bytes()).hexdigest())
            stage = "external workspace"
            consumer = work / "client"
            consumer.mkdir()
            (work/"moon.work").write_text('members = ["./library", "./client"]\n', encoding="utf-8")
            (consumer/"moon.mod").write_text(
                f'name = "{CONSUMER}"\nversion = "0.0.1"\nimport {{ "{name}@{version}", }}\n',
                encoding="utf-8")
            (consumer/"moon.pkg").write_text(f'import {{ "{name}" @mt, }} for "test"\n',encoding="utf-8")
            (consumer/"external_test.mbt").write_text(SMOKE.lstrip(),encoding="utf-8")
            for target in ["wasm", "wasm-gc", "js"]:
                stage = f"consumer test for {target}"
                log = run(["moon","test","--frozen","--package",CONSUMER,"--target",target,
                           "--deny-warn"],consumer)
                counts = re.search(r'Total tests:\s*(\d+), passed:\s*(\d+), failed:\s*(\d+)',log)
                if not counts or tuple(map(int,counts.groups())) != (5,5,0):
                    raise RuntimeError("expected five passing external tests\n"+log)
                report["test_results"][target] = {"total":5,"passed":5,"failed":0}
            report["pass"] = True
        except (OSError, ValueError, TypeError, RuntimeError, subprocess.SubprocessError) as exc:
            # Diagnostics go to the terminal; no machine-specific paths enter the report.
            report["failure_stage"] = stage
            print(str(exc))
    result = json.dumps(report,indent=2)
    print(result)
    if opts.report:
        opts.report.write_text(result+"\n",encoding="utf-8")
    return 0 if report["pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())

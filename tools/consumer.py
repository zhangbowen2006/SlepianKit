"""Test a package in a separate application using a local ZIP or a fresh registry install."""
import argparse
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import re
import shutil
import subprocess
import tempfile
import zipfile


ROOT = Path(__file__).resolve().parents[1]
CONSUMER = "checks/slepian_consumer"
PACKAGES = {
    "": "mt", "transform": "ft", "timefreq": "tf", "resample": "rs",
    "irregular": "ir", "inference": "inf", "multichannel": "mc",
    "recording": "rec", "recording/analysis": "ra", "analysisio": "io",
    "pipeline": "pipe",
}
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

EXTENDED = r'''
///|
test "real Fourier plan round trips an odd number of samples" {
  let data = [0.125, -0.5, 0.25, 1.0, 0.0, 0.75, -0.25]
  let plan = @ft.plan(data.length())
  let spectrum = plan.real_forward(data)
  assert_eq(spectrum.real.length(), 4)
  assert_true((spectrum.real[0] - 1.375).abs() < 1.0e-12)
  let x = plan.real_inverse(spectrum)
  for i in 0..<data.length() { assert_true((x[i] - data[i]).abs() < 1.0e-12) }
}

///|
test "Welch power integrates to the mean square of a Nyquist tone" {
  let p = @tf.plan(Rectangular, 8, 4, 8, 16.0)
  let data = Array::makei(16, i => if i % 2 == 0 { 0.5 } else { -0.5 })
  let w = p.welch(data, detrend=NoDetrend)
  assert_eq(w.segments, 3)
  assert_eq(w.frequencies[4], 8.0)
  let df = w.frequencies[1] - w.frequencies[0]
  assert_true((w.density[4] * df - 0.25).abs() < 1.0e-12)
}

///|
test "rational converter streaming output matches batch including its tail" {
  let c = @rs.design(3, 2, lobes=3)
  let x = Array::makei(20, i => (i - 10).to_double() / 16.0)
  let batch = c.apply(x)
  let stream = c.stream()
  let first = stream.push(x)
  let tail = stream.flush()
  assert_eq(tail.first_output, first.values.length().to_int64())
  assert_eq(c.output_length(20), 30)
  let result = first.values + tail.values
  assert_eq(result.length(), batch.length())
  for i in 0..<result.length() { assert_true((result[i] - batch[i]).abs() < 1.0e-12) }
}

///|
test "fit and predict a sampled harmonic with gaps" {
  let ticks = [0, 1, 2, 4, 5, 7, 8, 9, 11, 12, 14, 16, 18]
  let times = ticks.map(i => i.to_double())
  let y = ticks.map(i => match i % 4 { 0 => 3.0; 2 => -1.0; _ => 1.0 })
  let s = @ir.series(times, y)
  let pg = s.scan([0.12, 0.25, 0.36])
  assert_true(pg.best_bin is Some(1))
  let fit = s.fit(0.25)
  assert_true((fit.predict(20.0) - 3.0).abs() < 1.0e-12)
}

///|
test "root eigencoefficients can be consumed by jackknife inference" {
  let data = [0.25, -0.5, 0.0, 1.0, -0.375, 0.125, 0.75, -1.0]
  let bank = @mt.dpss(8, 2.0, 3)
  let coeff = @mt.eigencoefficients(data, 64.0, bank, 16)
  let result = @inf.jackknife_psd(coeff)
  assert_eq(result.taper_count, 3)
  assert_eq(result.frequencies[8], 32.0)
  guard result.values[2] is Some(v) else { fail("expected finite uncertainty") }
  assert_true(v.interval.lower > 0.0 && v.interval.upper > v.interval.lower)
}

///|
test "matrix estimate recovers relative channel power and coherence" {
  let x = [0.25, -0.5, 0.0, 1.0, -0.375, 0.125, 0.75, -1.0]
  let s = @mc.estimate([x, x.map(y => 2.0 * y)], 32.0, @mt.dpss(8, 2.0, 3), 8)
  assert_eq(s.bin_count(), 5)
  let p = s.pair(2, 0, 1)
  guard p.coherence is Some(c) else { fail("missing pair coherence") }
  assert_true((c - 1.0).abs() < 1.0e-12)
  assert_true((p.auto_y / p.auto_x - 4.0).abs() < 1.0e-12)
}

///|
test "RF64 capture can be written decoded and fed to a measurement plan" {
  let data = [-1.0, -0.5, 0.0, 0.5, 0.0, -0.5, 0.25, 0.75]
  let buffer = @buffer.Buffer()
  let writer = @rec.begin_writer(1, 64, IntegerPCM, 24, 8, part => {
    buffer.write_bytesview(part)
    true
  }, container=Rf64)
  writer.append([data])
  assert_eq(writer.finish(), 0L)
  let wave = @rec.open_wave(buffer.to_bytes())
  assert_true(wave.read_channel(0, 0, 8) == data)
  let result = @ra.capture_plan(wave, 8, 4, 2.0, 3, 8, Eigen).analyze(wave, 0, 0, 8)
  assert_eq(result.complete_windows, 1)
  assert_eq(result.frequency_hz[4], 32.0)
  assert_true(result.mean_density[2] > 0.0)
}

///|
test "JSON analysis accepts a clock request and returns structured input errors" {
  let request =
    #|{"operation":"clocks","time_axes":[[0,1,3],[0,1,2,3]],"epoch":0,"fs":1,"tolerance":0.01,"max_skew":0.01}
  let reply = @io.analyze(request)
  guard @json.parse(reply) is Object(ok) else { fail("missing result envelope") }
  assert_true(ok.get("ok") is Some(True))
  guard ok.get("result") is Some(Object(data)) else { fail("missing alignment") }
  assert_true(data.get("matched") == Some(Json(3)))
  guard @json.parse(@io.analyze("{}")) is Object(bad) else { fail("missing error envelope") }
  assert_true(bad.get("ok") is Some(False) && bad.get("error") is Some(String(_)))
}

///|
test "a published stream aggregates overlapping windows through the public API" {
  let x = [1.0,0.5,-1.0,0.0,0.5,0.0,-0.5,0.0,1.0,0.5,-1.0,0.0]
  let y = x.map(value => 2.0 * value)
  let p = @pipe.open_stream(2, 16.0, 8, 4, 8, 2.0, 3, max_block=12)
  p.push_ticks(0L, [x,y])
  let r = p.finish()
  assert_eq(r.report.accepted, 2L)
  guard r.spectrum is Some(s) else { fail("missing aggregate spectrum") }
  let pair = s.pair(2, 0, 1)
  guard pair.coherence is Some(c) else { fail("missing stream coherence") }
  assert_true((c - 1.0).abs() < 1.0e-12)
  assert_true((pair.auto_y / pair.auto_x - 4.0).abs() < 1.0e-12)
}
'''


def run(command, cwd, env=None):
    p = subprocess.run(command, cwd=cwd, env=env, capture_output=True, text=True,
                       encoding="utf-8", errors="replace", timeout=180)
    if p.returncode:
        raise RuntimeError(p.stdout + p.stderr)
    return p.stdout if "--json" in command else p.stdout + p.stderr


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


def package_identity(folder):
    manifest = (folder / "moon.mod").read_text(encoding="utf8")
    values = [re.search(rf'^{key}\s*=\s*"([^"]+)"', manifest, re.M) for key in ("name", "version")]
    if not all(values):
        raise ValueError("missing name or version in moon.mod")
    return tuple(value[1] for value in values)


def payload(archive, installed=None):
    """Digest each file independently of ZIP entry order, timestamp and compression."""
    files = {}
    with zipfile.ZipFile(archive) as package:
        for entry in package.infolist():
            if entry.is_dir():
                continue
            path = PurePosixPath(entry.filename.replace("\\", "/"))
            if (path.is_absolute() or ".." in path.parts or ":" in str(path)
                    or str(path) in files or not path.parts):
                raise ValueError("invalid or repeated package path")
            content = package.read(entry)
            if installed is not None:
                dest = (installed / str(path)).resolve()
                if not dest.is_relative_to(installed.resolve()) or dest.read_bytes() != content:
                    raise ValueError(f"installed file differs from registry archive: {path}")
            files[str(path)] = hashlib.sha256(content).hexdigest()
    if "moon.mod" not in files:
        raise ValueError("package is missing moon.mod")
    return files


def from_registry(spec, work, consumer, candidate, report):
    name, version = package_identity(ROOT)
    if spec != f"{name}@{version}" or not re.fullmatch(
        r"[\w-]+/[\w.-]+@\d+\.\d+\.\d+(?:-[\w.-]+)?", spec
    ):
        raise ValueError("specify exactly the module and version declared in this release")
    report.update(dependency_source="public Mooncakes registry", requested=spec,
                  resolution="moon add in a new project and empty MOON_HOME, MOON_REGISTRY_API=1")
    if any((path / "moon.work").exists() for path in consumer.parents):
        raise RuntimeError("registry consumer cannot inherit any parent workspace")
    home = work / "registry-home"
    home.mkdir()
    # The package manager reads its registry cache from MOON_HOME. Locate the
    # SDK separately so a pre-existing package or a local credentials file
    # cannot satisfy a supposedly clean, public installation.
    env = {k: v for k, v in os.environ.items() if not k.startswith(("MOON_", "MOONCAKES_"))}
    tool = shutil.which("moon")
    if not tool:
        raise RuntimeError("moon is missing from PATH")
    env.update(MOON_HOME=str(home), MOON_TOOLCHAIN_ROOT=str(Path(tool).resolve().parents[1]),
               MOON_REGISTRY_API="1")
    (consumer / "moon.mod").write_text(f'name = "{CONSUMER}"\nversion = "0.0.1"\n', encoding="utf8")
    (consumer / "moon.pkg").write_text("", encoding="utf8")
    run(["moon", "add", spec], consumer, env)
    graph = json.loads(run(["moon", "tree", "--json"], consumer, env))
    nodes, root = graph["modules"], graph["root"]
    direct = [nodes[e["to"]] for e in graph["edges"] if e["from"] == root and e["name"] == name]
    if graph.get("status") != "success" or len(direct) != 1 or nodes[root]["name"] != CONSUMER:
        raise ValueError("dependency tree is missing the exact direct dependency")
    node = direct[0]
    if (node["name"] != name or node["version"] != version or node["workspace_member"]
            or node["source"]["kind"] != "registry" or nodes[root]["workspace_member"]):
        raise ValueError("resolved dependency is not the requested registry version")
    library = consumer / ".mooncakes" / name
    archive = home / "registry/cache" / name / (version + ".zip")
    if package_identity(library) != (name, version):
        raise ValueError("installed module identity differs from the requested version")
    files = payload(archive, library)
    report.update(source_kind="registry", workspace_member=False, module=name, version=version,
                  archive_name=archive.name, archive_files=len(files),
                  archive_sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),
                  payload_sha256=hashlib.sha256(json.dumps(files, sort_keys=True).encode()).hexdigest())
    if candidate is not None:
        expected = payload(candidate)
        report["candidate_archive_sha256"] = hashlib.sha256(candidate.read_bytes()).hexdigest()
        report["same_zip_bytes"] = report["candidate_archive_sha256"] == report["archive_sha256"]
        report["same_files"] = expected == files
        if expected != files:
            changed = sorted(k for k in expected.keys() | files.keys() if expected.get(k) != files.get(k))
            raise ValueError(f"candidate and registry package content differ: {changed[:10]}")
    return archive, name, env


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--report", type=Path, help="save the result in UTF-8 JSON")
    ap.add_argument("--archive", type=Path, help="local module ZIP to test or compare with a registry install")
    ap.add_argument("--registry", metavar="OWNER/NAME@VERSION",
                    help="use moon add against public Mooncakes in a fresh, uncached project")
    ap.add_argument("--save-archive", type=Path, help="write the exact tested package here after all backends pass")
    ap.add_argument("--scratch-parent", type=Path, default=ROOT.parent,
                    help="temporary workspace parent outside the checkout; defaults to its parent")
    opts = ap.parse_args()
    report = {"pass": False, "dependency_source": "extracted moon package archive",
              "resolution": "moon.work members and a versioned import, frozen",
              "tested_apis": ["dpss","estimate","band_power","monitor","push","reset",
                              "cross_spectrum","MTError.Invalid","eigencoefficients",
                              "transform.plan","timefreq.Plan.welch","resample.Converter.stream",
                              "irregular.Series.scan","irregular.Series.fit","inference.jackknife_psd",
                              "multichannel.SpectralMatrix.pair","recording.begin_writer",
                              "recording.open_wave","recording/analysis.capture_plan","analysisio.analyze",
                              "pipeline.open_stream","pipeline.Stream.push_ticks","pipeline.Stream.finish"],
              "test_results": {}}
    stage = "package"
    parent = opts.scratch_parent.resolve()
    if parent.is_relative_to(ROOT):
        ap.error("consumer temporary directory must be outside the source checkout")
    # Metadata cache filenames can cross MAX_PATH. Keep the extended path for
    # Python's recursive cleanup, while passing ordinary paths to the compiler.
    temp_root = str(parent)
    if os.name == "nt" and opts.registry and not temp_root.startswith("\\\\"):
        temp_root = "\\\\?\\" + temp_root
    with tempfile.TemporaryDirectory(prefix="slepian-test-", dir=temp_root) as tmp:
        work = Path(tmp.removeprefix("\\\\?\\")).resolve()
        try:
            consumer = work / "client"
            consumer.mkdir()
            env = None
            if opts.registry:
                stage = "exact registry installation and content verification"
                archive, name, env = from_registry(opts.registry, work, consumer, opts.archive, report)
            else:
                build = work / "packed"
                if opts.archive is None:
                    run(["moon", "package", "--frozen", "--target-dir", str(build)], ROOT)
                    archives = list((build/"publish").glob("*.zip"))
                    if len(archives) != 1:
                        raise RuntimeError("expected one newly produced package")
                    archive = archives[0]
                else:
                    archive = opts.archive.resolve()
                library = work / "library"
                stage = "extract"
                names = extract(archive, library)
                if "moon.mod" not in names:
                    raise ValueError("module archive is missing moon.mod; use a source directory outside ignored build trees")
                name, version = package_identity(library)
                report.update(archive_name=archive.name,archive_files=len(names),module=name,
                              version=version, archive_sha256=hashlib.sha256(archive.read_bytes()).hexdigest())
                stage = "external workspace"
                (work/"moon.work").write_text('members = ["./library", "./client"]\n', encoding="utf-8")
                (consumer/"moon.mod").write_text(
                    f'name = "{CONSUMER}"\nversion = "0.0.1"\nimport {{ "{name}@{version}", }}\n',
                    encoding="utf-8")
            dependencies = [(f"{name}/{path}" if path else name, alias)
                            for path, alias in PACKAGES.items()]
            report["imported_library_packages"] = [path for path, _ in dependencies]
            dependencies += [("moonbitlang/core/buffer", "buffer"), ("moonbitlang/core/json", "json")]
            imports = "".join(f'  "{path}" @{alias},\n' for path, alias in dependencies)
            (consumer/"moon.pkg").write_text('import {\n'+imports+'} for "test"\n', encoding="utf-8")
            smoke = SMOKE.lstrip() + EXTENDED
            expected = len(re.findall(r'^test "', smoke, re.M))
            (consumer/"external_test.mbt").write_text(smoke, encoding="utf-8")
            for target in ["wasm", "wasm-gc", "js"]:
                stage = f"consumer test for {target}"
                log = run(["moon","test","--frozen","--package",CONSUMER,"--target",target,
                           "--deny-warn"],consumer,env)
                counts = re.search(r'Total tests:\s*(\d+), passed:\s*(\d+), failed:\s*(\d+)',log)
                if not counts or tuple(map(int,counts.groups())) != (expected,expected,0):
                    raise RuntimeError(f"expected {expected} passing external tests\n"+log)
                report["test_results"][target] = dict(zip(("total","passed","failed"),
                                                        map(int,counts.groups())))
            if opts.save_archive:
                opts.save_archive.parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(archive, opts.save_archive)
            report["pass"] = True
        except (OSError, ValueError, TypeError, RuntimeError, subprocess.SubprocessError,
                KeyError, IndexError, zipfile.BadZipFile) as exc:
            # Diagnostics go to the terminal; no machine-specific paths enter the report.
            report["failure_stage"] = stage
            print(str(exc))
    result = json.dumps(report,indent=2)
    print(result)
    if opts.report:
        opts.report.parent.mkdir(parents=True, exist_ok=True)
        opts.report.write_text(result+"\n",encoding="utf-8")
    return 0 if report["pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())

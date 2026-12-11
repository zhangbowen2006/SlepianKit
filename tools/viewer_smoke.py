"""Optional end-to-end file:// test. Requires Python Playwright and Chromium."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def check(ok, message):
    if not ok:
        raise AssertionError(message)


def launch(p, dest, custom):
    if custom:
        choices = [str(custom)]
    else:
        choices = [p.chromium.executable_path]
        if sys.platform == "win32":
            for key in ("ProgramFiles", "ProgramFiles(x86)", "LOCALAPPDATA"):
                if key in os.environ:
                    choices.extend(str(Path(os.environ[key], *sub)) for sub in [
                        ("Google", "Chrome", "Application", "chrome.exe"),
                        ("Microsoft", "Edge", "Application", "msedge.exe"),
                    ])
        choices.extend(shutil.which(name) for name in
                       ["chromium", "chromium-browser", "google-chrome", "microsoft-edge"])
    errors = []
    for path in dict.fromkeys(choices):
        if path and Path(path).is_file():
            try:
                return p.chromium.launch(executable_path=path, headless=True, downloads_path=dest)
            except Exception as exc:
                errors.append(f"{Path(path).name}: {str(exc).splitlines()[0]}")
    raise RuntimeError("No usable Chromium. Install Chrome/Edge, run playwright install chromium, "
                       "or use --browser-exe. " + " | ".join(errors))


def test(args):
    try:
        from playwright.sync_api import sync_playwright
    except ImportError as e:
        raise SystemExit("Install optional test dependency: python -m pip install playwright") from e
    subprocess.run([sys.executable, ROOT / "tools" / "build_viewer.py"], cwd=ROOT, check=True)
    viewer = ROOT / "web" / "viewer.html"
    tmp_dir = ROOT / "_build"
    tmp_dir.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".viewer-smoke-", dir=tmp_dir) as dest, sync_playwright() as p:
        browser = launch(p, dest, args.browser_exe)
        try:
            page = browser.new_page(viewport={"width": 1360, "height": 1020}, accept_downloads=True)
            logs, requests = [], []
            page.on("pageerror", lambda e: logs.append(str(e)))
            page.on("request", lambda req: requests.append(req.url))
            page.goto(viewer.resolve().as_uri())

            def await_status(s):
                page.wait_for_function("s => document.querySelector('#status').textContent === s", arg=s)

            def upload(data):
                page.locator("#import").set_input_files({
                    "name": "test-record.csv", "mimeType": "text/csv", "buffer": data.encode("utf-8")})

            await_status("计算完成")
            check(page.locator("details pre").count() == 3, "Missing embedded license materials")
            check(abs(float(page.locator("#peak").inner_text()) - 88.25) <= 3,
                  "Synthetic strong tone outside configured bandwidth")
            page.click("#tide")
            await_status("计算完成")
            check(page.locator("#unit").input_value() == "day", "Wrong NOAA frequency unit")
            check(abs(float(page.locator("#fs").input_value()) * 3600 - 1) < 1e-12,
                  "Expected one NOAA observation per hour")
            if args.screenshot:
                args.screenshot.parent.mkdir(parents=True, exist_ok=True)
                page.screenshot(path=str(args.screenshot), full_page=True, animations="disabled")
            day_peak = float(page.locator("#peak").inner_text())
            page.select_option("#unit", "hz")
            hz_peak = float(page.locator("#peak").inner_text())
            check(abs(hz_peak * 86400 - day_peak) < 5e-4, "No change of axis units")
            page.select_option("#scale", "db")
            check("dB" in page.locator("#ylabel").inner_text(), "No log scale")
            page.select_option("#unit", "day")
            page.focus("#plot")
            page.keyboard.press("Home")
            check(page.locator("#cursor").inner_text().startswith("0 "), "Keyboard frequency probe")
            with page.expect_download() as rec:
                page.click("#save")
            download = rec.value
            check(download.suggested_filename == "slepiankit-spectrum.csv", "Unexpected download name")
            with Path(download.path()).open(encoding="utf-8", newline="") as f:
                rows = list(csv.DictReader(f))
            check(len(rows) == 1025, "Incomplete spectrum CSV")
            freq = [float(r["frequency_cycles_per_day"]) for r in rows]
            psd = [float(r["psd_per_cycle_per_day"]) for r in rows]
            for r, d, f in zip(rows, psd, freq):
                check(abs(f - 86400 * float(r["frequency_hz"])) <= 1e-14, "Frequency scale in CSV")
                check(abs(d - float(r["psd_per_hz"]) / 86400) <= 1e-14, "Density scale in CSV")
            peaks = {}
            for name, lo, hi, target in [("diurnal", .7, 1.3, 1.03125),
                                         ("semidiurnal", 1.65, 2.25, 1.91015625)]:
                ix = max((i for i in range(len(freq)) if lo <= freq[i] <= hi), key=psd.__getitem__)
                check(abs(freq[ix] - target) < 1e-12, f"Incorrect {name} peak")
                peaks[name] = freq[ix]
            check(abs(freq[-1] - 12) < 1e-12, "Incorrect daily Nyquist frequency")
            invalid = ["1\n\n2", "value\n2", "1,2\n3", "1\nNaN"]
            for text in invalid:
                page.click("#synthetic")
                await_status("计算完成")
                upload(text)
                await_status("导入失败")
                check(page.is_disabled("#save"), "Invalid input still exportable")
            upload("\ufeff1\r\n2.0\r\n-3e-1\r\n0.4\r\n")
            await_status("等待采样率")
            check(page.locator("#fs").input_value() == "", "Imported sample rate inherited from preset")
            page.fill("#fs", "2")
            page.click("#run")
            await_status("计算完成")
            page.fill("#k", "8")
            page.click("#run")
            await_status("无法计算")
            check(page.is_disabled("#save"), "Invalid parameters still exportable")
            page.click("#synthetic")
            page.select_option("#weight", "adaptive")
            page.click("#run")
            check(page.is_enabled("#save"), "No adaptive estimate")
            page.set_viewport_size({"width": 385, "height": 800})
            check(page.evaluate("document.documentElement.scrollWidth === innerWidth"), "Mobile overflow")
            external = [url for url in requests if url.startswith(("http:", "https:", "ws:", "wss:"))]
            check(not logs and not external, "Page errors or unexpected network activity")
            return {
                "pass": True, "protocol": "file://", "browser": browser.version,
                "viewer_bytes": viewer.stat().st_size,
                "viewer_sha256": hashlib.sha256(viewer.read_bytes()).hexdigest(),
                "wasm_sha256": hashlib.sha256((ROOT / "web/slepiankit.wasm").read_bytes()).hexdigest(),
                "embedded_license_blocks": 3, "external_requests": len(external), "uncaught_errors": len(logs),
                "exported_frequency_bins": len(rows), "csv_invalid_inputs_rejected": len(invalid),
                "noaa_peaks_cycles_per_day": peaks,
                "checks": ["synthetic peak", "NOAA hourly sample rate and two frequency bands",
                           "physical units in downloaded CSV", "log axis", "keyboard frequency probe",
                           "finite single-column CSV and manual sampling rate", "invalid K",
                           "adaptive estimate", "385 px mobile viewport"],
            }
        finally:
            browser.close()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--browser-exe", type=Path, help="Optional path to a Chromium-based browser")
    parser.add_argument("--report", type=Path, help="Also save JSON results to this file")
    parser.add_argument("--screenshot", type=Path, help="Also save the real NOAA results page as PNG")
    args = parser.parse_args()
    report = json.dumps(test(args), ensure_ascii=False, indent=2) + "\n"
    if args.report:
        args.report.parent.mkdir(parents=True, exist_ok=True)
        args.report.write_text(report, encoding="utf-8", newline="\n")
    print(report, end="")

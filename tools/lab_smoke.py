"""Exercise the standalone HTML in a Chromium browser with networking disabled."""
import argparse
import hashlib
import io
import json
import math
from pathlib import Path
import re
import struct
import tempfile
import wave

from build_lab import build
from viewer_smoke import launch


ROOT = Path(__file__).resolve().parents[1]


def ensure(condition, message):
    if not condition:
        raise AssertionError(message)


def wav_input():
    buf = io.BytesIO()
    with wave.open(buf, "wb") as f:
        f.setparams((2, 2, 2048, 0, "NONE", "not compressed"))
        for i in range(1024):
            # The latter half has a different tone on channel 2.
            right = 160 if i < 512 else 320
            f.writeframesraw(struct.pack("<hh", *[
                round(24575 * math.sin(2 * math.pi * hz * i / 2048))
                for hz in (96, right)]))
    return buf.getvalue()


def run(args):
    from playwright.sync_api import sync_playwright

    build(not args.no_build)
    lab = ROOT / "web/lab.html"
    work = ROOT / "_build"
    work.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".lab-smoke-", dir=work) as dst, sync_playwright() as p:
        browser = launch(p, dst, args.browser_exe)
        try:
            ctx = browser.new_context(offline=True, viewport={"width": 1280, "height": 850})
            page = ctx.new_page()
            network, errors = [], []
            ctx.on("request", lambda req: network.append(req.url)
                   if req.url.startswith(("http://", "https://")) else None)
            page.on("pageerror", lambda e: errors.append(str(e)))
            product = browser.new_browser_cdp_session().send("Browser.getVersion")["product"]
            page.goto(lab.as_uri())

            def status(state="done"):
                page.wait_for_function(
                    "s => document.getElementById('status').dataset.state === s"
                    " || document.getElementById('status').dataset.state === 'error'",
                    arg=state, timeout=45000)
                ensure(page.locator("#status").get_attribute("data-state") == state,
                       page.locator("#status").inner_text())

            def rows():
                return page.locator("#table tbody tr").evaluate_all(
                    "rows=>rows.map(row=>[...row.cells].map(td=>td.textContent))")

            def peak():
                return float(re.search(r"([0-9.]+) (周期/日|Hz)",
                                       page.locator("#summary").inner_text()).group(1))

            def choose_mode(key):
                page.locator("[data-mode=" + key + "]").click()
                status()

            status()
            ensure(page.locator("details pre").count() == 3, "License texts missing")
            tide_peaks = [float(r[0]) for r in rows()]
            ensure(any(.85 < f < 1.16 for f in tide_peaks) and any(1.77 < f < 2.10 for f in tide_peaks),
                   f"Expected diurnal and semidiurnal tide bands, got {tide_peaks}")
            ensure("m²/(周期/日)" in page.locator("#table").inner_text(), "Incorrect PSD units")
            choose_mode("irregular")
            gapped_peaks = [float(r[0]) for r in rows()]
            ensure("保留 362 个观测，删除 22 个" in page.locator("#detail").inner_text(),
                   "Unexpected simulated gaps")
            ensure(any(abs(f - 1.9425) < .01 for f in gapped_peaks)
                   and any(abs(f - .9975) < .01 for f in gapped_peaks), "Unexpected gapped tide peaks")
            gapped_summary = peak()
            page.locator("#source").select_option("tone")
            status()
            choose_mode("lines")
            tone_hits = [[float(cell) for cell in row] for row in rows()]
            ensure(all(any(abs(row[0]-f) < .01 and abs(row[1]-amp) < .02
                           and row[3] <= .05 for row in tone_hits)
                       for f, amp in [(32, .8), (70, .35)]), "Known calibration lines missing")
            page.locator("#source").select_option("wav")
            status("waiting")
            page.locator("#file").set_input_files(
                {"name": "bad.wav", "mimeType": "audio/wav", "buffer": b"fake RIFF bytes"})
            status("error")
            invalid = page.locator("#status").inner_text()
            ensure("WAV 读取失败" in invalid, "Expected a decoder error")
            page.locator("#file").set_input_files(
                {"name": "stereo.wav", "mimeType": "audio/wav", "buffer": wav_input()})
            status()
            wav_hits = [float(r[0]) for r in rows()]
            ensure(96 in wav_hits, "Wrong first channel")
            page.locator("#channel").fill("2")
            page.locator("#run").click()
            status()
            initial_hits = [float(r[0]) for r in rows()]
            ensure(160 in initial_hits and 320 not in initial_hits, "Wrong beginning of channel 2")
            page.locator("#start").fill("512")
            page.locator("#run").click()
            status()
            later_hits = [float(r[0]) for r in rows()]
            ensure(320 in later_hits and 160 not in later_hits, "Wrong later segment of channel 2")
            choose_mode("multitaper")
            ensure("FS²/Hz" in page.locator("#table").inner_text(), "Wrong wave density units")
            page.locator("#channel").fill("3")
            page.locator("#run").click()
            status("error")
            ensure("只有 2 个通道" in page.locator("#status").inner_text(), "Channel bound ignored")
            silent = io.BytesIO()
            with wave.open(silent, "wb") as f:
                f.setparams((1, 2, 2048, 0, "NONE", "not compressed"))
                f.writeframes(bytes(512 * 2))
            page.locator("#channel").fill("1")
            page.locator("#start").fill("0")
            page.locator("#file").set_input_files(
                {"name": "silence.wav", "mimeType": "audio/wav", "buffer": silent.getvalue()})
            status()
            ensure("没有可区分的谱峰" in page.locator("#summary").inner_text(), "Silent PSD gave a peak")
            choose_mode("irregular")
            ensure("没有可估计的频点" in page.locator("#summary").inner_text()
                   and not rows(), "A zero null-model residual produced a peak")
            page.locator("#source").select_option("tide")
            status()
            page.set_viewport_size({"width": 390, "height": 720})
            ensure(page.evaluate("document.documentElement.scrollWidth <= innerWidth"), "Mobile page overflows")
            ensure(not network, "External URL requested")
            ensure(not errors, str(errors))
            return {
                "file": "web/lab.html", "sha256": hashlib.sha256(lab.read_bytes()).hexdigest(),
                "bytes": lab.stat().st_size, "browser": product, "scheme": "file",
                "browser_offline": True, "http_requests": network, "page_errors": errors,
                "embedded_licenses": 3, "mobile_width_px": 390,
                "noaa_psd_top_local_frequencies_cpd": tide_peaks,
                "noaa_omitted": 22, "noaa_retained": 362,
                "noaa_irregular_peak_cpd": gapped_summary,
                "noaa_irregular_top_local_frequencies_cpd": gapped_peaks,
                "calibration_holm_rows_frequency_amplitude_phase_adjusted_p": tone_hits,
                "wave_stereo_pcm16_sample_rate_hz": 2048,
                "wave_channel1_first_512_has_line_hz": 96,
                "wave_channel2_first_512_has_line_hz": 160,
                "wave_channel2_final_512_has_line_hz": 320,
                "invalid_wav_error": invalid, "invalid_channel_rejected": True,
                "silent_wave_psd_and_irregular_without_peak": True,
            }
        finally:
            browser.close()


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--browser-exe", type=Path)
    cli.add_argument("--no-build", action="store_true")
    cli.add_argument("--report", type=Path, help="Optional JSON report")
    opts = cli.parse_args()
    result = json.dumps(run(opts), ensure_ascii=False, indent=2)
    if opts.report:
        opts.report.write_text(result + "\n", encoding="utf-8")
    print(result)

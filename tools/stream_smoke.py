"""Exercise the NDBC offline app, including cancellation and the downloadable report."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import tempfile

from build_stream import DATA_HASH, ROOT, WEB, build
from viewer_smoke import check, launch


def run(args):
    from playwright.sync_api import sync_playwright

    target = WEB / "stream.html" if args.no_build else build()
    scratch = ROOT / "_build"
    scratch.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir=scratch, prefix="stream-ui-") as folder, sync_playwright() as pw:
        browser = launch(pw, folder, args.browser_exe)
        try:
            context = browser.new_context(offline=True, accept_downloads=True,
                                          viewport={"width": 1360, "height": 960})
            page = context.new_page()
            requests, errors = [], []
            context.on("request", lambda req: requests.append(req.url)
                       if req.url.startswith(("http://", "https://")) else None)
            page.on("pageerror", lambda err: errors.append(str(err)))
            page.goto(target.as_uri())

            def wait(phase="done"):
                page.wait_for_function(
                    "phase => [phase, 'error'].includes(document.querySelector('#state').dataset.phase)",
                    arg=phase, timeout=45000)
                check(page.get_attribute("#state", "data-phase") == phase, page.inner_text("#state"))

            def start(block):
                page.select_option("#block", str(block))
                page.click("#run")

            def report():
                with page.expect_download() as pending:
                    page.click("#download")
                download = pending.value
                obj = json.loads(download.path().read_text(encoding="utf-8"))
                check(obj["csv_sha256"] == DATA_HASH and obj["frequency_unit"] == "Hz",
                      "incorrect data source or frequency unit")
                return obj

            wait()
            check(page.locator("details pre").count() == 3, "license blocks missing")
            first = report()
            check(first["config"]["block"] == 37, "default block drift")
            expected = {"accepted": 154, "rejected": 47, "missing_ticks": 73,
                        "invalid_rows": 17, "rows": 13031, "tail": 48, "buffer_capacity": 256}
            for key, value in expected.items():
                check(first["report"][key] == value, f"unexpected {key}")
            for selector, value in {"accepted": "154", "rejected": "47", "missing": "73",
                                    "invalid": "17"}.items():
                check(page.inner_text("#" + selector) == value, "visible counter " + selector)
            check(len(first["pairs"]) == 6 and len(first["frequencies"]) == 129,
                  "exported spectrum missing pairs or frequencies")
            check(0 < first["report"]["peak_buffered"] <= 256, "source buffer exceeded its limit")
            page.click("#trace summary")
            issues = page.locator("#issues tr")
            check(issues.count() == len(first["report"]["trace"]) == 22
                  and first["report"]["omitted_issues"] == 0, "incomplete issue trace")
            check(issues.nth(1).locator("td").all_text_contents() == ["缺少整行", "2023-04-18 00:50", "5"],
                  "UTC position or length of first gap")
            page.click("#trace summary")
            # At bin 2 these values come from the dense SciPy reference in stream_oracle.py.
            for pair, reference in [("01", 0.11296099626528465), ("12", 0.212429727713847),
                                    ("02", 0.012770867552658374)]:
                page.select_option("#pair", pair)
                check(abs(float(page.inner_text("#msc")) - reference) <= 5e-7,
                      "incorrect coherence readout at six decimals")
            page.select_option("#pair", "01")
            check(abs(float(page.inner_text("#phase")) - 2.791189099105643) <= 5e-7,
                  "cross-spectrum sign convention")
            check("μHz" in page.inner_text("#freq") and "hPa²/Hz" in page.inner_text("#yunit"),
                  "ambiguous physical units")
            page.press("#bin", "ArrowRight")
            check(page.input_value("#bin") == "3" and "19.531" in page.inner_text("#freq"),
                  "keyboard frequency probe")
            if args.screenshot:
                args.screenshot.parent.mkdir(exist_ok=True, parents=True)
                page.screenshot(path=str(args.screenshot), full_page=True, animations="disabled")

            # Trigger a real click as soon as the page has received several
            # blocks. A timer fixed to one machine's throughput is unreliable.
            page.evaluate("""() => {
              const progress = document.querySelector('#progress');
              const observer = new MutationObserver(() => {
                if (progress.value >= 400 && !document.querySelector('#cancel').disabled) {
                  observer.disconnect();
                  document.querySelector('#cancel').click();
                }
              });
              observer.observe(progress, {attributes:true, attributeFilter:['value']});
            }""")
            start(1)
            wait("partial")
            partial = report()
            check(partial["report"]["cancelled"] and 400 <= partial["report"]["rows"] < expected["rows"],
                  "cancelled run not clearly marked as partial")
            check(partial["report"]["accepted"] > 0, "cancel discarded completed windows")
            check(issues.count() == len(partial["report"]["trace"]), "stale anomaly records")
            for size in (1, 256, 1021):
                start(size)
                wait()
                replay = report()
                check(replay["config"]["block"] == size and not replay["report"]["cancelled"],
                      "new run inherited stale settings")
                check(all(replay["report"][key] == value for key, value in expected.items()),
                      "changing the block altered which windows were counted")
                check(replay["pairs"] == first["pairs"] and replay["frequencies"] == first["frequencies"],
                      "changing the block changed a spectral entry")
            check(all(math.isfinite(x) for pair in first["pairs"]
                      for part in ("real", "imag") for x in pair[part]), "non-finite matrix entry")
            page.set_viewport_size({"width": 390, "height": 820})
            page.click("#trace summary")
            check(page.evaluate("document.documentElement.scrollWidth <= innerWidth"), "mobile overflow")
            check(not requests and not errors, f"external requests or page errors: {requests}, {errors}")
            return {"pass": True, "file": "web/stream.html", "protocol": "file://",
                    "browser_offline": True, "browser": browser.version, "bytes": target.stat().st_size,
                    "sha256": hashlib.sha256(target.read_bytes()).hexdigest(),
                    "uncaught_errors": len(errors), "external_requests": len(requests),
                    "identical_exported_spectra_for_blocks": [37, 1, 256, 1021],
                    "partial_run_cancelled_after_completed_windows": True, "restarted_cleanly": True,
                    "displayed_trace_entries": issues.count(),
                    "visible_channel_pairs_checked": 3, "frequency_bins": 129, "mobile_width_px": 390,
                    "input_csv_sha256": DATA_HASH, "expected_counts": expected}
        finally:
            browser.close()


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--no-build", action="store_true", help="Test the existing standalone file unchanged")
    cli.add_argument("--browser-exe", type=Path)
    cli.add_argument("--screenshot", type=Path)
    cli.add_argument("--report", type=Path)
    opts = cli.parse_args()
    output = json.dumps(run(opts), ensure_ascii=False, indent=2) + "\n"
    if opts.report:
        opts.report.parent.mkdir(parents=True, exist_ok=True)
        opts.report.write_text(output, encoding="utf8", newline="\n")
    print(output, end="")

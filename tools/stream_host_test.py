"""Exercise the public file CLI in subprocesses, including malformed and truncated captures."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def test():
    subprocess.run(["moon", "build", "--release", "--target", "js", "--deny-warn", "tools/stream_host"],
                   cwd=ROOT, check=True)
    with tempfile.TemporaryDirectory(dir=ROOT/"_build", prefix="stream-test-") as tmp:
        source = Path(tmp) / "gapped capture.csv"
        header = b"time,left,right\n"
        rows = [f"{i},{(i%4)-2},{(3*i%5)-2}\n".encode("ascii") for i in range(32)]
        opts = ["--fs","1","--epoch","0","--frame","8","--hop","4","--nfft","8","--nw","2","--k","3"]
        def run(payload, block, *extra, reject=False):
            source.write_bytes(payload)
            proc = subprocess.run(["node","tools/stream.mjs", str(source), *opts, "--block", str(block), *extra],
                                  cwd=ROOT, capture_output=True, timeout=30)
            if reject:
                if not proc.returncode or proc.stdout or not proc.stderr:
                    raise AssertionError("invalid stream must fail with no partial result")
                return
            if proc.returncode:
                raise ValueError(proc.stderr.decode("utf8","replace")[-800:])
            result = json.loads(proc.stdout)
            assert result["source_sha256"] == hashlib.sha256(payload).hexdigest()
            return result
        # Windows start at [0,4,8,12,16,20,24]. Ticks 8, 13 and 21 exclude
        # starts [4,8], [8,12] and [16,20] respectively. Count the overlap once.
        altered = rows.copy()
        altered[8] = b""
        altered[13] = b"13.125,1,2\n"
        altered[21] = b"21,,0\n"
        sample = header + b"".join(altered)
        outputs = [run(sample,b,"--expected-ticks","32") for b in [1,5,32]]
        for result in outputs:
            r=result["report"]
            assert (r["accepted"],r["rejected"],r["accepted_start_mod"])==(2,5,24)
            assert (r["rejected_gap"],r["rejected_clock"],r["rejected_invalid"])==(2,1,2)
            assert (r["missing_ticks"],r["clock_rejected_rows"],r["invalid_rows"])==(1,1,1)
            assert r["peak_buffered"]==8 and r["omitted_issues"]==0
            assert [e["first"] for e in r["trace"]]==[8,13,21]
            assert result["pairs"]==outputs[0]["pairs"]
        zero = run(header+b"".join(f"{i},0,0\n".encode() for i in range(8)),3)
        assert zero["report"]["accepted"]==1 and len(zero["pairs"])==3
        assert all(x==0 for p in zero["pairs"] for z in ("real","imag") for x in p[z])
        no_window=run(header+b"".join(rows[:7]),2)
        assert no_window["report"]["tail"]==7 and no_window["pairs"]==[]
        failures = [
            (header + b"".join(rows[:31]), ["--expected-ticks","32"]),
            (header + rows[0] + rows[1] + rows[1], []),
            (header + rows[0] + rows[3] + rows[2], []),
            (header + b"0,1\n", []),
            (header + b"0,NaN,2\n", []),
            (header + b"0,1e1000,2\n", []),
            (header + b"0,1,\xff\n", []),
            (header + b"0,1," + b"9"*8200, []),
            (b"time,left,left\n0,1,1\n", []),
            (header + rows[0], ["--fs","2"]),
            (header + rows[0], ["--tolerance","0.5"]),
        ]
        for payload, extra in failures:
            run(payload,2,*extra,reject=True)
        for b in ("2.5","65537","0"):
            run(header+rows[0], b, reject=True)
        return {"pass":True, "accepted_starts":[0,24],"rejected":5, "chunk_rows":[1,5,32],
                "zero_power":True, "unfinished_tail":7, "invalid_jobs_rejected":len(failures)+3}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--report",type=Path)
    args=parser.parse_args()
    text=json.dumps(test(),indent=2)+"\n"
    if args.report:
        args.report.write_text(text,encoding="utf8",newline="\n")
    print(text,end="")

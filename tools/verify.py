"""Re-run repository verification offline once the toolchains and SciPy are installed."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

ROOT=Path(__file__).resolve().parents[1]

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--report",type=Path)
    args=parser.parse_args()
    py=sys.executable
    tasks=[["moon","version","--all"],["moon","fmt","--check"],["moon","check","--deny-warn","--target","all"]]
    for target in ("wasm","wasm-gc","js"):
        tasks.extend([["moon","build","--release","--target",target],
                      ["moon","test","--target",target,"--deny-warn"]])
    tasks.extend([["moon","info"],["moon","run","cmd/demo"],["moon","run","cmd/paired"],
                  [py,"tools/build_wasm.py"],["node","tools/host_test.mjs"],["node","--test","tools/engine_test.mjs"],
                  [py,"tools/oracle.py"],[py,"tools/cross_oracle.py"],[py,"tools/noaa_demo.py"],
                  [py,"tools/consumer.py"],[py,"tools/build_viewer.py"]])
    records=[]
    passed=True
    for cmd in tasks:
        printable=["python" if s==py else s for s in cmd]
        print("+"," ".join(printable),flush=True)
        try:
            p=subprocess.run(cmd,cwd=ROOT,capture_output=True,text=True,encoding="utf-8",errors="replace",
                             env={**os.environ,"PYTHONUTF8":"1"},timeout=360)
            records.append({"command":printable,"exit":p.returncode})
            if p.returncode:
                print(p.stdout[-2500:],p.stderr[-2500:],file=sys.stderr)
                passed=False
                break
            if cmd[:2]==["moon","test"]:
                records[-1]["result"]=p.stdout.strip()
            if cmd[1] in ("tools/oracle.py","tools/cross_oracle.py","tools/noaa_demo.py","tools/consumer.py"):
                if json.loads(p.stdout)["pass"] is not True:
                    raise ValueError("reference reported a failure")
        except (OSError,ValueError,subprocess.TimeoutExpired) as exc:
            records.append({"command":printable,"error":str(exc)})
            passed=False
            break
    binary=ROOT/"web/slepiankit.wasm"
    report={"pass":passed,"commands":records}
    if binary.exists():
        raw=binary.read_bytes()
        report.update(wasm_bytes=len(raw),wasm_sha256=hashlib.sha256(raw).hexdigest())
    if args.report: args.report.write_text(json.dumps(report,indent=2,ensure_ascii=False)+"\n",encoding="utf-8")
    print("PASS" if passed else "FAIL")
    return 0 if passed else 1

if __name__=="__main__": raise SystemExit(main())

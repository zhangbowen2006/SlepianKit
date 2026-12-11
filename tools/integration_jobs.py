"""Check deployable JSON/file jobs against public SciPy APIs, including clock alignment."""
import argparse
import json
import subprocess
import tempfile
from pathlib import Path
import numpy as np
from scipy.io import wavfile
from scipy.signal import welch

ROOT=Path(__file__).resolve().parents[1]

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument("--report",type=Path);opts=ap.parse_args()
    statuses=[]
    def invoke(request, success=True):
        proc=subprocess.run(["node",str(ROOT/"tools/analyze.mjs")],input=json.dumps(request),text=True,capture_output=True,timeout=30)
        if bool(proc.returncode)==success: raise AssertionError(proc.stderr or proc.stdout)
        return json.loads(proc.stdout) if success else proc.stderr
    with tempfile.TemporaryDirectory(prefix="slepian-io-") as td:
        fs=256
        t=np.arange(512)/fs
        x=np.cos(2*np.pi*21*t)+0.4*np.sin(2*np.pi*62*t)
        y=0.5*x+0.3*np.cos(2*np.pi*15*t)
        z=np.cos(2*np.pi*21*t)
        path=Path(td)/"3 channels.wav"
        wavfile.write(path,fs,np.stack([x,y,z],axis=1).astype(np.float32))
        read={"path":str(path),"start":21,"count":417,"channels":[1]}
        data=y.astype(np.float32).astype(float)[21:438]
        result=invoke({"operation":"welch","recording":read,"frame":64,"hop":24,"nfft":85})
        f,p=welch(data,fs,nperseg=64,noverlap=40,nfft=85,window="hann",detrend="constant")
        np.testing.assert_allclose(result["frequencies"],f,atol=1e-12)
        np.testing.assert_allclose(result["density"],p,rtol=2e-10,atol=2e-11)
        statuses.append("selected WAVE channel and nonzero frame offset -> odd-length Welch matches SciPy")
        r=invoke({"operation":"conditional","recording":{**read,"channels":[0,1,2]},"low":16,"high":25,"controls":[2],"ridge":0.005})
        assert 0<=r["partial_coherence"]<=1 and 0<=r["coherence"]<=1
        statuses.append("selected WAVE channels -> calibrated band conditional coherence")
        one=invoke({"operation":"lines","samples":x.tolist(),"fs":fs,"nw":2.5,"k":4,"nfft":1024})
        assert any(abs(v["frequency"]-21)<0.5 for v in one["lines"])
        statuses.append("Holm-corrected harmonic line recovers injected 21 Hz")
        a=np.arange(80)/fs
        keep=np.arange(80)!=20
        clocks=[a.tolist(),(a[keep]+0.0001).tolist(),a.tolist()]
        opts_c={"time_axes":clocks,"fs":fs,"epoch":0,"tolerance":0.0005,"max_skew":0.0003}
        align=invoke({"operation":"clocks",**opts_c})
        assert align["matched"]==79 and [s["length"] for s in align["runs"]]==[20,59]
        raw=[x[:80].tolist(),y[:80][keep].tolist(),z[:80].tolist()]
        cfg={"operation":"conditional","low":12,"high":40,"controls":[2],"ridge":0.01,"nw":2,"k":3,"nfft":64}
        explicit=invoke({**cfg,"fs":fs,"channels":[v[21:80].tolist() for v in (x,y,z)]})
        auto=invoke({**cfg,**opts_c,"channels":raw,"run":1})
        for key in ("x_power","y_power","coherence","partial_coherence"):
            np.testing.assert_allclose(explicit[key],auto[key],atol=1e-12)
        statuses.append("gapped sensor clocks -> explicit common run -> equal to manually aligned samples")
        invoke({"operation":"welch","recording":{**read,"count":10000}},False)
        invoke({"operation":"conditional","channels":raw,**opts_c,"run":99},False)
        invoke({"operation":"irregular","samples":[1,2,3,4],"times":[0,1,1,2],"frequencies":[0.25]},False)
        statuses.append("out-of-file frame ranges, nonexistent aligned run and repeated time rejected")
    report={"pass":True,"checks":statuses,"welch_max_abs":float(np.max(abs(np.array(result["density"])-p))),"bins":len(p)}
    if opts.report:opts.report.write_text(json.dumps(report,indent=2)+"\n",encoding="utf8")
    print(json.dumps(report))

if __name__=="__main__":main()

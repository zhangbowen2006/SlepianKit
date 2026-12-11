"""Compare compiled MoonBit array analysis with SciPy CSD and NumPy linear algebra.

The temporary consumer imports the public API and prints computed values, while
Python independently constructs all references. No generated fixture or oracle
is bundled as a runtime dependency of the MoonBit package.
"""
from pathlib import Path
import argparse
from collections import defaultdict
import json
import os
import re
import subprocess
import tempfile
import numpy as np
import scipy
from scipy.signal import csd
from scipy.signal.windows import dpss

ROOT = Path(__file__).resolve().parents[1]
FS = 160.0
RIDGE = .037
GAINS = np.array([1+0j, .8-.1j, -.3+.9j, .7+.2j])
DELAYS = np.array([0, .001, -.002, .003])
DRIVER = """
///|
fn out(key : String, x : Double) -> Unit {
  println("\\{key} \\{x}")
}
///|
fn ph(key : String, q : @mc.Phasor) -> Unit {
  out(key,q.real)
  out(key,q.imag)
}
///|
fn emit(channels : Array[Array[Double]], nfft : Int) -> Unit raise {
  let bank = @mt.dpss(channels[0].length(), 3.4, 6)
  let s = @mc.estimate(channels, 160.0, bank, nfft)
  let gains : Array[@mc.Phasor] = [{real:1.0,imag:0.0},{real:0.8,imag:-0.1},{real:-0.3,imag:0.9},{real:0.7,imag:0.2}]
  for b in 0..<s.bin_count() {
    let h=s.at(b)
    for i in 0..<4 {
      for j in 0..<4 {ph("csd",s.value(b,i,j))}
    }
    let pair=h.pair(0,1)
    guard pair.h1 is Some(h1) && pair.h2 is Some(h2) && pair.coherence is Some(c) else {fail("no pair")}
    ph("h1",h1)
    ph("h2",h2)
    out("coherence",c)
    let cond=h.partial(0,1,[2,3],ridge=0.037)
    guard cond.coherence is Some(g) else {fail("undefined residual")}
    out("partial",g)
    out("residual",cond.residual_x)
    out("residual",cond.residual_y)
    let model=h.regress(0,[1,2,3],ridge=0.037)
    out("multiple",model.multiple_coherence)
    for a in model.coefficients {ph("regression",a)}
    let m=h.modes(4)
    for x in m.values {out("eigenvalues",x)}
    for shape in m.shapes {for x in shape {ph("shapes",x)}}
    let gain=h.calibrate(gains)
    for i in 0..<4 {ph("calibrated",gain.get(i,1))}
    let d=@mc.steering(s.frequency(b),[0.0,0.001,-0.002,0.003])
    let beam=h.minimum_variance(d,ridge=0.037)
    out("mvdr",beam.modeled_power)
    out("mvdr",beam.measured_power)
    for w in beam.weights {ph("weights",w)}
    out("beam",s.beam_power(b,[0.0,0.001,-0.002,0.003]))
  }
  let h=s.band(10.0,50.0)
  for i in 0..<4 { for j in 0..<4 {ph("band",h.get(i,j))} }
}
"""

def reference(x, nfft):
    n=x.shape[1]
    h,lam=dpss(n,3.4,6,return_ratios=True)
    vals=[]
    for i in range(4):
        row=[]
        for j in range(4):
            parts=[csd(x[i],x[j],fs=FS,window=window,nperseg=n,noverlap=0,
                       nfft=nfft,detrend="constant",scaling="density")[1] for window in h]
            row.append(np.average(parts,axis=0,weights=lam))
        vals.append(row)
    mat=np.asarray(vals).transpose(2,0,1)
    acc=defaultdict(list)
    def add(key,z):
        for a in np.atleast_1d(z).ravel():
            if np.iscomplexobj(a): acc[key].extend([a.real,a.imag])
            else: acc[key].append(a)
    for b,a in enumerate(mat):
        p=np.diag(a).real
        add("csd",a)
        add("h1",a[0,1]/p[0]); add("h2",p[1]/a[1,0])
        add("coherence",abs(a[0,1])**2/(p[0]*p[1]))
        ctrl=a[2:,2:]+RIDGE*np.diag(p[2:])
        after=a[:2,:2]-a[:2,2:]@np.linalg.solve(ctrl,a[2:,:2])
        add("partial",abs(after[0,1])**2/np.prod(np.diag(after).real))
        add("residual",np.diag(after).real)
        r=a[1:,1:]
        coeff=np.linalg.solve(r+RIDGE*np.diag(p[1:]),a[1:,0])
        rv=p[0]-2*(a[0,1:]@coeff).real+np.vdot(coeff,r@coeff).real
        add("regression",coeff); add("multiple",1-rv/p[0])
        val,vec=np.linalg.eigh(a)
        add("eigenvalues",val[::-1])
        for shape in np.conj(vec.T[::-1]):
            d=shape[np.argmax(np.abs(shape))]
            add("shapes",shape*d.conjugate()/abs(d))
        calibrated=GAINS.conj()[:,None]*a*GAINS[None,:]
        add("calibrated",calibrated[:,1])
        steer=np.exp(-2j*np.pi*b*FS/nfft*DELAYS)
        raw=a+RIDGE*np.diag(p)
        solved=np.linalg.solve(raw,steer.conj())
        den=(steer@solved).real
        w=solved/den
        add("weights",w);add("mvdr",[1/den,np.vdot(w,a@w).real])
        w=steer.conj()/4
        add("beam",np.vdot(w,a@w).real)
    freq=np.fft.rfftfreq(nfft,1/FS)
    add("band",mat[(freq>=10)&(freq<50)].sum(axis=0)*FS/nfft)
    return acc

def run():
    rng=np.random.default_rng(20261213)
    refs=defaultdict(list)
    calls=[]
    for n,nfft in [(48,64),(43,63),(51,53),(68,128)]:
        raw=rng.normal(size=(4,n))
        x=np.array([raw[0]+.45*raw[2],.7*raw[0]-.2*np.roll(raw[1],2)+.4*raw[2],
                    1.4*raw[2]+.08*raw[3],.9*raw[3]+raw[1]])
        x[0]+=12.0
        for key,arr in reference(x,nfft).items():
            refs[key].extend(arr)
        calls.append(f"emit({json.dumps(x.tolist())}, {nfft})")
    name=re.search(r'^name\s*=\s*"([^"]+)"',(ROOT/"moon.mod").read_text(),re.M)[1]
    version=re.search(r'^version\s*=\s*"([^"]+)"',(ROOT/"moon.mod").read_text(),re.M)[1]
    with tempfile.TemporaryDirectory(prefix="mc-ref-",dir=ROOT.parent) as tmp:
        base=Path(tmp)
        app=base/"app"
        app.mkdir()
        path=os.path.relpath(ROOT,tmp).replace("\\","/")
        (base/"moon.work").write_text(f'members = ["{path}", "./app"]\n',encoding="utf8")
        (app/"moon.mod").write_text(f'name = "review/arraycheck"\nversion = "0.0.1"\nimport {{"{name}@{version}"}}\n',encoding="utf8")
        (app/"moon.pkg").write_text(f'import {{ "{name}" @mt, "{name}/multichannel" @mc }}\npkgtype(kind: "executable")\n',encoding="utf8")
        source=DRIVER+"\n///|\nfn go() -> Unit raise {\n"+"\n".join(calls)+"\n}\n///|\nfn main { go() catch { _ => abort(\"array reference failed\") } }\n"
        (app/"main.mbt").write_text(source,encoding="utf8")
        proc=subprocess.run(["moon","run",".","--target","wasm","--frozen"],cwd=app,capture_output=True,
                            text=True,encoding="utf8",errors="replace",timeout=180)
        if proc.returncode: raise RuntimeError(proc.stderr[-2800:])
        observed=defaultdict(list)
        for line in proc.stdout.splitlines():
            k,value=line.split()
            observed[k].append(float(value))
    if set(observed)!=set(refs): raise ValueError("comparison fields differ")
    stats={}
    for key,expected in refs.items():
        y=np.asarray(observed[key]); target=np.asarray(expected)
        if y.shape!=target.shape: raise ValueError(f"shape mismatch {key}")
        np.testing.assert_allclose(y,target,rtol=2e-8,atol=2e-9,err_msg=key)
        stats[key]={"compared":int(target.size),"max_abs":float(np.max(np.abs(y-target)))}
    return {"pass":True,"target":"wasm","implementation":"SciPy csd/dpss; NumPy eigh/solve",
            "scipy":scipy.__version__,"numpy":np.__version__,"seed":20261213,"cases":4,
            "nfft":[64,63,53,128],"frequency_bins":33+32+27+65,"channels":4,
            "absolute_tolerance":2e-9,"relative_tolerance":2e-8,"fields":stats}

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--report",type=Path)
    args=parser.parse_args()
    result=run()
    content=json.dumps(result,indent=2,allow_nan=False)
    if args.report:args.report.write_text(content+"\n",encoding="utf8")
    print(content)

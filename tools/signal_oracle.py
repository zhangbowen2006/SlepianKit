"""Black-box SciPy / NumPy validation of four compiled MoonBit signal packages.

All driver inputs are generated or read from the checked-in tide gauge CSV.
Golden values are computed in Python at run time. A temporary external consumer
prints actual MoonBit Wasm output and never links the reference computations.
"""
import argparse
from collections import defaultdict
import csv
from datetime import datetime, timezone
from itertools import product
from pathlib import Path
import json
import os
import re
import subprocess
import tempfile

import numpy as np
import scipy
from scipy import signal

ROOT=Path(__file__).resolve().parents[1]
np.seterr(all="raise")
HELPERS=r"""
///|
fn vec(key:String, data:Array[Double]) -> Unit {
  for x in data { println("\{key} \{x}") }
}
///|
fn half(key:String,c:@fft.ComplexBins) -> Unit {
  vec(key,c.real)
  vec(key,c.imag)
}
///|
fn spectrum_options(key:String, data:Array[Double?]) -> Unit {
  for v in data { match v {Some(x)=>println("\{key} \{x}"); None=>println("\{key} missing")} }
}
"""
def arr(x):
    return json.dumps([float(a) for a in x],allow_nan=False)

def refs_fft(rng, cases, gold):
    for n in (1,2,8,15,31,64,257):
        x=rng.normal(size=n)+1j*rng.normal(size=n)
        lead=x.real[:max(1,n-3)]
        t=np.fft.fft(x); h=np.fft.rfft(lead,n=n)
        gold[f"fft_{n}"]=np.r_[t.real,t.imag]
        gold[f"ifft_{n}"]=np.r_[x.real,x.imag]
        gold[f"rfft_{n}"]=np.r_[h.real,h.imag]
        gold[f"irfft_{n}"]=np.fft.irfft(h,n=n)
        cases.append(f"""
let p=@fft.plan({n})
let r={arr(x.real)}
let v={arr(x.imag)}
p.execute(r,v)
vec("fft_{n}",r);vec("fft_{n}",v)
p.execute(r,v,inverse=true)
vec("ifft_{n}",r);vec("ifft_{n}",v)
let h=p.real_forward({arr(lead)})
half("rfft_{n}",h)
vec("irfft_{n}",p.real_inverse(h))
""")
    for i,(n,m,start,end,endpoint) in enumerate([(43,37,-22.,19.,True),(61,52,4.5,-15.25,False),(21,29,-32.,0.,False)]):
        x=rng.normal(size=n)+1j*rng.normal(size=n)
        actual=signal.ZoomFFT(n,[start,end],m=m,fs=80.,endpoint=endpoint)(x)
        gold[f"zoom_{i}"]=np.r_[actual.real,actual.imag]
        gold[f"zoom_axis_{i}"]=np.linspace(start,end,m,endpoint=endpoint)
        cases.append(f"""
let zp=@fft.zoom_plan({n},{m},80.0,{start},{end},endpoint={str(endpoint).lower()})
half("zoom_{i}",zp.apply({arr(x.real)},{arr(x.imag)}))
vec("zoom_axis_{i}",zp.frequencies())
""")

def refs_tf(rng,cases,gold):
    for label,spec in [('Rectangular','boxcar'),('Hann','hann'),('Hamming','hamming'),('Blackman','blackman'),
                       ('BlackmanHarris','blackmanharris'),('FlatTop','flattop'),('Tukey(0.35)',('tukey',.35)),
                       ('Tukey(0.0)',('tukey',0.)),('Kaiser(12.8)',('kaiser',12.8))]:
        for n,periodic in [(1,False),(26,True),(27,False)]:
            key=f"win_{re.sub('[^A-Za-z0-9]','_',label)}_{n}"
            cases.append(f'vec("{key}",@st.window({label},{n},periodic={str(periodic).lower()}))')
            gold[key]=signal.get_window(spec,n,fftbins=periodic)
    for n,hop,pad,nfft in [(15,5,'Reflect',21),(20,8,'Zeros',32),(13,5,'Reflect',13)]:
        x=rng.normal(size=103)+np.arange(103)*.037
        w=signal.get_window('hann',n,fftbins=True)
        fs=94.
        starts=np.arange((len(x)-1+hop-1)//hop+1)*hop-n//2
        padding=(n+hop,n+hop)
        data=np.pad(x,padding,mode='constant' if pad=='Zeros' else 'reflect')
        frames=[np.fft.rfft(data[padding[0]+j:padding[0]+j+n]*w,nfft) for j in starts]
        key=f"stft_{n}"
        gold[key]=np.concatenate([np.r_[h.real,h.imag] for h in frames]);gold[f"istft_{n}"]=x
        source=f"""
let x={arr(x)}
let p=@st.plan(Hann,{n},{hop},{nfft},{fs})
let frames=p.analyze(x,{pad})
for f in frames {{half("{key}",f.coeff)}}
vec("istft_{n}",p.synthesize(frames,{len(x)}))
"""
        for average in ("mean","median"):
            for detrend,mb in [('constant','Constant'),('linear','Linear'),(False,'NoDetrend')]:
                freq,psd=signal.welch(x,fs=fs,window=w,nperseg=n,noverlap=n-hop,nfft=nfft,
                                      detrend=detrend,average=average)
                k=f"welch_{n}_{average}_{mb}"
                gold[k]=psd
                source+=f'vec("{k}",p.welch(x,average={average.title()},detrend={mb}).density)\n'
        cases.append(source)

def refs_rate(rng,cases,gold):
    for up,down,n in [(1,1,1),(3,2,47),(2,7,32),(7,3,13),(4,6,5),(3,2,1)]:
        x=rng.normal(size=n)
        key=f"rs_{up}_{down}_{n}"
        src=f'let x={arr(x)}\nlet c=@rs.design({up},{down})\n'
        for edge,mode in [('Silence','constant'),('Hold','edge'),('Reflect','reflect')]:
            if n==1 and up!=down and mode=='reflect':
                # SciPy upfirdn cannot reflect length one; infinite constant extension equals edge.
                mode='edge'
            k=f"{key}_{edge}"
            y=signal.resample_poly(x,up,down,padtype=mode)
            gold[k]=y
            src+=f'vec("{k}",c.apply(x,edge={edge}))\n'
        gold[key+"_stream"]=gold[key+"_Silence"]
        src+='let stream=c.stream()\n'
        for a,b in [(0,min(2,n)),(min(2,n),min(8,n)),(min(8,n),n)]:
            src+=f'vec("{key}_stream",stream.push({arr(x[a:b])}).values)\n'
        src+=f'vec("{key}_stream",stream.flush().values)\n'
        cases.append(src)
    taps=np.array([.04,.13,.22,.31,.22,.13,.04])
    x=rng.normal(size=19)
    gold['custom_rate']=signal.resample_poly(x,3,5,window=taps)
    cases.append(f'vec("custom_rate",@rs.prototype(3,5,{arr(taps)}).apply({arr(x)}))')

def refs_ridge(cases, gold):
    # Exhaust every legal path on a deliberately small lattice. This reference
    # shares neither the MoonBit FFT nor the dynamic-programming recursion.
    n = 100
    t = np.arange(n) / n
    waves = np.stack([np.cos(2*np.pi*f*t) if f else np.zeros(n) for f in [5,5,0,7,7]])
    freq, psd = signal.periodogram(waves, fs=n, window="hann", detrend=False)
    band = np.flatnonzero((freq >= 5) & (freq <= 7))
    idx = np.arange(len(waves))
    scores = []
    for candidate in product(band, repeat=len(waves)):
        jumps = np.diff(candidate)
        if np.any(np.abs(jumps) > 1):
            continue
        density = psd[idx, candidate]
        cost = np.log(np.maximum(density, np.finfo(float).tiny)).sum() - .25 * (jumps**2).sum()
        scores.append((float(cost), candidate))
    scores.sort(reverse=True)
    if scores[0][0] <= scores[1][0] + 1e-8:
        raise ValueError("ambiguous ridge reference")
    path = np.array(scores[0][1])
    power = psd[idx, path]
    gold["ridge_path"] = path
    gold["ridge_density"] = power
    gold["ridge_observed_hz"] = np.where(power > 0, freq[path], -1.)
    cases.append(f"""
let p=@st.plan(Hann,100,100,100,100.0)
let r=p.ridge(p.analyze({arr(waves.ravel())},Drop),5.0,7.0,1,0.25)
vec("ridge_path",r.bins.map(i=>i.to_double()))
vec("ridge_density",r.densities)
vec("ridge_observed_hz",r.observed_hz().map(v=>v.unwrap_or(-1.0)))
""")

def weighted_lsq(t,x,w,f,h,baseline,epoch):
    dt=t-epoch
    columns=[np.ones_like(dt)] if baseline!='Zero' else []
    if baseline=='Drift': columns.append(dt)
    for j in range(1,h+1):
        columns.extend((np.cos(2*np.pi*j*f*dt),np.sin(2*np.pi*j*f*dt)))
    if columns:
        a=np.array(columns).T
        c=np.linalg.lstsq(np.sqrt(w)[:,None]*a,x*np.sqrt(w),rcond=None)[0]
        y=a@c
    else:
        c=[];y=np.zeros_like(x)
    return np.asarray(c),float(np.sum(w*(x-y)**2)),y

def refs_irregular(rng,cases,gold):
    t=1700000000.+np.cumsum(rng.uniform(.1,1.3,75))
    raw=t-t[0]
    x=.4+.04*raw+.7*np.cos(2*np.pi*.135*raw)+.23*np.sin(2*np.pi*.27*raw)+rng.normal(scale=.13,size=len(t))
    w=rng.uniform(.2,1.2,len(t));w[::9]=0
    used=w>0; wn=w[used]/max(w);ts=t[used];xs=x[used];epoch=ts[0]+(ts[-1]-ts[0])/2
    frequencies=np.arange(0.07,.244,.003)
    for baseline,h in [('Zero',1),('Offset',1),('Drift',2)]:
        key=f"harmonic_{baseline}"
        _,rss0,_=weighted_lsq(ts,xs,wn,0,0,baseline,epoch)
        gold[key]=[1-weighted_lsq(ts,xs,wn,f,h,baseline,epoch)[1]/rss0 for f in frequencies]
        c,rss,yp=weighted_lsq(ts,xs,wn,.135,h,baseline,epoch)
        nbase={'Zero':0,'Offset':1,'Drift':2}[baseline]
        gold[key+'_fit']=np.r_[c[0] if nbase else 0.,c[1] if nbase==2 else 0.,
                              c[nbase::2],c[nbase+1::2],rss,yp[:6]]
        src=f"""
let s=@irr.series({arr(t)},{arr(x)},weights=Some({arr(w)}))
let f=s.fit(0.135,harmonics={h},baseline={baseline})
spectrum_options("{key}",s.scan({arr(frequencies)},harmonics={h},baseline={baseline}).power)
vec("{key}_fit",[f.intercept,f.slope])
vec("{key}_fit",f.cosine);vec("{key}_fit",f.sine);vec("{key}_fit",[f.rss])
for ts in {arr(ts[:6])} {{vec("{key}_fit",[f.predict(ts)])}}
"""
        if baseline=='Offset':
            fl=np.r_[0.,frequencies]
            gold['sampling_window']=abs(np.exp(2j*np.pi*fl[:,None]*(ts-epoch))@wn/sum(wn))**2
            src+=f'vec("sampling_window",s.sampling_window({arr(fl)}))'
        cases.append(src)
    # Subset of real hourly NOAA readings; drop isolated measurements plus
    # one small contiguous interval without filling or inventing missing values.
    tiny_t=np.arange(37.)+.125*np.sin(np.arange(37.))
    tiny_w=1.+np.arange(37.)%5
    normalized=tiny_w/max(tiny_w)
    check_freq=np.array([.1,.17,.3])
    for suffix,flat,base in [('constant',np.full(37,3.3),'Offset'),
                             ('linear',2.+.2*tiny_t,'Drift')]:
        key='unidentifiable_'+suffix
        cases.append(f'let p=@irr.series({arr(tiny_t)},{arr(flat)},weights=Some({arr(tiny_w)})).scan({arr(check_freq)},baseline={base})\n'
                     f'vec("{key}",[p.null_rss,p.power.filter(v=>v is Some(_)).length().to_double(),if p.best_bin is None {{ 0.0 }} else {{ 1.0 }}])')
        gold[key]=np.zeros(3)
    tiny_x=2.**40+.001*np.sin(2*np.pi*.17*tiny_t)+.0002*np.cos(2*np.pi*.31*tiny_t)
    # Subtract the measured anchor before fitting the intercept, so the
    # reference does not lose the very variation that this case exercises.
    relative=tiny_x-tiny_x[0]; ep=(tiny_t[0]+tiny_t[-1])/2
    _,rss0,_=weighted_lsq(tiny_t,relative,normalized,0.,0,'Offset',ep)
    gold['large_dc_small_periodic']=[1.-weighted_lsq(tiny_t,relative,normalized,f,1,'Offset',ep)[1]/rss0 for f in check_freq]
    cases.append(f'spectrum_options("large_dc_small_periodic",@irr.series({arr(tiny_t)},{arr(tiny_x)},weights=Some({arr(tiny_w)})).scan({arr(check_freq)}).power)')
    with (ROOT/'examples/noaa-9414290-hourly.csv').open(encoding='utf8') as f:
        rows=list(csv.DictReader(f))
    mask=np.ones(len(rows),dtype=bool)
    mask[np.arange(17,len(rows),23)]=False
    mask[121:127]=False
    utc=[datetime.fromisoformat(q['time_utc'].replace('Z','+00:00')) for q in rows]
    hours=np.array([(q-utc[0]).total_seconds()/86400. for q in utc])[mask]
    heights=np.array([float(q['height_m']) for q in rows])[mask]
    freqs=np.linspace(.6,2.4,241)
    key='noaa_gapped_lomb'
    gold[key]=signal.lombscargle(hours,heights,2*np.pi*freqs,normalize='normalize',floating_mean=True,weights=np.ones(len(hours)))
    cases.append(f'spectrum_options("{key}",@irr.series({arr(hours)},{arr(heights)}).scan({arr(freqs)}).power)')
    return {"input_rows":len(rows),"kept_rows":int(mask.sum()),"omitted_rows":int((~mask).sum()),
            "interpolation":False,"frequency_unit":"cycles/day","frequencies":len(freqs),
            "diurnal_peak":float(freqs[(freqs>=.7)&(freqs<=1.3)][np.argmax(gold[key][(freqs>=.7)&(freqs<=1.3)])]),
            "semidiurnal_peak":float(freqs[(freqs>=1.65)&(freqs<=2.25)][np.argmax(gold[key][(freqs>=1.65)&(freqs<=2.25)])])}

def run():
    rng=np.random.default_rng(61186)
    gold={};cases=[]
    refs_fft(rng,cases,gold); refs_tf(rng,cases,gold); refs_rate(rng,cases,gold)
    refs_ridge(cases,gold)
    noaa=refs_irregular(rng,cases,gold)
    manifest=(ROOT/'moon.mod').read_text()
    name=re.search(r'^name\s*=\s*"([^"]+)"',manifest,re.M)[1]
    version=re.search(r'^version\s*=\s*"([^"]+)"',manifest,re.M)[1]
    with tempfile.TemporaryDirectory(prefix='signal-ref-',dir=ROOT.parent) as tmp:
        base=Path(tmp); app=base/'app'; app.mkdir()
        path=os.path.relpath(ROOT,tmp).replace('\\','/')
        (base/'moon.work').write_text(f'members=["{path}","./app"]\n',encoding='utf8')
        (app/'moon.mod').write_text(f'name="review/signalcheck"\nversion="0.0.1"\nimport {{ "{name}@{version}" }}\n',encoding='utf8')
        imports=', '.join(f'"{name}/{pkg}" @{alias}' for pkg,alias in [('transform','fft'),('timefreq','st'),('resample','rs'),('irregular','irr')])
        (app/'moon.pkg').write_text(f'import {{ {imports} }}\npkgtype(kind:"executable")\n',encoding='utf8')
        sample=HELPERS+'\n'.join(f'///|\nfn case_{i}() -> Unit raise {{\n{v}\n}}\n' for i,v in enumerate(cases))
        sample+='///|\nfn go() -> Unit raise {\n'+'\n'.join(f'case_{i}()' for i in range(len(cases)))+'\n}\n///|\nfn main {go() catch { _ => abort("signal check failed") }}\n'
        (app/'main.mbt').write_text(sample,encoding='utf8')
        p=subprocess.run(['moon','run','.','--target','wasm','--frozen'],cwd=app,capture_output=True,text=True,encoding='utf8',errors='replace',timeout=180)
        if p.returncode: raise RuntimeError(p.stderr[-2500:])
        actual=defaultdict(list)
        for line in p.stdout.splitlines():
            k,v=line.split();actual[k].append(float(v) if v!='missing' else np.nan)
    if set(actual)!=set(gold): raise ValueError('reported categories differ')
    report={}
    for k,ref in gold.items():
        obs=np.array(actual[k]);ref=np.asarray(ref)
        if obs.shape!=ref.shape: raise AssertionError(f'shape mismatch {k}')
        np.testing.assert_allclose(obs,ref,rtol=2e-9,atol=2e-10,err_msg=k)
        report[k]={"compared":int(ref.size),"max_abs":float(np.max(np.abs(obs-ref),initial=0.))}
    return {"pass":True,"backend":"compiled Wasm","scipy":scipy.__version__,"numpy":np.__version__,"seed":61186,
            "references":["NumPy FFT","SciPy ZoomFFT","SciPy windows/NumPy windowed FFT","SciPy Welch, mean and median",
                          "SciPy periodogram and exhaustive ridge search","SciPy resample_poly",
                          "NumPy weighted least squares","SciPy lombscargle, floating mean"],
            "noaa_gap_replay":noaa,"traces":len(report),"scalar_comparisons":sum(r['compared'] for r in report.values()),
            "relative_tolerance":2e-9,"absolute_tolerance":2e-10,"fields":report}

if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--report',type=Path)
    args=ap.parse_args()
    data=run(); out=json.dumps(data,indent=2,allow_nan=False)
    if args.report: args.report.write_text(out+'\n',encoding='utf8')
    print(out)

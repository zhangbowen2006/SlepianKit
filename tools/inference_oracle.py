"""Compare compiled MoonBit public inference functions to SciPy and NumPy.

The temporary test client only marshals input/output. Python computes FFTs
and regression/jackknife references independently and rejects missing entries.
Requires the pinned numerical test environment and an installed MoonBit CLI.
"""
import argparse
import csv
import json
import math
import re
from pathlib import Path
import shutil
import subprocess
import tempfile
import numpy as np
import scipy
from scipy import optimize, stats
from scipy.signal.windows import dpss

ROOT = Path(__file__).resolve().parents[1]

def moon_value(x):
    s = repr(float(x))
    if "e" in s and "." not in s.split("e")[0]:
        s = s.replace("e", ".0e")
    return s

def array(values):
    return "[" + ",".join(map(moon_value, values)) + "]"

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--report", type=Path)
    args = ap.parse_args()
    rng = np.random.default_rng(48121)
    body = []
    refs = []

    def emit(label, expression, expect, atol=2e-10, rtol=2e-9):
        body.append(f"  println({expression})")
        refs.append((label, float(expect), atol, rtol))

    for df in (1., 3.5, 12., 63., 512., 8192.):
        for p in (.975, .5, .01, 1.e-8):
            emit("chi2.ppf", f"@inf.chi_square_ppf({moon_value(p)},{moon_value(df)})", stats.chi2.ppf(p, df), 1e-19)
            emit("chi2.isf", f"@inf.chi_square_isf({moon_value(p)},{moon_value(df)})", stats.chi2.isf(p, df))
        for t in (.04, 0.7, 5., 12.):
            emit("student.sf",f"@inf.student_two_sided_p({moon_value(t)},{moon_value(df)})",2*stats.t.sf(t,df))
        emit("student.ppf",f"@inf.student_critical(0.99,{moon_value(df)})",stats.t.ppf(.995,df))

    pv = rng.uniform(size=35)**3
    for alg in ('bh','by'):
        head = 'BenjaminiHochberg' if alg=='bh' else 'BenjaminiYekutieli'
        name = 'q'+alg
        body.append(f'  let {name}=@inf.adjust_pvalues({array(pv)},{head})')
        adjusted=stats.false_discovery_control(pv,method=alg)
        for a,p in enumerate(adjusted): emit('fdr.'+alg,f'{name}[{a}]',p)

    # Avoid DC projection effects in theoretical p-values: compare numerically
    # against the exact same rectangular observation and zero-padding policy.
    for c,(n,nw,k,nfft) in enumerate([(19,2.5,4,32),(62,3,5,128),(201,4,7,512)]):
        fs=80.
        t=np.arange(n)/fs
        x=.65*np.cos(2*np.pi*11.3*t+.18)+rng.normal(size=n)*.52
        y=.3*np.sin(2*np.pi*11.3*t+.38)+.28*x+rng.normal(size=n)*.33
        body.append(f'  let plan{c}=@mt.EigenPlan::new(@mt.dpss({n},{moon_value(nw)},{k}),80.0,{nfft})')
        body.append(f'  let x{c}=plan{c}.transform({array(x)},demean=false)')
        body.append(f'  let y{c}=plan{c}.transform({array(y)},demean=false)')
        body.append(f'  let g{c}=@inf.line_test(x{c})')
        body.append(f'  let j{c}=@inf.jackknife_psd(x{c})')
        body.append(f'  let pair{c}=@inf.jackknife_cross(x{c},y{c})')
        H=dpss(n,nw,Kmax=k,norm=2,sym=True)
        u=H.sum(axis=1)
        X=np.fft.rfft(H*x,n=nfft)
        Y=np.fft.rfft(H*y,n=nfft)
        crit=stats.t.ppf(.975,k-1)
        for b in sorted(set([0,1,3,nfft//7,nfft//2-2,nfft//2])):
            endpoint=b in (0,nfft//2)
            a=X[:,b]
            yb=Y[:,b]
            # Separate least-squares fit over the complex coefficient samples.
            coef=np.linalg.lstsq(u[:,None],a,rcond=None)[0][0]
            resid=a-u*coef
            F=(k-1)*abs(coef)**2*(u@u)/(resid.conj()@resid).real
            fac=1 if endpoint else 2
            p=stats.f.sf(F,fac,fac*(k-1))
            token=f'z{c}_{b}'
            body.append(f'  guard g{c}.at({b}) is Some({token}) else {{abort("missing line")}}')
            for field,value in [('coefficient_real',coef.real),('coefficient_imag',coef.imag),('statistic',F),('p_value',p)]:
                emit('harmonic.'+field,f'{token}.{field}',value)
            power=np.abs(a)**2
            psd=power.mean()*fac/fs
            log_leave=np.array([np.log(np.delete(power,j).mean()) for j in range(k)])
            se=np.sqrt((k-1)/k*np.sum((log_leave-log_leave.mean())**2))
            token=f'power{c}_{b}'
            body.append(f'  guard j{c}.values[{b}] is Some({token}) else {{abort("missing PSD interval")}}')
            for field,value in [('density',psd),('std_error_log',se),('interval.lower',psd*np.exp(-crit*se)),('interval.upper',psd*np.exp(crit*se))]:
                emit('jackknife.'+field,f'{token}.{field}',value)
            def coherence(a,b):
                v=np.vdot(a,b)
                return np.abs(v)**2/(np.vdot(a,a).real*np.vdot(b,b).real),np.angle(v)
            coh,phase=coherence(a,yb)
            r=np.array([coherence(np.delete(a,j),np.delete(yb,j)) for j in range(k)])
            zr=np.arctanh(np.sqrt(r[:,0]))
            stre=np.sqrt((k-1)/k*sum((zr-zr.mean())**2))
            z=np.arctanh(np.sqrt(coh))
            tkn=f'c{c}_{b}'
            body.append(f'  let {tkn}=pair{c}.values[{b}]')
            body.append(f'  guard {tkn}.coherence_interval is Some(lim{tkn}) && {tkn}.null_p is Some(p{tkn}) else {{abort("missing pair interval")}}')
            emit('coherence.lo',f'lim{tkn}.lower',np.tanh(max(0.,z-crit*stre))**2)
            emit('coherence.hi',f'lim{tkn}.upper',np.tanh(z+crit*stre)**2)
            emit('coherence.null',f'p{tkn}',stats.beta.sf(coh,fac/2,fac*(k-1)/2))
            if not endpoint:
                delta=np.angle(np.exp(1j*(r[:,1]-phase)))
                half=min(np.pi,crit*np.sqrt((k-1)/k*sum((delta-delta.mean())**2)))
                body.append(f'  guard {tkn}.phase_interval is Some(i{tkn}) else {{abort("missing phase interval")}}')
                emit('phase.halfwidth',f'i{tkn}.half_width',half)

    n=137
    fs=120.
    t=np.arange(n)/fs
    baseline=t-t.mean()
    true_freqs=np.array([14.38,28.72])
    def matrix(freq):
        cols=[np.ones(n),baseline]
        for f in freq: cols.extend([np.cos(2*np.pi*f*t),np.sin(2*np.pi*f*t)])
        return np.array(cols).T
    y=matrix(true_freqs)@np.array([1.2,.32,1.8,-.52,-.3,1.4])+rng.normal(size=n)*.04
    def residual(f):
        a=matrix(f)
        return a@np.linalg.lstsq(a,y,rcond=None)[0]-y
    opt=optimize.least_squares(residual, [14.25,28.5], bounds=([14.,28.2],[14.7,29.1]),ftol=1e-14,xtol=1e-14,gtol=1e-14)
    X=matrix(true_freqs)
    params=np.linalg.lstsq(X,y,rcond=None)[0]
    sigma=np.linalg.norm(y-X@params)/np.sqrt(n-X.shape[1])
    errors=sigma*np.sqrt(np.diag(np.linalg.inv(X.T@X)))
    body.extend([f'  let observed={array(y)}',
                 '  let fit=@inf.fit_harmonics(observed,120.0,[14.38,28.72],baseline=Linear)',
                 '  let refined=@inf.refine_harmonics(observed,120.0,[{lower:14.0,initial:14.25,upper:14.7},{lower:28.2,initial:28.5,upper:29.1}],baseline=Linear,grid_fraction=0.0000001,max_passes=10)'])
    emit('joint.offset','fit.offset_at_midpoint',params[0])
    emit('joint.slope','fit.slope_per_second',params[1])
    for j in range(2):
        for offset,field in enumerate(['cosine','sine']):
            emit('joint.'+field,f'fit.harmonics[{j}].{field}',params[2+2*j+offset])
            emit('joint.'+field+'_se',f'fit.harmonics[{j}].{field}_se',errors[2+2*j+offset])
        emit('refine.optimized_frequency',f'refined.fit.harmonics[{j}].frequency',opt.x[j],2e-6,1e-9)
    emit('refine.residual_rms','refined.fit.residual_rms',np.sqrt(np.mean(opt.fun**2)))

    # Single, predefined scan family over the two documented tide bands. The
    # strong broad PSD peak and a statistically coherent line make different
    # predictions across tapers; this physical-record check exercises both.
    with (ROOT/"examples/noaa-9414290-hourly.csv").open(encoding="utf8") as source:
        tide=np.array([float(row["height_m"]) for row in csv.DictReader(source)])
    fs_t, fft_t = 24., 2048
    tap=dpss(len(tide),2.5,Kmax=4,norm=2,sym=True)
    gain=tap.sum(1)
    tx=np.fft.rfft(tap*(tide-tide.mean()),n=fft_t)
    mu=(gain@tx)/(gain@gain)
    fline=3*(gain@gain)*abs(mu)**2/(abs(tx-gain[:,None]*mu)**2).sum(axis=0)
    prob=stats.f.sf(fline,2,6)
    grid=np.fft.rfftfreq(fft_t,1/fs_t)
    b1=np.flatnonzero((grid>=.7)&(grid<=1.3))
    b2=np.flatnonzero((grid>=1.65)&(grid<=2.25))
    family=np.r_[b1,b2].tolist()
    pp=prob[family]
    order=np.argsort(pp)
    holm=np.empty(len(family))
    holm[order]=np.minimum(1.,np.maximum.accumulate((len(family)-np.arange(len(family)))*pp[order]))
    selected=[int(b1[prob[b1].argmin()]),int(b2[prob[b2].argmin()])]
    body.extend([f'  let tide=@mt.eigencoefficients({array(tide)},24.0,@mt.dpss({len(tide)},2.5,4),2048)',
                 '  let tg=@inf.line_test(tide)',
                 '  let probs : Array[Double]=[]',
                 '  for bin in '+str(family)+' {guard tg.at(bin) is Some(v) else {abort("missing tide bin")}; probs.push(v.p_value)}',
                 '  let tq=@inf.adjust_pvalues(probs,Holm)'])
    tide_refs={}
    for band,b in zip(('diurnal','semidiurnal'),selected):
        j=family.index(b)
        body.append(f'  guard tg.at({b}) is Some(tb{b}) else {{abort("missing line")}}')
        emit('noaa.p', f'tb{b}.p_value', pp[j])
        emit('noaa.adjusted_p', f'tq[{j}]',holm[j])
        emit('noaa.amplitude_m',f'tb{b}.peak_amplitude',2*abs(mu[b]))
        tide_refs[band] = dict(cycles_per_day=float(grid[b]),p=float(pp[j]),holm_p=float(holm[j]),
                               amplitude_m=float(2*abs(mu[b])))
    tide_info={"station":"NOAA CO-OPS 9414290","samples":len(tide),"bins_in_joint_family":len(family),
               "reference":"SciPy DPSS + NumPy FFT + SciPy F.sf, Holm across both bands",
               "bands_cycles_per_day":[[.7,1.3],[1.65,2.25]],"strongest_line_in_each_band":tide_refs}
    # Independent consumer of the public APIs using sibling workspace members.
    # No source fixtures or generated adapter are written to the library.
    with tempfile.TemporaryDirectory(prefix="slepian-infer-",dir=ROOT.parent) as tmp:
        work=Path(tmp)
        client=work/"client"
        client.mkdir()
        (work/"moon.work").write_text('members = ["../'+ROOT.name+'","client"]\n',encoding="utf8")
        manifest=(ROOT/"moon.mod").read_text(encoding="utf8")
        name=re.search(r'^name\s*=\s*"([^"]+)"',manifest,re.M)[1]
        version=re.search(r'^version\s*=\s*"([^"]+)"',manifest,re.M)[1]
        (client/"moon.mod").write_text(f'name = "validation/infer"\nversion="0.0.1"\nimport {{ "{name}@{version}" }}\n',encoding="utf8")
        (client/"moon.pkg").write_text(f'import {{ "{name}" @mt, "{name}/inference" @inf, }}\npkgtype(kind: "executable")\n',encoding="utf8")
        source="fn probe() -> Unit raise @mt.MTError {\n"+"\n".join(body)+'\n}\nfn main { probe() catch { _ => abort("probe error") } }\n'
        (client/"main.mbt").write_text(source,encoding="utf8")
        proc=subprocess.run(["moon","run","--frozen","--target","wasm-gc","."],cwd=client,
                            encoding="utf8",errors="replace",capture_output=True,timeout=180)
        if proc.returncode:
            raise RuntimeError(proc.stderr[-4000:])
        vals=[float(v) for v in proc.stdout.splitlines() if v.strip()]
    assert len(vals)==len(refs), (len(vals),len(refs))
    groups={}
    failed=[]
    for (label,expected,atol,rtol), val in zip(refs,vals):
        err=abs(expected-val)
        g=groups.setdefault(label,{"values":0,"max_abs_error":0.,"atol":atol,"rtol":rtol})
        g["values"]+=1
        g["max_abs_error"]=max(g["max_abs_error"],err)
        if not math.isfinite(val) or err>atol+rtol*abs(expected):
            failed.append((label,val,expected))
    result={"pass":not failed,"backend":"wasm-gc","scipy":scipy.__version__,"numpy":np.__version__,
            "noaa_verified_against_moonbit":tide_info,"seed":48121,"compared_scalar_values":len(refs),"groups":groups,"differences":failed}
    output=json.dumps(result,indent=2,allow_nan=False)
    if args.report:args.report.write_text(output+"\n",encoding="utf8")
    print(output)
    return bool(failed)

if __name__=="__main__":
    raise SystemExit(main())

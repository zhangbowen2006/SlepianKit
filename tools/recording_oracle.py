"""Check the actual compiled MoonBit range reader against SciPy/stdlib WAVE.

Fresh binary fixtures and cropped output files are written to a temporary
directory. Nothing is downloaded and the JS transport performs no
sample decoding. Every assertion contributes to the process exit status.
"""
from argparse import ArgumentParser
import io
import json
from pathlib import Path
import struct
import subprocess
import tempfile
import warnings
import wave
import numpy as np
import scipy
from scipy.io import wavfile
from scipy.signal import csd, periodogram
from scipy.signal.windows import dpss

ROOT = Path(__file__).resolve().parents[1]
RATE = 44100


def chunk(tag, payload, endian="<"):
    return tag + struct.pack(endian+"I",len(payload)) + payload + bytes(len(payload)%2)


def riff(parts, kind=b"RIFF"):
    be = ">" if kind==b"RIFX" else "<"
    body=b"WAVE"+b"".join(parts)
    return kind+struct.pack(be+"I",len(body))+body


def basic_fmt(bits, ch=2, tag=1, endian="<"):
    stride=ch*(bits//8)
    return struct.pack(endian+"HHIIHH",tag,ch,RATE,RATE*stride,stride,bits)


def extensible(bits,valid,channels=2):
    return (basic_fmt(bits,channels,65534)+struct.pack("<HHIIHH",22,valid,
            (1<<channels)-1,1,0,16)+bytes.fromhex("800000aa00389b71"))


def make_metadata():
    bext=bytearray(602)
    bext[:7]=b"Tap run"
    bext[256:263]=b"Bench A"
    bext[320:330]=b"2026-11-26"
    bext[330:338]=b"11:12:13"
    struct.pack_into("<IIH",bext,338,123456,0,2)
    struct.pack_into("<5h",bext,412,-2300,310,-45,-2050,32767)
    cues=struct.pack("<I",2)
    for cid,pos in [(42,3),(77,15)]:
        cues+=struct.pack("<II4sIII",cid,pos,b"data",0,0,pos)
    adtl=(b"adtl"+chunk(b"labl",struct.pack("<I",42)+b"tap\0")
          +chunk(b"note",struct.pack("<I",42)+b"first take\0")
          +chunk(b"ltxt",struct.pack("<II",42,7)+bytes(12)))
    smpl=struct.pack("<9I",0,0,22676,60,0,0,0,1,0)+struct.pack("<6I",42,0,4,6,0,1)
    info=b"INFO"+chunk(b"INAM",b"DAQ window\0")
    return [chunk(b"bext",bext),chunk(b"cue ",cues),chunk(b"LIST",adtl),chunk(b"smpl",smpl),chunk(b"LIST",info)]


def extended(kind, fmt, audio,frames):
    junk=b"JUNK"+bytes([255])*4+b"xx"
    extra=chunk(b"fmt ",fmt)+junk+b"data"+bytes([255])*4+audio+bytes(len(audio)%2)
    ds_payload_size=40
    size=4+8+ds_payload_size+len(extra)
    ds=struct.pack("<QQQI4sQ",size,len(audio),frames if kind==b"RF64" else 0,1,b"JUNK",2)
    return kind+bytes([255])*4+b"WAVE"+chunk(b"ds64",ds)+extra


def normalize(arr):
    if arr.dtype.kind=="u": return (arr.astype(float)-128.)/128.
    if arr.dtype.kind=="i": return arr.astype(float)/float(2**(8*arr.itemsize-1))
    return arr.astype(float)


def inspect(path,start=0,count=0,ch=0,out=None):
    args=["node",str(ROOT/"tools/recording_cli.mjs"),str(path),str(start),str(count),str(ch)]
    if out is not None: args.append(str(out))
    p=subprocess.run(args,capture_output=True,text=True,encoding="utf-8")
    if p.returncode: raise ValueError(p.stderr.strip())
    return json.loads(p.stdout)


def marker_roundtrip(folder):
    """Compare encoded annotation bytes, including pieces absent from CuePoint."""
    cases = []
    for kind, order in [(b"RIFF","<"), (b"RIFX",">")]:
        def part(name, payload):
            return chunk(name, payload, order)
        def pack(fmt, *values):
            return struct.pack(order + fmt, *values)
        def cue(cid, position):
            return pack("II4sIII", cid, position, b"data", 0, 0, position)
        def region(length):
            # Includes the language, code page, purpose and legacy text.
            return part(b"ltxt", pack("II4sHHHH", 42, length, b"capt", 33, 12, 1, 1252)
                        + b"caf\xe9\0")
        label = part(b"labl", pack("I", 42) + b"caf\xe9\0")
        notes = part(b"note", pack("I", 42) + b"take 1\0") + part(b"note", pack("I", 42) + b"take 2\0")
        outside = part(b"labl", pack("I", 77) + b"outside\0")
        source = riff([part(b"fmt ", basic_fmt(16, endian=order)),
                       part(b"cue ", pack("I", 2) + cue(42, 3) + cue(77, 12)),
                       part(b"LIST", b"adtl" + label + outside),
                       part(b"LIST", b"adtl" + region(9) + notes),
                       part(b"data", bytes(16 * 4))], kind)
        src = folder / (kind.decode() + "-labels.wav")
        dest = src.with_name(src.stem + "-out.wav")
        src.write_bytes(source)
        inspect(src, 2, 6, 0, dest)
        data = dest.read_bytes()
        assert part(b"cue ", pack("I", 1) + cue(42, 1)) in data
        assert part(b"LIST", b"adtl" + label) in data
        assert part(b"LIST", b"adtl" + region(5) + notes) in data
        assert b"outside" not in data
        assert inspect(dest)["cues"] == [dict(id=42, frame=1, label="café", note="take 2", length=5)]
        cases.append(dict(container=kind.decode(), repeated_notes=2, preserved_code_page=1252,
                          preserved_purpose="capt", original_length=9, excerpt_length=5))
    return cases


def spectral_case(folder):
    rng=np.random.default_rng(8128)
    t=np.arange(1001)/2048.
    x=np.column_stack([0.3*np.sin(2*np.pi*224*t)+rng.normal(0,.08,len(t)),
                       0.15*np.cos(2*np.pi*224*t)+rng.normal(0,.07,len(t))])
    src=folder/"sensor-pair.wav"
    wavfile.write(src,2048,x)
    start,n,width,hop,nfft,k,nw=11,979,128,75,256,4,2.75
    options=[str(v) for v in [src,start,n,0,width,hop,nw,k,nfft]]
    cmd=["node",str(ROOT/"tools/recording_cli.mjs"),"--spectrum"]
    single=json.loads(subprocess.check_output(cmd+options,text=True))
    pair=json.loads(subprocess.check_output(cmd+options+["1"],text=True))
    win,lam=dpss(width,nw,k,sym=True,norm=2,return_ratios=True)
    matrices=[]; window_offsets=range(start,start+n-width+1,hop)
    for pos in window_offsets:
        a,b=x[pos:pos+width].T
        per=[]
        for h in win:
            common=dict(fs=2048,nfft=nfft,window=h,detrend="constant",scaling="density")
            f,pa=periodogram(a,**common)
            _,pb=periodogram(b,**common)
            _,z=csd(a,b,nperseg=width,noverlap=0,**common)
            per.append([pa,pb,z.real,z.imag])
        matrices.append(np.average(per,axis=0,weights=lam))
    px,py,re,im=np.mean(matrices,axis=0)
    ref=dict(auto_x=px,auto_y=py,real=re,imag=im,coherence=(re*re+im*im)/(px*py))
    axes_equal=np.array_equal(f,single["frequency"]) and np.array_equal(f,pair["frequency"])
    assert axes_equal and single["windows"]==len(matrices) and pair["tail"]==start+n-window_offsets[-1]-width
    errors={}
    for name,val in [("density",px),("minimum",np.min(matrices,axis=0)[0]),
                     ("maximum",np.max(matrices,axis=0)[0])]+list(ref.items()):
        observed=np.array((single if name in single else pair)[name])
        errors[name]=float(np.max(np.abs(observed-val)))
        np.testing.assert_allclose(observed,val,atol=1e-12,rtol=1e-10)
    return dict(independent_backend="SciPy periodogram + csd each DPSS taper and file window",
                fixture="seeded two-channel IEEE64 WAVE with unequal gains and quadrature line",
                windows=len(matrices),frequency_bins=len(f),max_abs_errors=errors,clock_hz=2048)


def upstream_examples():
    # Installed scipy wheels commonly include their own independent fixtures.
    # Never fetch, modify, or redistribute these files.
    data=Path(scipy.__file__).parent/"io/tests/data"
    names=["test-44100Hz-2ch-32bit-float-be.wav","test-44100Hz-2ch-32bit-float-le.wav",
           "test-44100Hz-be-1ch-4bytes.wav","test-44100Hz-le-1ch-4bytes-rf64.wav",
           "test-48000Hz-2ch-64bit-float-le-wavex.wav","test-8000Hz-be-3ch-5S-24bit.wav",
           "test-8000Hz-le-2ch-1byteu.wav","test-8000Hz-le-3ch-5S-24bit-rf64.wav"]
    rows=[]
    for name in names:
        path=data/name
        if not path.is_file(): continue
        fs,raw=wavfile.read(path)
        x=normalize(raw)
        if x.ndim==1: x=x[:,None]
        n=min(len(x),43)
        for ch in range(x.shape[1]):
            out=inspect(path,len(x)-n,n,ch)
            assert out["rate"]==fs and out["frames"]==len(x)
            np.testing.assert_array_equal(out["samples"],x[-n:,ch])
        rows.append(dict(name=name,frames=len(x),channels=x.shape[1],compared=n*x.shape[1]))
    return rows


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--report",type=Path)
    args=ap.parse_args()
    subprocess.run(["moon","build","--release","--deny-warn","--target","js","tools/recording_host"],cwd=ROOT,check=True)
    ints=np.array([[-32768,0],[-20,13],[32767,-1],[0,-10],[32500,-32123],
                   [31,283],[1444,-3333],[-32768,32767],[2,-3],[42,100],
                   [-21,95],[33,4200],[-99,17],[-433,222],[27,-102],[100,-43]],dtype=np.int16)
    cases=[]
    def add(name,data,ref,decoder="scipy"):
        cases.append((name,bytes(data),ref,decoder))
    for dtype in [np.uint8,np.int16,np.int32,np.float32,np.float64]:
        if dtype==np.uint8: x=(ints.astype(np.int32)//256+128).astype(dtype)
        elif dtype==np.int32:x=ints.astype(dtype)*65536+17
        elif dtype in [np.float32,np.float64]: x=(ints.astype(dtype)/16384.0)
        else:x=ints
        s=io.BytesIO()
        wavfile.write(s,RATE,x)
        add("scipy-"+np.dtype(dtype).name,s.getvalue(),normalize(x))
    x=ints.astype(np.int32)*256+19
    payload=b"".join((int(v)&0xffffff).to_bytes(3,"little") for v in x.flat)
    f=io.BytesIO()
    with wave.open(f,"wb") as w:
        w.setparams((2,3,RATE,0,"NONE","none"))
        w.writeframes(payload)
    add("stdlib-pcm24",f.getvalue(),x/(2**23))
    add("rifx-pcm16",riff([chunk(b"fmt ",basic_fmt(16,endian=">"),">"),
        chunk(b"data",ints.astype(">i2").tobytes(),">")],b"RIFX"),normalize(ints))
    x20=ints.astype(np.int32)*16+5
    data20=b"".join((int(v)<<4 & 0xffffff).to_bytes(3,"little") for v in x20.flat)
    add("extensible-20-in-24",riff([chunk(b"fmt ",extensible(24,20)),chunk(b"data",data20)]),x20/(2**19))
    for kind in [b"RF64",b"BW64"]:
        # SciPy's RF64 reader does not resolve sentinel JUNK from a ds64 table;
        # expected values originate from the original NumPy array instead.
        add(kind.decode()+"-ds64-table",extended(kind,basic_fmt(16),ints.tobytes(),len(ints)),normalize(ints),"numpy")
    add("bwf-v2-cues-loops",riff([chunk(b"fmt ",basic_fmt(16))]+make_metadata()+[chunk(b"data",ints.tobytes())]),normalize(ints))
    rows=[]; sample_checks=0; rejections=[]
    with tempfile.TemporaryDirectory(prefix="slepiankit-recording-") as tmp:
        root=Path(tmp)
        for name,raw,ref,decoder in cases:
            src=root/(name+".wav"); src.write_bytes(raw)
            if decoder=="scipy":
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore",wavfile.WavFileWarning)
                    fs,read=wavfile.read(io.BytesIO(raw))
                assert fs==RATE and np.array_equal(normalize(read),ref),name
            diff=0.
            for ch in range(ref.shape[1]):
                actual=inspect(src,1,len(ref)-2,ch)
                v=ref[1:-1,ch]
                diff=max(diff,float(np.max(abs(v-np.array(actual["samples"])))))
                assert actual["rate"]==RATE and actual["frames"]==len(ref)
                assert abs(actual["stats"]["rms"]-float(np.sqrt(np.mean(v*v))))<2e-13
                assert abs(actual["stats"]["std"]-float(np.std(v)))<2e-13
                sample_checks+=len(v)
            assert diff==0.,(name,diff)
            dest=root/(name+"-clip.wav")
            inspect(src,2,6,1,dest)
            back=inspect(dest,0,6,1)
            assert np.array_equal(back["samples"],ref[2:8,1])
            sample_checks+=6
            if decoder=="scipy" or name.startswith("RF64"):
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore",wavfile.WavFileWarning)
                    fs,subset=wavfile.read(dest)
                assert fs==RATE and np.array_equal(normalize(subset),ref[2:8]),name
                sample_checks+=subset.size
            if name=="bwf-v2-cues-loops":
                assert back["cues"]==[dict(id=42,frame=1,label="tap",note="first take",length=5)],back["cues"]
                assert back["loops"]==[dict(id=42,first=2,last=4)]
                assert back["broadcast"]["reference"]=="123458" and back["broadcast"]["loudness"] is None
                assert back["info"]==[dict(key="INAM",value="DAQ window")]
            rows.append(dict(case=name,reference=decoder,sample_max_abs_error=diff,slice_frames=6))
        negatives={
          "short-header":b"RIFF",
          "declared-too-long":b"RIFF"+struct.pack("<I",333)+b"WAVE",
          "invalid-align":riff([chunk(b"fmt ",basic_fmt(16)[:12]+struct.pack("<HH",1,16)),chunk(b"data",ints.tobytes())]),
          "truncated-frame":riff([chunk(b"fmt ",basic_fmt(16)),chunk(b"data",b"abc")]),
          "compressed-audio":riff([chunk(b"fmt ",basic_fmt(16,tag=7)),chunk(b"data",ints.tobytes())]),
          "duplicate-data":riff([chunk(b"fmt ",basic_fmt(16)),chunk(b"data",b""),chunk(b"data",b"")]),
          "truncated-cue":riff([chunk(b"fmt ",basic_fmt(16)),chunk(b"cue ",struct.pack("<I",1)),chunk(b"data",ints.tobytes())]),
          "missing-ds64":b"RF64"+bytes([255])*4+b"WAVE"+chunk(b"fmt ",basic_fmt(16)),
        }
        for key,value in negatives.items():
            src=root/(key+".wav");src.write_bytes(value)
            try:inspect(src)
            except ValueError:rejections.append(key)
            else:raise AssertionError(key+" was accepted")
        spectra=spectral_case(root)
        markers=marker_roundtrip(root)
    report=dict(scipy=scipy.__version__,numpy=np.__version__,cases=rows,rejected=rejections,
                samples_compared=sample_checks,spectral_pipeline=spectra,
                installed_scipy_fixtures=upstream_examples(), marker_roundtrip=markers)
    report["pass"]=True
    result=json.dumps(report,indent=2)
    if args.report:args.report.write_text(result+"\n",encoding="utf8")
    print(result)

if __name__=="__main__":main()

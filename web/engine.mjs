/** Scalar ABI, no JS numerical kernel. Each configuration owns a Wasm instance. */
export async function loadEngine(bytes) {
  const module = await WebAssembly.compile(bytes);
  if (WebAssembly.Module.imports(module).length) throw new Error('Expected a standalone Wasm module');
  return { configure({n, fs, nw, k, nfft, weighting = 'eigen', demean = true}) {
    const modes = ['equal','eigen','adaptive'];
    if (![n,k,nfft].every(Number.isSafeInteger) || n < 2 || n > 8192 || k < 1 || k > Math.min(n,32) ||
        nfft < n || nfft > 65536 || (nfft & (nfft-1)) !== 0 ||
        !Number.isFinite(fs) || fs <= 0 || !Number.isFinite(nw) || !modes.includes(weighting) ||
        typeof demean !== 'boolean') throw new RangeError('Invalid spectrum configuration');
    const e = new WebAssembly.Instance(module, {}).exports;
    const bins = e.configure(n, fs, nw, k, nfft, modes.indexOf(weighting), Number(demean));
    if (bins < 0) throw new RangeError('Invalid bandwidth, frequency grid or taper parameters');
    const read = field => Array.from({length: bins}, (_,i)=>e.bin_value(i,field));
    const validate = x => {
      if (!(Array.isArray(x) || ArrayBuffer.isView(x)) || x.length !== n || !Array.from(x).every(Number.isFinite))
        throw new RangeError('Expected a complete frame of finite numeric samples');
    };
    return {
      run(x) {
        validate(x);
        for (let i=0; i<n; i++) if(e.put(i,x[i]) !== 0) throw new Error('Frame write failed');
        if (e.calculate() !== bins) throw new RangeError('Spectrum outside the numerical range');
        return {frequencies:read(0), density:read(1), dof:read(2), iterations:e.status(0), converged:e.status(1) === 1};
      },
      // Paired spectra always use concentration weights for both channels.
      // The configured weighting selects the single-channel run() estimator only.
      cross(x, y) {
        validate(x); validate(y);
        if (k < 2) throw new RangeError('Coherence requires two or more tapers');
        for (let i=0;i<n;i++) {
          if(e.put(i,x[i]) !== 0 || e.put_second(i,y[i]) !== 0) throw new Error('Paired frame write failed');
        }
        if (e.calculate_cross() !== bins) throw new RangeError('Unsupported cross spectrum or numerical range');
        const field = f => Array.from({length:bins},(_,i)=>e.cross_value(i,f));
        return {frequencies:field(0),real:field(1),imag:field(2),coherence:field(3).map(v=>Number.isNaN(v)?null:v)};
      },
      tapers() {
        return {vectors:Array.from({length:k},(_,a)=>Array.from({length:n},(_,i)=>e.window_value(a,i))),
                ratios:Array.from({length:k},(_,a)=>e.ratio(a))};
      }
    };
  }};
}

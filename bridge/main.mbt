///|
/// One job per Wasm instance. Only i32 and f64 cross the host boundary.
priv struct Job {
  bank : @mt.Tapers
  input : Array[Double]
  second : Array[Double]
  fs : Double
  nfft : Int
  weighting : @mt.Weighting
  demean : Bool
  mut written : Int
  mut written_y : Int
  mut cross : @mt.CrossSpectrum?
  mut spec : @mt.Spectrum?
}

///|
let current : Ref[Job?] = Ref(None)

///|
pub fn configure(n : Int, fs : Double, nw : Double, k : Int, nfft : Int, mode : Int, demean : Int) -> Int {
  current.val = None
  guard n >= 2 && n <= nfft && nfft <= 65536 && (nfft & (nfft - 1)) == 0 &&
    fs > 0.0 && !fs.is_inf() && fs / nfft.to_double() > 0.0 &&
    (demean == 0 || demean == 1) else { return -1 }
  let weighting : @mt.Weighting = match mode {
    0 => Equal
    1 => Eigen
    2 => Adaptive
    _ => return -1
  }
  let bank = @mt.dpss(n, nw, k) catch { _ => return -2 }
  current.val = Some({bank, input: Array::make(n, 0.0), second: Array::make(n,0.0), fs, nfft, weighting, demean: demean == 1, written: 0, written_y: 0, spec: None, cross: None})
  nfft / 2 + 1
}

///|
pub fn put(i : Int, x : Double) -> Int {
  guard current.val is Some(job) else { return -1 }
  guard i == job.written && i >= 0 && i < job.input.length() && !x.is_nan() && !x.is_inf() else { return -1 }
  if i == 0 { job.spec = None; job.cross = None }
  job.input[i] = x
  job.written += 1
  0
}

///|
pub fn calculate() -> Int {
  guard current.val is Some(job) else { return -1 }
  guard job.written == job.input.length() else { return -2 }
  job.written = 0
  job.written_y = 0
  let result = @mt.estimate(job.input, job.fs, job.bank, job.nfft, job.weighting, demean=job.demean) catch { _ => return -3 }
  job.spec = Some(result)
  result.density.length()
}

///|
pub fn bin_value(b : Int, field : Int) -> Double {
  guard current.val is Some(job) && job.spec is Some(s) && b >= 0 && b < s.density.length() else { return 0.0 / 0.0 }
  match field { 0 => s.frequencies[b]; 1 => s.density[b]; 2 => s.dof[b]; _ => 0.0 / 0.0 }
}

///|
pub fn window_value(k : Int, i : Int) -> Double {
  guard current.val is Some(job) && k >= 0 && k < job.bank.vectors.length() && i >= 0 && i < job.input.length() else { return 0.0 / 0.0 }
  job.bank.vectors[k][i]
}

///|
pub fn ratio(k : Int) -> Double {
  guard current.val is Some(job) && k >= 0 && k < job.bank.ratios.length() else { return 0.0 / 0.0 }
  job.bank.ratios[k]
}

///|
pub fn status(field : Int) -> Int {
  guard current.val is Some(job) && job.spec is Some(s) else { return -1 }
  match field { 0 => s.iterations; 1 => if s.converged { 1 } else { 0 }; _ => -1 }
}

///|
pub fn put_second(i : Int, x : Double) -> Int {
  guard current.val is Some(job) && i == job.written_y && i >= 0 && i < job.second.length() &&
    !x.is_nan() && !x.is_inf() else { return -1 }
  job.second[i] = x
  job.written_y += 1
  0
}

///|
pub fn calculate_cross() -> Int {
  guard current.val is Some(job) && job.written == job.input.length() && job.written_y == job.input.length() else { return -1 }
  job.written = 0
  job.written_y = 0
  let s = @mt.cross_spectrum(job.input,job.second,job.fs,job.bank,job.nfft,demean=job.demean) catch { _ => return -2 }
  job.cross = Some(s)
  s.real.length()
}

///|
pub fn cross_value(b : Int, field : Int) -> Double {
  guard current.val is Some(job) && job.cross is Some(s) && b >= 0 && b < s.real.length() else { return 0.0 / 0.0 }
  match field {
    0 => s.frequencies[b]
    1 => s.real[b]
    2 => s.imag[b]
    3 => match s.coherence[b] { Some(g) => g; None => 0.0 / 0.0 }
    _ => 0.0 / 0.0
  }
}

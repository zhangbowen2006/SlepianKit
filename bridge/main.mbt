///|
/// One job per Wasm instance. Only i32 and f64 cross the host boundary.
priv struct Job {
  bank : @mt.Tapers
  input : Array[Double]
  second : Array[Double]
  fs : Double
  nfft : Int32
  weighting : @mt.Weighting
  demean : Bool
  mut written : Int32
  mut written_y : Int32
  mut cross : @mt.CrossSpectrum?
  mut spec : @mt.Spectrum?
}

///|
let current : Ref[Job?] = Ref(None)

///|
#export_name("configure")
pub fn configure(
  n : Int32,
  fs : Double,
  nw : Double,
  k : Int32,
  nfft : Int32,
  mode : Int32,
  demean : Int32,
) -> Int32 {
  current.val = None
  @mt.validate_grid(n, nfft, fs) catch {
    _ => return -1
  }
  guard demean == 0 || demean == 1 else { return -1 }
  let weighting : @mt.Weighting = match mode {
    0 => Equal
    1 => Eigen
    2 => Adaptive
    _ => return -1
  }
  let bank = @mt.dpss(n, nw, k) catch { _ => return -2 }
  current.val = Some({
    bank,
    input: Array::make(n, 0.0),
    second: Array::make(n, 0.0),
    fs,
    nfft,
    weighting,
    demean: demean == 1,
    written: 0,
    written_y: 0,
    spec: None,
    cross: None,
  })
  nfft / 2 + 1
}

///|
#export_name("put")
pub fn put(i : Int32, x : Double) -> Int32 {
  guard current.val is Some(job) else { return -1 }
  guard i == job.written &&
    i >= 0 &&
    i < job.input.length() &&
    !x.is_nan() &&
    !x.is_inf() else {
    return -1
  }
  if i == 0 {
    job.spec = None
    job.cross = None
  }
  job.input[i] = x
  job.written += 1
  0
}

///|
#export_name("calculate")
pub fn calculate() -> Int32 {
  guard current.val is Some(job) else { return -1 }
  guard job.written == job.input.length() else { return -2 }
  job.written = 0
  job.written_y = 0
  let result = @mt.estimate(
    job.input,
    job.fs,
    job.bank,
    job.nfft,
    job.weighting,
    demean=job.demean,
  ) catch {
    _ => return -3
  }
  job.spec = Some(result)
  result.density.length()
}

///|
#export_name("bin_value")
pub fn bin_value(b : Int32, field : Int32) -> Double {
  guard current.val is Some(job) &&
    job.spec is Some(s) &&
    b >= 0 &&
    b < s.density.length() else {
    return 0.0 / 0.0
  }
  match field {
    0 => s.frequencies[b]
    1 => s.density[b]
    2 => s.dof[b]
    _ => 0.0 / 0.0
  }
}

///|
#export_name("window_value")
pub fn window_value(k : Int32, i : Int32) -> Double {
  guard current.val is Some(job) &&
    k >= 0 &&
    k < job.bank.vectors.length() &&
    i >= 0 &&
    i < job.input.length() else {
    return 0.0 / 0.0
  }
  job.bank.vectors[k][i]
}

///|
#export_name("ratio")
pub fn ratio(k : Int32) -> Double {
  guard current.val is Some(job) && k >= 0 && k < job.bank.ratios.length() else {
    return 0.0 / 0.0
  }
  job.bank.ratios[k]
}

///|
#export_name("status")
pub fn status(field : Int32) -> Int32 {
  guard current.val is Some(job) && job.spec is Some(s) else { return -1 }
  match field {
    0 => s.iterations
    1 => if s.converged { 1 } else { 0 }
    _ => -1
  }
}

///|
#export_name("put_second")
pub fn put_second(i : Int32, x : Double) -> Int32 {
  guard current.val is Some(job) &&
    i == job.written_y &&
    i >= 0 &&
    i < job.second.length() &&
    !x.is_nan() &&
    !x.is_inf() else {
    return -1
  }
  job.second[i] = x
  job.written_y += 1
  0
}

///|
#export_name("calculate_cross")
pub fn calculate_cross() -> Int32 {
  guard current.val is Some(job) &&
    job.written == job.input.length() &&
    job.written_y == job.input.length() else {
    return -1
  }
  job.written = 0
  job.written_y = 0
  let s = @mt.cross_spectrum(
    job.input,
    job.second,
    job.fs,
    job.bank,
    job.nfft,
    demean=job.demean,
  ) catch {
    _ => return -2
  }
  job.cross = Some(s)
  s.real.length()
}

///|
#export_name("cross_value")
pub fn cross_value(b : Int32, field : Int32) -> Double {
  guard current.val is Some(job) &&
    job.cross is Some(s) &&
    b >= 0 &&
    b < s.real.length() else {
    return 0.0 / 0.0
  }
  match field {
    0 => s.frequencies[b]
    1 => s.real[b]
    2 => s.imag[b]
    3 =>
      match s.coherence[b] {
        Some(g) => g
        None => 0.0 / 0.0
      }
    _ => 0.0 / 0.0
  }
}

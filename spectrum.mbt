///|
/// How to combine the individual tapered power estimates.
pub(all) enum Weighting {
  Equal
  Eigen
  Adaptive
}

///|
/// Frequencies in Hz and a one-sided PSD in squared input units per Hz.
/// `dof` is a local equivalent degrees-of-freedom approximation. DC and
/// Nyquist use real, rather than complex, Fourier coefficients. An adaptive
/// estimate carries the maximum iteration count and an all-bins success flag.
pub(all) struct Spectrum {
  frequencies : Array[Double]
  density : Array[Double]
  dof : Array[Double]
  iterations : Int32
  converged : Bool
}

///|
/// Radix-2 Cooley-Tukey transform in bit-reversed order, followed by
/// increasingly long butterflies. Both work arrays have equal power-of-two
/// length. The forward transform follows NumPy's negative-sign convention.
fn fft_inplace(re : Array[Double], im : Array[Double], inverse : Bool) -> Unit {
  let n = re.length()
  let mut j = 0
  for i in 1..<n {
    let mut bit = n / 2
    while j >= bit && bit > 0 {
      j = j - bit
      bit = bit / 2
    }
    j = j + bit
    if i < j {
      let a = re[i]
      re[i] = re[j]
      re[j] = a
      let b = im[i]
      im[i] = im[j]
      im[j] = b
    }
  }
  let mut span = 2
  while span <= n {
    let half = span / 2
    let angle = (if inverse { 2.0 } else { -2.0 }) * @math.PI / span.to_double()
    let wr = @math.cos(angle)
    let wi = @math.sin(angle)
    let mut base = 0
    while base < n {
      let mut tr = 1.0
      let mut ti = 0.0
      for lane in 0..<half {
        let left = base + lane
        let right = left + half
        let vr = tr * re[right] - ti * im[right]
        let vi = tr * im[right] + ti * re[right]
        let ur = re[left]
        let ui = im[left]
        re[left] = ur + vr
        im[left] = ui + vi
        re[right] = ur - vr
        im[right] = ui - vi
        let next_r = tr * wr - ti * wi
        ti = tr * wi + ti * wr
        tr = next_r
      }
      base = base + span
    }
    span = span * 2
  }
  if inverse {
    let inv_n = 1.0 / n.to_double()
    for i in 0..<n {
      re[i] = re[i] * inv_n
      im[i] = im[i] * inv_n
    }
  }
}

///|
fn spec_finite(v : Double) -> Bool {
  !v.is_nan() && !v.is_inf()
}

///|
/// Extract floor(log2(x)) from finite positive binary64, even for subnormals.
/// Scaling with exact powers of two preserves small variations on a large DC
/// component and avoids overflow when the physical unit is exceptionally large.
fn spec_exponent(x : Double) -> Int32 {
  if x == 0.0 {
    return 0
  }
  let eb = ((x.reinterpret_as_int64() >> 52) & 2047L).to_int()
  if eb == 0 {
    spec_exponent(x * 18014398509481984.0) - 54
  } else {
    eb - 1023
  }
}

///|
fn spec_prepare(
  x : Array[Double],
  demean : Bool,
) -> (Array[Double], Double, Int32) raise MTError {
  let mut largest = 0.0
  for v in x {
    guard spec_finite(v) else { raise Invalid("samples must be finite") }
    largest = largest.max(v.abs())
  }
  let exp = spec_exponent(largest)
  let u = Array::makei(x.length(), i => @math.scalbn(x[i], -exp))
  if demean {
    let anchor = u[0]
    // Kahan summation on differences keeps nearly constant records accurate.
    let mut sum = 0.0
    let mut c = 0.0
    for i in 0..<u.length() {
      u[i] = u[i] - anchor
      let y = u[i] - c
      let t = sum + y
      c = t - sum - y
      sum = t
    }
    let mean = sum / u.length().to_double()
    for i in 0..<u.length() {
      u[i] = u[i] - mean
    }
  }
  let mut ss = 0.0
  for v in u {
    ss += v * v
  }
  (u, ss / u.length().to_double(), exp)
}

///|
fn spec_validate_tapers(tapers : Tapers, n : Int32) -> Unit raise MTError {
  let k = tapers.vectors.length()
  guard k >= 1 && k <= 32 && k <= n && tapers.ratios.length() == k else {
    raise Invalid("need 1..min(32,n) tapers and matching concentration ratios")
  }
  let mut any_positive = false
  for a in 0..<k {
    let ratio = tapers.ratios[a]
    guard spec_finite(ratio) && ratio >= 0.0 && ratio <= 1.0 else {
      raise Invalid("concentration ratio outside [0,1]")
    }
    any_positive = any_positive || ratio > 0.0
    let h = tapers.vectors[a]
    guard h.length() == n else {
      raise Invalid("taper and sample lengths differ")
    }
    let mut energy = 0.0
    for v in h {
      energy += v * v
    }
    guard spec_finite(energy) && (energy - 1.0).abs() <= 1.0e-7 else {
      raise Invalid("tapers must be finite with unit energy")
    }
    for b in 0..<a {
      let mut dot = 0.0
      let other = tapers.vectors[b]
      for t in 0..<n {
        dot += h[t] * other[t]
      }
      guard dot.abs() <= 1.0e-7 else {
        raise Invalid("tapers must be orthogonal")
      }
    }
  }
  guard any_positive else { raise Invalid("all concentration ratios are zero") }
}

///|
/// Return the weighted spectral mean and equivalent number of tapers.
/// Rescale before squaring to handle uniformly tiny weights.
fn spec_combine(
  powers : Array[Array[Double]],
  bin : Int32,
  weights : Array[Double],
) -> (Double, Double) {
  let mut top = 0.0
  for w in weights {
    top = top.max(w)
  }
  let mut sum = 0.0
  let mut sum_sq = 0.0
  let mut weighted = 0.0
  for a in 0..<weights.length() {
    let w = weights[a] / top
    weighted += w * powers[a][bin]
    sum += w
    sum_sq += w * w
  }
  (weighted / sum, sum * sum / sum_sq)
}

///|
/// Work in discrete (two-sided, per cycle/sample) units until the very end.
/// Dividing by the smallest denominator among positive lambda avoids forming
/// tiny squared adaptive weights when a bin lies in a deep spectral trough.
fn spec_adapt(
  ratios : Array[Double],
  weights : Array[Double],
  s : Double,
  variance : Double,
) -> Unit {
  let mut min_den = 1.7976931348623157e308
  let mut perfect = false
  for r in ratios {
    if r > 0.0 {
      let den = r * s + (1.0 - r) * variance
      min_den = min_den.min(den)
      perfect = perfect || den == 0.0
    }
  }
  for a in 0..<ratios.length() {
    let r = ratios[a]
    let den = r * s + (1.0 - r) * variance
    weights[a] = if r == 0.0 {
      0.0
    } else if perfect {
      // Limiting weights at a zero bin. At zero signal power all eigenspectra
      // vanish and the nominal concentration weights define a finite DOF.
      if variance == 0.0 || den == 0.0 {
        r
      } else {
        0.0
      }
    } else {
      let q = min_den / den
      r * q * q
    }
  }
}

///|
/// Validate a record length, FFT size and exactly representable bin spacing.
/// A rounded subnormal spacing can collapse adjacent frequency centers.
pub fn validate_grid(
  n : Int32,
  nfft : Int32,
  fs : Double,
) -> Unit raise MTError {
  guard n >= 2 && n <= nfft && nfft <= 65536 && (nfft & (nfft - 1)) == 0 else {
    raise Invalid("nfft must be a power of two in [n,65536], n >= 2")
  }
  let df = fs / nfft.to_double()
  guard spec_finite(fs) && fs > 0.0 && df > 0.0 && df * nfft.to_double() == fs else {
    raise Invalid(
      "sample rate must be finite and support the requested frequency grid",
    )
  }
}

///|
fn spec_transform(
  u : Array[Double],
  h : Array[Double],
  re : Array[Double],
  im : Array[Double],
) -> Unit {
  for i in 0..<re.length() {
    re[i] = if i < u.length() { u[i] * h[i] } else { 0.0 }
    im[i] = 0.0
  }
  fft_inplace(re, im, false)
}

///|
/// Estimate a density for one finite, uniformly sampled real record.
/// Supply symmetric, unit-L2 DPSS from `dpss`. Zero-padding changes bin spacing
/// but cannot increase the resolving power of the tapers. `nfft` must be a
/// power of two in 2..65536 and at least the record length. The adaptive
/// estimator seeds with the first two eigenspectra (one for a single taper).
/// Tapers should therefore be supplied in decreasing concentration order.
/// With `demean=false` the adaptive broadband level is the raw mean square.
pub fn estimate(
  samples : Array[Double],
  fs : Double,
  tapers : Tapers,
  nfft : Int32,
  weighting : Weighting,
  demean~ : Bool = true,
  max_iter~ : Int32 = 100,
  tolerance~ : Double = 1.0e-8,
) -> Spectrum raise MTError {
  let n = samples.length()
  validate_grid(n, nfft, fs)
  guard max_iter > 0 &&
    max_iter <= 1000 &&
    spec_finite(tolerance) &&
    tolerance > 0.0 &&
    tolerance < 1.0 else {
    raise Invalid("need max_iter in 1..1000 and tolerance in (0,1)")
  }
  spec_validate_tapers(tapers, n)
  let (u, variance, input_exp) = spec_prepare(samples, demean)
  let bins = nfft / 2 + 1
  let k = tapers.vectors.length()
  let powers : Array[Array[Double]] = []
  let re = Array::make(nfft, 0.0)
  let im = Array::make(nfft, 0.0)
  for a in 0..<k {
    spec_transform(u, tapers.vectors[a], re, im)
    powers.push(Array::makei(bins, b => re[b] * re[b] + im[b] * im[b]))
  }
  let frequencies = Array::makei(bins, b => {
    b.to_double() / nfft.to_double() * fs
  })
  let density = Array::make(bins, 0.0)
  let dof = Array::make(bins, 0.0)
  let weights = Array::makei(k, a => {
    if weighting is Equal {
      1.0
    } else {
      tapers.ratios[a]
    }
  })
  let fs_exp = spec_exponent(fs)
  let fs_mantissa = @math.scalbn(fs, -fs_exp)
  let mut iterations = 0
  let mut converged = true
  for b in 0..<bins {
    let (p, effective) = if weighting is Adaptive {
      let mut old = if k > 1 {
        (powers[0][b] + powers[1][b]) * 0.5
      } else {
        powers[0][b]
      }
      let mut eff = 0.0
      let mut settled = false
      for i in 1..<=max_iter {
        spec_adapt(tapers.ratios, weights, old, variance)
        let (next, e) = spec_combine(powers, b, weights)
        eff = e
        // Symmetric relative difference also handles identically zero bins.
        settled = (next - old).abs() <= tolerance * next.max(old)
        old = next
        iterations = iterations.max(i)
        if settled {
          break
        }
      }
      converged = converged && settled
      (old, eff)
    } else {
      spec_combine(powers, b, weights)
    }
    let side = if b == 0 || b == bins - 1 { 1.0 } else { 2.0 }
    // Keep the physical-unit scaling out of intermediate products. For
    // example, a 1e160 input sampled at 1e100 Hz can have a finite PSD.
    density[b] = @math.scalbn(side * p / fs_mantissa, 2 * input_exp - fs_exp)
    guard spec_finite(density[b]) && spec_finite(effective) else {
      raise Numerical("spectral density exceeds the finite binary64 range")
    }
    dof[b] = side * effective
  }
  { frequencies, density, dof, iterations, converged, }
}

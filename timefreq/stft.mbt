///|
pub(all) suberror FrameError {
  InvalidFrame(String)
  FrameNumerical(String)
}

///|
pub(all) enum Window {
  Rectangular
  Hann
  Hamming
  Blackman
  BlackmanHarris
  FlatTop
  Tukey(Double)
  Kaiser(Double)
  Custom(Array[Double])
}

///|
pub(all) enum Padding {
  Drop
  Zeros
  Reflect
}

///|
fn finite(x : Double) -> Bool {
  !x.is_nan() && !x.is_inf()
}

///|
fn bessel0(x : Double) -> Double {
  let r = x * x / 4.0
  let mut a = 1.0
  let mut s = 1.0
  for j in 1..<=120 {
    a *= r / (j.to_double() * j.to_double())
    s += a
    if a <= 2.0e-16 * s {
      break
    }
  }
  s
}

///|
/// Periodic windows use a length-N denominator, matching SciPy get_window
/// with fftbins=True. Symmetric mode uses N-1 (for FIR design or comparison).
pub fn window(
  shape : Window,
  n : Int32,
  periodic~ : Bool = true,
) -> Array[Double] raise FrameError {
  guard n >= 1 && n <= 262144 else {
    raise InvalidFrame("window length outside supported range")
  }
  match shape {
    Custom(a) => {
      guard a.length() == n && a.iter().all(finite) else {
        raise InvalidFrame("custom window shape or value")
      }
      return a.copy()
    }
    Kaiser(beta) => {
      guard finite(beta) && beta >= 0.0 && beta <= 80.0 else {
        raise InvalidFrame("Kaiser beta must be in [0,80]")
      }
    }
    Tukey(alpha) => {
      guard finite(alpha) && alpha >= 0.0 && alpha <= 1.0 else {
        raise InvalidFrame("Tukey fraction must be in [0,1]")
      }
    }
    _ => ()
  }
  if n == 1 {
    return [1.0]
  }
  let denominator = (if periodic { n } else { n - 1 }).to_double()
  let knorm = match shape {
    Kaiser(b) => bessel0(b)
    _ => 1.0
  }
  Array::makei(n, fn(i) {
    let t = i.to_double() / denominator
    let a = 2.0 * @math.PI * t
    match shape {
      Rectangular => 1.0
      Hann => 0.5 - 0.5 * @math.cos(a)
      Hamming => 0.54 - 0.46 * @math.cos(a)
      Blackman => 0.42 - 0.5 * @math.cos(a) + 0.08 * @math.cos(2.0 * a)
      BlackmanHarris =>
        0.35875 -
        0.48829 * @math.cos(a) +
        0.14128 * @math.cos(2.0 * a) -
        0.01168 * @math.cos(3.0 * a)
      FlatTop =>
        0.21557895 -
        0.41663158 * @math.cos(a) +
        0.277263158 * @math.cos(2.0 * a) -
        0.083578947 * @math.cos(3.0 * a) +
        0.006947368 * @math.cos(4.0 * a)
      Tukey(alpha) =>
        if alpha == 0.0 {
          1.0
        } else if t < alpha / 2.0 {
          0.5 * (1.0 + @math.cos(@math.PI * (2.0 * t / alpha - 1.0)))
        } else if t > 1.0 - alpha / 2.0 {
          0.5 *
          (1.0 + @math.cos(@math.PI * (2.0 * t / alpha - 2.0 / alpha + 1.0)))
        } else {
          1.0
        }
      Kaiser(beta) => {
        let z = 2.0 * t - 1.0
        bessel0(beta * (1.0 - z * z).max(0.0).sqrt()) / knorm
      }
      Custom(_) => 0.0
    }
  })
}

///|
pub(all) struct WindowStats {
  energy : Double
  coherent_gain : Double
  enbw_hz : Double?
  overlap_energy_min : Double
  overlap_energy_max : Double
  invertible : Bool
}

///|
pub struct Plan {
  priv w : Array[Double]
  priv hop : Int32
  priv rate : Double
  priv transform : @tf.FourierPlan
  priv stats : WindowStats
}

///|
pub fn plan(
  shape : Window,
  n : Int32,
  hop : Int32,
  nfft : Int32,
  fs : Double,
  periodic~ : Bool = true,
) -> Plan raise FrameError {
  guard hop >= 1 &&
    hop <= n &&
    n >= 1 &&
    nfft >= n &&
    nfft <= 262144 &&
    finite(fs) &&
    fs > 0.0 &&
    fs / nfft.to_double() > 0.0 else {
    raise InvalidFrame("invalid frame, hop, sampling rate or transform size")
  }
  let w = window(shape, n, periodic~)
  let spacing = fs / nfft.to_double()
  guard spacing >= 2.2250738585072014e-308 || spacing * nfft.to_double() == fs else {
    raise InvalidFrame(
      "sampling rate cannot represent distinct uniform Fourier bins",
    )
  }
  let sums = Array::make(hop, 0.0)
  let mut gain = 0.0
  let mut energy = 0.0
  for i in 0..<n {
    energy += w[i] * w[i]
    gain += w[i]
    sums[i % hop] += w[i] * w[i]
  }
  guard finite(energy) && energy > 0.0 && finite(gain) else {
    raise InvalidFrame("zero or nonfinite window energy")
  }
  let mut lo = sums[0]
  let mut hi = lo
  for v in sums {
    lo = lo.min(v)
    hi = hi.max(v)
  }
  let enbw_hz = if gain == 0.0 {
    None
  } else {
    let b = fs * (energy / gain) / gain
    if finite(b) {
      Some(b)
    } else {
      None
    }
  }
  let stats = {
    energy,
    coherent_gain: gain / n.to_double(),
    enbw_hz,
    overlap_energy_min: lo,
    overlap_energy_max: hi,
    invertible: lo > hi * 1.0e-14,
  }
  let transform = @tf.plan(nfft) catch {
    _ => raise InvalidFrame("unsupported transform length")
  }
  { w, hop, rate: fs, transform, stats, }
}

///|
pub fn Plan::window_stats(self : Plan) -> WindowStats {
  self.stats
}

///|
/// Negative starts denote centered, padded frames. Drop emits only frames
/// contained by the record. Centered variants place their first center at 0.
pub fn Plan::starts(
  self : Plan,
  len : Int32,
  padding : Padding,
) -> Array[Int32] raise FrameError {
  guard len > 0 && len <= 16777216 else {
    raise InvalidFrame("record must have 1..16777216 samples")
  }
  let n = self.w.length()
  match padding {
    Drop =>
      if len < n {
        []
      } else {
        Array::makei(1 + (len - n) / self.hop, i => i * self.hop)
      }
    _ => {
      let last = (len - 1 + self.hop - 1) / self.hop
      Array::makei(last + 1, i => i * self.hop - n / 2)
    }
  }
}

///|
fn reflected(i : Int32, n : Int32) -> Int32 {
  if n == 1 {
    return 0
  }
  let period = 2 * (n - 1)
  let a = (i % period + period) % period
  if a >= n {
    period - a
  } else {
    a
  }
}

///|
pub(all) struct Slice {
  start : Int32
  coeff : @tf.ComplexBins
}

///|
pub fn Plan::frame(
  self : Plan,
  x : Array[Double],
  start : Int32,
  padding : Padding,
) -> Slice raise FrameError {
  let n = self.w.length()
  guard x.length() > 0 &&
    x.length() <= 16777216 &&
    start >= -n &&
    start <= x.length() + n else {
    raise InvalidFrame("frame outside record")
  }
  if padding is Drop {
    guard start >= 0 && start + n <= x.length() else {
      raise InvalidFrame("incomplete frame with Drop padding")
    }
  }
  let v = Array::make(n, 0.0)
  for i in 0..<n {
    let p = i + start
    let a = if p >= 0 && p < x.length() {
      x[p]
    } else if padding is Reflect {
      x[reflected(p, x.length())]
    } else {
      0.0
    }
    guard finite(a) else { raise InvalidFrame("nonfinite input near frame") }
    v[i] = a * self.w[i]
  }
  let coeff = self.transform.real_forward(v) catch {
    _ => raise FrameNumerical("forward transform failed")
  }
  { start, coeff, }
}

///|
pub fn Plan::analyze(
  self : Plan,
  x : Array[Double],
  padding : Padding,
) -> Array[Slice] raise FrameError {
  let starts = self.starts(x.length(), padding)
  guard starts.length().to_int64() * (self.transform.size() / 2 + 1).to_int64() <=
    8388608L else {
    raise InvalidFrame(
      "too many stored coefficients; use frame for incremental access",
    )
  }
  let frames = []
  for s in starts {
    frames.push(self.frame(x, s, padding))
  }
  frames
}

///|
/// Synthesis is normalized by the actually overlapping squared windows,
/// including truncated endpoint frames. Gaps with a zero denominator are
/// reported rather than inventing samples.
pub fn Plan::synthesize(
  self : Plan,
  frames : Array[Slice],
  len : Int32,
) -> Array[Double] raise FrameError {
  guard len >= 1 && len <= 16777216 && !frames.is_empty() else {
    raise InvalidFrame("empty synthesis")
  }
  let x = Array::make(len, 0.0)
  let weight = Array::make(len, 0.0)
  let mut previous = -2147483647
  for f in frames {
    guard f.start > previous &&
      f.start >= -self.w.length() &&
      f.start <= len + self.w.length() else {
      raise InvalidFrame(
        "frame positions must be bounded and in increasing order",
      )
    }
    previous = f.start
    let v = self.transform.real_inverse(f.coeff) catch {
      _ => raise FrameNumerical("invalid half spectrum")
    }
    for i in 0..<self.w.length() {
      let j = f.start + i
      if j >= 0 && j < len {
        x[j] += v[i] * self.w[i]
        weight[j] += self.w[i] * self.w[i]
      }
    }
  }
  for i in 0..<len {
    guard weight[i] > self.stats.overlap_energy_max * 1.0e-14 else {
      raise InvalidFrame(
        "uncovered samples or noninvertible window at record edge",
      )
    }
    x[i] = x[i] / weight[i]
    guard finite(x[i]) else {
      raise FrameNumerical("inverse transform overflow")
    }
  }
  x
}

///|
pub fn Plan::frequencies(self : Plan) -> Array[Double] {
  let n = self.transform.size()
  Array::makei(n / 2 + 1, b => {
    // Form the integer product first on ordinary acquisition clocks.
    // (7/100)*100 rounds above 7 and can exclude an inclusive band edge.
    let product = self.rate * b.to_double()
    if 2 * b == n {
      self.rate * 0.5
    } else if product.is_inf() {
      self.rate * (b.to_double() / n.to_double())
    } else {
      product / n.to_double()
    }
  })
}

///|
pub fn Plan::density(self : Plan, f : Slice) -> Array[Double] raise FrameError {
  let n = self.transform.size()
  let m = n / 2 + 1
  guard f.coeff.real.length() == m && f.coeff.imag.length() == m else {
    raise InvalidFrame("wrong number of Fourier bins")
  }
  let out = Array::make(m, 0.0)
  for b in 0..<m {
    let r = f.coeff.real[b]
    let v = f.coeff.imag[b]
    let side = if b == 0 || (n % 2 == 0 && b == n / 2) { 1.0 } else { 2.0 }
    out[b] = (r * r + v * v) / self.stats.energy / self.rate * side
    guard finite(out[b]) else {
      raise FrameNumerical("power exceeds finite range")
    }
  }
  out
}

///|
pub fn Plan::apply_gains(
  self : Plan,
  f : Slice,
  g : Array[Double],
) -> Slice raise FrameError {
  let m = self.transform.size() / 2 + 1
  guard g.length() == m &&
    f.coeff.real.length() == m &&
    f.coeff.imag.length() == m else {
    raise InvalidFrame("spectral gain requires one factor per bin")
  }
  let r = Array::make(m, 0.0)
  let v = Array::make(m, 0.0)
  for i in 0..<m {
    guard finite(g[i]) else { raise InvalidFrame("nonfinite gain") }
    r[i] = g[i] * f.coeff.real[i]
    v[i] = g[i] * f.coeff.imag[i]
    guard finite(r[i]) && finite(v[i]) else {
      raise FrameNumerical("spectral gain overflow")
    }
  }
  { start: f.start, coeff: { real: r, imag: v, }, }
}

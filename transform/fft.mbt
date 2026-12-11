///|
pub(all) suberror TransformError {
  InvalidTransform(String)
  TransformOverflow(String)
}

///|
pub(all) struct ComplexBins {
  real : Array[Double]
  imag : Array[Double]
}

///|
fn finite(x : Double) -> Bool {
  !x.is_inf() && !x.is_nan()
}

///|
fn zeros(n : Int32) -> ComplexBins {
  { real: Array::make(n, 0.0), imag: Array::make(n, 0.0), }
}

///|
fn check_arrays(
  re : Array[Double],
  im : Array[Double],
  n : Int32,
) -> Unit raise TransformError {
  guard re.length() == n && im.length() == n else {
    raise InvalidTransform("transform buffers must match the plan")
  }
  for i in 0..<n {
    guard finite(re[i]) && finite(im[i]) else {
      raise InvalidTransform("nonfinite input coefficient")
    }
  }
}

///|
fn check_output(
  re : Array[Double],
  im : Array[Double],
) -> Unit raise TransformError {
  for i in 0..<re.length() {
    guard finite(re[i]) && finite(im[i]) else {
      raise TransformOverflow("result exceeds finite double range")
    }
  }
}

///|
fn next_power(n : Int32) -> Int32 {
  let mut m = 1
  while m < n {
    m *= 2
  }
  m
}

///|
/// In-place Cooley-Tukey butterfly. The low-level entry checks shape; caller
/// owns scale and finite-value policy. Inverse uses the 1/N convention.
pub fn radix2(
  re : Array[Double],
  im : Array[Double],
  inverse : Bool,
) -> Unit raise TransformError {
  let n = re.length()
  guard n > 0 && n == im.length() && n <= 524288 && (n & (n - 1)) == 0 else {
    raise InvalidTransform(
      "radix2 needs equal power-of-two buffers up to 524288",
    )
  }
  let mut j = 0
  for i in 1..<n {
    let mut bit = n / 2
    while j >= bit && bit > 0 {
      j -= bit
      bit /= 2
    }
    j += bit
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
    let ang = (if inverse { 2.0 } else { -2.0 }) * @math.PI / span.to_double()
    let wr = @math.cos(ang)
    let wi = @math.sin(ang)
    let mut base = 0
    while base < n {
      let mut tr = 1.0
      let mut ti = 0.0
      for k in 0..<half {
        let l = base + k
        let r = l + half
        let vr = tr * re[r] - ti * im[r]
        let vi = tr * im[r] + ti * re[r]
        let a = re[l]
        let b = im[l]
        re[l] = a + vr
        im[l] = b + vi
        re[r] = a - vr
        im[r] = b - vi
        let nr = tr * wr - ti * wi
        ti = tr * wi + ti * wr
        tr = nr
      }
      base += span
    }
    span *= 2
  }
  if inverse {
    let inv = 1.0 / n.to_double()
    for i in 0..<n {
      re[i] *= inv
      im[i] *= inv
    }
  }
}

///|
fn frac(x : Double) -> Double {
  x - @math.floor(x)
}

///|
/// Reduce k * turns modulo 1 before constructing a trigonometric argument.
/// This avoids the loss from first forming a phase of order N squared.
fn mod_times(turns : Double, k : Int32) -> Double {
  let mut x = frac(turns)
  let mut m = k
  let mut out = 0.0
  while m > 0 {
    if (m & 1) == 1 {
      out = frac(out + x)
    }
    x = frac(x + x)
    m = m >> 1
  }
  out
}

///|
fn cis(turns : Double) -> (Double, Double) {
  let a = 2.0 * @math.PI * turns
  (@math.cos(a), @math.sin(a))
}

///|
/// A prepared unit-circle chirp transform. Stores the FFT of the convolution
/// kernel. Executions use private scratch to allow sharing an immutable plan.
pub struct ZoomPlan {
  priv n : Int32
  priv bins : Int32
  priv size : Int32
  priv start_hz : Double
  priv step_hz : Double
  priv pre : ComplexBins
  priv post : ComplexBins
  priv kernel : ComplexBins
}

///|
fn chirp(index : Int32, step : Double) -> (Double, Double) {
  let u = mod_times(step * 0.5, index)
  cis(mod_times(u, index))
}

///|
pub fn zoom_plan(
  n : Int32,
  bins : Int32,
  fs : Double,
  start_hz : Double,
  stop_hz : Double,
  endpoint~ : Bool = false,
) -> ZoomPlan raise TransformError {
  guard n >= 1 && bins >= 1 && n <= 262144 && bins <= 262144 else {
    raise InvalidTransform("zoom input/output length outside [1,262144]")
  }
  guard finite(fs) &&
    fs > 0.0 &&
    finite(start_hz) &&
    finite(stop_hz) &&
    start_hz.abs() <= fs &&
    stop_hz.abs() <= fs else {
    raise InvalidTransform(
      "frequency edges must be finite and within one sample rate of zero",
    )
  }
  guard !endpoint || bins != 1 || start_hz == stop_hz else {
    raise InvalidTransform("one endpoint-inclusive bin has only one frequency")
  }
  let denominator = if endpoint && bins > 1 { bins - 1 } else { bins }
  let step = (stop_hz / fs - start_hz / fs) / denominator.to_double()
  let step_hz = step * fs
  guard finite(step_hz) else {
    raise InvalidTransform("frequency spacing overflows")
  }
  let start = start_hz / fs
  let size = next_power(n + bins - 1)
  let pre = zeros(n)
  let post = zeros(bins)
  let kernel = zeros(size)
  for i in 0..<n.max(bins) {
    let (c, s) = chirp(i, step)
    if i < bins {
      post.real[i] = c
      post.imag[i] = -s
      kernel.real[i] = c
      kernel.imag[i] = s
    }
    if i < n {
      if i > 0 {
        kernel.real[size - i] = c
        kernel.imag[size - i] = s
      }
      let (a, b) = cis(mod_times(start, i))
      pre.real[i] = a * c - b * s
      pre.imag[i] = -(a * s + b * c)
    }
  }
  radix2(kernel.real, kernel.imag, false)
  { n, bins, size, start_hz, step_hz, pre, post, kernel, }
}

///|
pub fn ZoomPlan::frequencies(self : ZoomPlan) -> Array[Double] {
  Array::makei(self.bins, fn(i) { self.start_hz + i.to_double() * self.step_hz })
}

///|
pub fn ZoomPlan::apply(
  self : ZoomPlan,
  re : Array[Double],
  im : Array[Double],
) -> ComplexBins raise TransformError {
  check_arrays(re, im, self.n)
  let work = zeros(self.size)
  for i in 0..<self.n {
    work.real[i] = re[i] * self.pre.real[i] - im[i] * self.pre.imag[i]
    work.imag[i] = re[i] * self.pre.imag[i] + im[i] * self.pre.real[i]
  }
  radix2(work.real, work.imag, false)
  for i in 0..<self.size {
    let r = work.real[i]
    let v = work.imag[i]
    work.real[i] = r * self.kernel.real[i] - v * self.kernel.imag[i]
    work.imag[i] = r * self.kernel.imag[i] + v * self.kernel.real[i]
  }
  radix2(work.real, work.imag, true)
  let out = zeros(self.bins)
  for i in 0..<self.bins {
    out.real[i] = work.real[i] * self.post.real[i] -
      work.imag[i] * self.post.imag[i]
    out.imag[i] = work.real[i] * self.post.imag[i] +
      work.imag[i] * self.post.real[i]
  }
  check_output(out.real, out.imag)
  out
}

///|
pub struct FourierPlan {
  priv n : Int32
  priv zoom : ZoomPlan?
}

///|
pub fn plan(n : Int32) -> FourierPlan raise TransformError {
  guard n >= 1 && n <= 262144 else {
    raise InvalidTransform("FFT length must be in [1,262144]")
  }
  let zoom = if (n & (n - 1)) == 0 {
    None
  } else {
    Some(zoom_plan(n, n, 1.0, 0.0, 1.0))
  }
  { n, zoom, }
}

///|
pub fn FourierPlan::size(self : FourierPlan) -> Int32 {
  self.n
}

///|
pub fn FourierPlan::execute(
  self : FourierPlan,
  re : Array[Double],
  im : Array[Double],
  inverse~ : Bool = false,
) -> Unit raise TransformError {
  check_arrays(re, im, self.n)
  match self.zoom {
    None => {
      radix2(re, im, inverse)
      check_output(re, im)
    }
    Some(z) => {
      let input_im = if inverse { im.map(x => -x) } else { im }
      let out = z.apply(re, input_im)
      let scale = if inverse { 1.0 / self.n.to_double() } else { 1.0 }
      for i in 0..<self.n {
        re[i] = out.real[i] * scale
        im[i] = if inverse { -out.imag[i] * scale } else { out.imag[i] }
      }
    }
  }
}

///|
pub fn fft(
  re : Array[Double],
  im : Array[Double],
  inverse~ : Bool = false,
) -> Unit raise TransformError {
  plan(re.length()).execute(re, im, inverse~)
}

///|
/// DFT of a real signal, zero padded to the prepared length. Endpoints of
/// the returned non-redundant spectrum are made exactly real where required.
pub fn FourierPlan::real_forward(
  self : FourierPlan,
  samples : Array[Double],
) -> ComplexBins raise TransformError {
  guard samples.length() <= self.n else {
    raise InvalidTransform("real input longer than transform")
  }
  let z = zeros(self.n)
  for i in 0..<samples.length() {
    z.real[i] = samples[i]
  }
  self.execute(z.real, z.imag)
  let m = self.n / 2 + 1
  let real = Array::makei(m, i => z.real[i])
  let imag = Array::makei(m, i => {
    if i == 0 || (self.n % 2 == 0 && i + 1 == m) {
      0.0
    } else {
      z.imag[i]
    }
  })
  { real, imag, }
}

///|
pub fn FourierPlan::real_inverse(
  self : FourierPlan,
  half : ComplexBins,
) -> Array[Double] raise TransformError {
  let m = self.n / 2 + 1
  check_arrays(half.real, half.imag, m)
  guard half.imag[0] == 0.0 && (self.n % 2 != 0 || half.imag[m - 1] == 0.0) else {
    raise InvalidTransform("DC and even-length Nyquist must be real")
  }
  let z = zeros(self.n)
  for i in 0..<m {
    z.real[i] = half.real[i]
    z.imag[i] = half.imag[i]
    if i > 0 && self.n - i != i {
      z.real[self.n - i] = half.real[i]
      z.imag[self.n - i] = -half.imag[i]
    }
  }
  self.execute(z.real, z.imag, inverse=true)
  z.real
}

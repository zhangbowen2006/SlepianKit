///|
/// One-sided spectral density matrices in packed upper triangle order.
pub struct SpectralMatrix {
  priv nchan : Int32
  priv bins : Int32
  priv nfft : Int32
  priv fs : Double
  priv re : Array[Array[Double]]
  priv im : Array[Array[Double]]
}

///|
pub fn SpectralMatrix::channel_count(self : SpectralMatrix) -> Int32 {
  self.nchan
}

///|
pub fn SpectralMatrix::bin_count(self : SpectralMatrix) -> Int32 {
  self.bins
}

///|
pub fn SpectralMatrix::sample_rate(self : SpectralMatrix) -> Double {
  self.fs
}

///|
pub fn SpectralMatrix::fft_length(self : SpectralMatrix) -> Int32 {
  self.nfft
}

///|
pub fn SpectralMatrix::frequency(
  self : SpectralMatrix,
  b : Int32,
) -> Double raise MatrixError {
  guard b >= 0 && b < self.bins else {
    raise Invalid("frequency bin outside spectrum")
  }
  // Keep exactly representable bin centers on their half-open band edges.
  // An early b/nfft division sends 29 Hz into [28,29) at Fs=NFFT=100.
  let product = self.fs * b.to_double()
  if 2 * b == self.nfft {
    self.fs * 0.5
  } else if product.is_inf() {
    self.fs * (b.to_double() / self.nfft.to_double())
  } else {
    product / self.nfft.to_double()
  }
}

///|
fn allocate(
  nchan : Int32,
  fs : Double,
  nfft : Int32,
) -> SpectralMatrix raise MatrixError {
  guard nchan >= 1 && nchan <= 32 else {
    raise Invalid("expected 1..32 channels")
  }
  guard nfft >= 2 && nfft <= 65536 && finite(fs) && fs > 0.0 else {
    raise Invalid(
      "FFT length must be 2..65536 and sample rate finite and positive",
    )
  }
  let grid = fs / nfft.to_double()
  // Subnormal frequency spacings are accepted only if exactly representable.
  guard grid >= 2.2250738585072014e-308 ||
    (grid > 0.0 && grid * nfft.to_double() == fs) else {
    raise Invalid("frequency spacing cannot be represented")
  }
  let bins = nfft / 2 + 1
  let pairs = nchan * (nchan + 1) / 2
  guard pairs * bins <= 2097152 else {
    raise Invalid("matrix exceeds 2,097,152 complex entries")
  }
  {
    nchan,
    bins,
    nfft,
    fs,
    re: Array::makei(pairs, _ => Array::make(bins, 0.0)),
    im: Array::makei(pairs, _ => Array::make(bins, 0.0)),
  }
}

///|
fn standardized_channels(
  channels : Array[Array[Double]],
  n : Int32,
  demean : Bool,
) -> (Array[Array[Double]], Array[Int32]) raise MatrixError {
  let data = []
  let exponents = []
  for row in channels {
    guard row.length() == n else {
      raise Invalid("channels need equal sample counts")
    }
    let mut top = 0.0
    for v in row {
      guard finite(v) else { raise Invalid("non-finite sensor sample") }
      top = top.max(v.abs())
    }
    let e = exponent(top)
    let r = row.map(x => @math.scalbn(x, -e))
    if demean {
      let pivot = r[0]
      let mut s = 0.0
      let mut correction = 0.0
      for j in 0..<n {
        r[j] -= pivot
        let v = r[j] - correction
        let next = s + v
        correction = next - s - v
        s = next
      }
      let mean = s / n.to_double()
      for j in 0..<n {
        r[j] -= mean
      }
    }
    data.push(r)
    exponents.push(e)
  }
  (data, exponents)
}

///|
/// Each taper is applied jointly to all channels before the outer product.
/// The diagonals represent power per unit of frequency. Date alignment,
/// units and acquisition-clock synchronization remain the caller's job.
pub fn estimate(
  channels : Array[Array[Double]],
  fs : Double,
  tapers : @mt.Tapers,
  nfft : Int32,
  demean~ : Bool = true,
) -> SpectralMatrix raise MatrixError {
  guard !channels.is_empty() else { raise Invalid("no channels") }
  let m = channels.length()
  let n = channels[0].length()
  guard n >= 2 && n <= nfft else {
    raise Invalid("frame size exceeds transform or below 2")
  }
  let s = allocate(m, fs, nfft)
  let k = tapers.ratios.length()
  guard k >= 1 && k <= 32 && tapers.vectors.length() == k else {
    raise Invalid("invalid taper bank shape")
  }
  let (data, ec) = standardized_channels(channels, n, demean)
  let plan = @tf.plan(nfft) catch { _ => raise Invalid("unsupported FFT plan") }
  let xr = Array::makei(m, _ => Array::make(nfft, 0.0))
  let xi = Array::makei(m, _ => Array::make(nfft, 0.0))
  let mut max_weight = 0.0
  for w in tapers.ratios {
    guard finite(w) && w >= 0.0 && w <= 1.0 else {
      raise Invalid("invalid taper concentration")
    }
    max_weight = max_weight.max(w)
  }
  guard max_weight > 0.0 else { raise Invalid("bank has no positive weight") }
  let mut total = 0.0
  for a in 0..<k {
    let h = tapers.vectors[a]
    guard h.length() == n else {
      raise Invalid("taper and frame lengths differ")
    }
    let mut norm = 0.0
    for v in h {
      norm += v * v
    }
    guard finite(norm) && (norm - 1.0).abs() <= 1.0e-7 else {
      raise Invalid("taper must have finite unit energy")
    }
    let w = tapers.ratios[a] / max_weight
    if w == 0.0 {
      continue
    }
    total += w
    for c in 0..<m {
      for i in 0..<nfft {
        xr[c][i] = if i < n { h[i] * data[c][i] } else { 0.0 }
        xi[c][i] = 0.0
      }
      plan.execute(xr[c], xi[c]) catch {
        _ => raise Numerical("FFT failed")
      }
    }
    for j in 0..<m {
      for i in 0..<=j {
        let p = index_upper(i, j)
        for b in 0..<s.bins {
          let a = xr[i][b]
          let d = xi[i][b]
          let c = xr[j][b]
          let e = xi[j][b]
          s.re[p][b] += w * (a * c + d * e)
          s.im[p][b] += w * (a * e - d * c)
        }
      }
    }
  }
  let ef = exponent(fs)
  let fac = 1.0 / (total * @math.scalbn(fs, -ef))
  for j in 0..<m {
    for i in 0..<=j {
      let p = index_upper(i, j)
      let e = ec[i] + ec[j] - ef
      for b in 0..<s.bins {
        let endpt = b == 0 || b * 2 == nfft
        let side = if endpt { fac } else { 2.0 * fac }
        let r = @math.scalbn(s.re[p][b] * side, e)
        let u = if endpt || i == j {
          0.0
        } else {
          @math.scalbn(s.im[p][b] * side, e)
        }
        guard finite(r) && finite(u) else {
          raise Numerical("spectral matrix entry overflows binary64")
        }
        s.re[p][b] = r
        s.im[p][b] = u
      }
    }
  }
  s
}

///|
pub fn SpectralMatrix::value(
  self : SpectralMatrix,
  b : Int32,
  i : Int32,
  j : Int32,
) -> Phasor raise MatrixError {
  guard b >= 0 && b < self.bins else { raise Invalid("bin outside matrix") }
  check_channel(i, self.nchan)
  check_channel(j, self.nchan)
  let p = index_upper(i.min(j), i.max(j))
  z(self.re[p][b], if i <= j { self.im[p][b] } else { -self.im[p][b] })
}

///|
/// Copies one frequency's Hermitian matrix, suitable for band and modal analyses.
pub fn SpectralMatrix::at(
  self : SpectralMatrix,
  b : Int32,
) -> Hermitian raise MatrixError {
  guard b >= 0 && b < self.bins else { raise Invalid("bin outside matrix") }
  let data = Array::makei(self.re.length(), p => z(self.re[p][b], self.im[p][b]))
  { size: self.nchan, data, }
}

///|
/// Integrate by spectral-bin centers. The upper edge is exclusive, except
/// that Fs/2 includes the Nyquist bin for even transform lengths.
pub fn SpectralMatrix::band(
  self : SpectralMatrix,
  lo : Double,
  hi : Double,
) -> Hermitian raise MatrixError {
  guard finite(lo) && finite(hi) && lo >= 0.0 && lo < hi && hi <= self.fs / 2.0 else {
    raise Invalid("frequency band outside one-sided domain")
  }
  let sums = Array::make(self.re.length(), zero())
  let compensation = Array::make(self.re.length(), zero())
  let df = self.fs / self.nfft.to_double()
  for b in 0..<self.bins {
    let f = self.frequency(b)
    if f < lo || (f >= hi && !(2 * b == self.nfft && f == hi)) {
      continue
    }
    for p in 0..<sums.length() {
      let term = minus(by(z(self.re[p][b], self.im[p][b]), df), compensation[p])
      let next = checked(plus(sums[p], term))
      compensation[p] = minus(minus(next, sums[p]), term)
      sums[p] = next
    }
  }
  { size: self.nchan, data: sums, }
}

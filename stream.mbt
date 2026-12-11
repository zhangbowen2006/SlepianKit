///|
/// A completed frame covers [start, start + N) in the original sample stream.
pub(all) struct Frame {
  start : Int64
  spectrum : Spectrum
}

///|
/// Retains one input ring and one taper bank. A caller controls retention of returned frames.
pub struct Monitor {
  priv bank : Tapers
  priv ring : Array[Double]
  priv fs : Double
  priv nfft : Int32
  priv hop : Int32
  priv weighting : Weighting
  priv demean : Bool
  priv mut cursor : Int32
  priv mut due : Int32
  priv mut received : Int64
}

///|
/// Construct a single-channel monitor for a uniform clock. A hop of N produces
/// disjoint frames. No incomplete frame is padded on reset or end-of-stream.
pub fn monitor(
  n : Int32,
  hop : Int32,
  fs : Double,
  nw : Double,
  k : Int32,
  nfft : Int32,
  weighting : Weighting,
  demean~ : Bool = true,
) -> Monitor raise MTError {
  guard hop >= 1 && hop <= n else { raise Invalid("hop must be in [1,n]") }
  validate_grid(n, nfft, fs)
  let bank = dpss(n, nw, k)
  {
    bank,
    ring: Array::make(n, 0.0),
    fs,
    nfft,
    hop,
    weighting,
    demean,
    cursor: 0,
    due: n,
    received: 0L,
  }
}

///|
/// Reject non-finite values without advancing the clock. Numerical failure on
/// a complete, finite frame consumes that frame's last sample and keeps the hop schedule.
pub fn Monitor::push(self : Monitor, value : Double) -> Frame? raise MTError {
  guard spec_finite(value) else {
    raise Invalid("non-finite sample; reset at a gap")
  }
  guard self.received < 9223372036854775807L else {
    raise Invalid("sample counter exhausted")
  }
  let n = self.ring.length()
  self.ring[self.cursor] = value
  self.cursor = (self.cursor + 1) % n
  self.received += 1L
  self.due -= 1
  if self.due != 0 {
    return None
  }
  self.due = self.hop
  let record = Array::makei(n, i => self.ring[(self.cursor + i) % n])
  let spectrum = estimate(
    record,
    self.fs,
    self.bank,
    self.nfft,
    self.weighting,
    demean=self.demean,
  )
  Some({ start: self.received - n.to_int64(), spectrum, })
}

///|
/// Begin a new contiguous acquisition using the existing DPSS. Partial data is discarded.
pub fn Monitor::reset(self : Monitor) -> Unit {
  self.cursor = 0
  self.due = self.ring.length()
  self.received = 0L
}

///|
pub fn Monitor::sample_count(self : Monitor) -> Int64 {
  self.received
}

///|
/// Discrete band integral (squared sample units). Include bins whose centers
/// lie in [lo,hi), and include Nyquist when hi is exactly the upper grid limit.
/// Consequently adjoining bands partition power, and the full band retains the
/// entire DC/Nyquist bins. A band containing no grid center has zero integral.
pub fn Spectrum::band_power(
  self : Spectrum,
  lo : Double,
  hi : Double,
) -> Double raise MTError {
  let f = self.frequencies
  let p = self.density
  guard f.length() >= 2 &&
    f.length() == p.length() &&
    f[0] == 0.0 &&
    spec_finite(f[1]) &&
    f[1] > 0.0 &&
    spec_finite(lo) &&
    spec_finite(hi) &&
    lo >= 0.0 &&
    lo < hi &&
    hi <= f[f.length() - 1] else {
    raise Invalid("invalid spectrum grid or band endpoints")
  }
  let df = f[1]
  let mut sum = 0.0
  let mut corr = 0.0
  for i in 0..<p.length() {
    guard spec_finite(f[i]) &&
      spec_finite(p[i]) &&
      p[i] >= 0.0 &&
      (i == 0 || f[i] > f[i - 1]) &&
      (f[i] - df * i.to_double()).abs() <= 1.0e-12 * f[i] else {
      raise Invalid("expected uniform grid and finite nonnegative density")
    }
    if f[i] >= lo && (f[i] < hi || (i == p.length() - 1 && f[i] == hi)) {
      let y = p[i] * df - corr
      let t = sum + y
      corr = t - sum - y
      sum = t
    }
  }
  guard spec_finite(sum) else {
    raise Numerical("band integral exceeds binary64")
  }
  sum
}

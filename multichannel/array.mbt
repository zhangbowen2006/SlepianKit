///|
pub(all) struct DelayEstimate {
  seconds : Double
  intercept_radians : Double
  rms_phase_residual : Double
  first_bin : Int32
  last_bin : Int32
  bins_used : Int32
}

///|
/// Fit unwrapped cross phase ~ intercept - 2*pi*f*delay on the longest
/// coherent contiguous interval. A gap starts a new unwrap so a phase winding
/// is never invented across rejected bins. The sign is positive for lagging y.
pub fn SpectralMatrix::delay(
  self : SpectralMatrix,
  x : Int32,
  y : Int32,
  lo : Double,
  hi : Double,
  min_coherence~ : Double = 0.7,
) -> DelayEstimate raise MatrixError {
  check_set([], self.nchan, [x, y])
  guard finite(lo) &&
    finite(hi) &&
    lo >= 0.0 &&
    lo < hi &&
    hi <= self.fs * 0.5 &&
    finite(min_coherence) &&
    min_coherence >= 0.0 &&
    min_coherence <= 1.0 else {
    raise Invalid("invalid delay band or coherence threshold")
  }
  let phases = Array::make(self.bins, 0.0)
  let weights = Array::make(self.bins, 0.0)
  let mut begin = 0
  let mut run = 0
  let mut best = 0
  let mut best_start = 0
  let mut previous = 0.0
  for b in 0..<self.bins {
    let f = self.frequency(b)
    if b == 0 || 2 * b == self.nfft || f < lo || f > hi {
      run = 0
      continue
    }
    let mat = self.at(b)
    guard correlation_entry(mat, x, y) is Some(c) else {
      run = 0
      continue
    }
    let coh = (c.real * c.real + c.imag * c.imag).min(1.0)
    guard coh > 0.0 && coh >= min_coherence && c.phase() is Some(raw) else {
      run = 0
      continue
    }
    if run == 0 {
      begin = b
      phases[b] = raw
    } else {
      let delta = raw - previous
      let unwrapped = if delta > @math.PI {
        delta - 2.0 * @math.PI
      } else if delta < -@math.PI {
        delta + 2.0 * @math.PI
      } else {
        delta
      }
      phases[b] = phases[b - 1] + unwrapped
    }
    previous = raw
    weights[b] = coh
    run += 1
    if run > best {
      best = run
      best_start = begin
    }
  }
  guard best >= 3 else {
    raise Singular("need at least three consecutive coherent interior bins")
  }
  let mut w = 0.0
  let mut xm = 0.0
  let mut ym = 0.0
  for b in best_start..<(best_start + best) {
    let weight = weights[b]
    w += weight
    xm += weight * b.to_double()
    ym += weight * phases[b]
  }
  xm /= w
  ym /= w
  let mut xx = 0.0
  let mut xy = 0.0
  for b in best_start..<(best_start + best) {
    let dx = b.to_double() - xm
    xx += weights[b] * dx * dx
    xy += weights[b] * dx * (phases[b] - ym)
  }
  let slope = xy / xx
  let intercept = ym - slope * xm
  let df = self.fs / self.nfft.to_double()
  let sec = -slope / (2.0 * @math.PI) / df
  guard finite(sec) else { raise Numerical("unrepresentable delay") }
  let mut rss = 0.0
  for b in best_start..<(best_start + best) {
    let r = phases[b] - ym - slope * (b.to_double() - xm)
    rss += weights[b] * r * r
  }
  {
    seconds: sec,
    intercept_radians: intercept,
    rms_phase_residual: (rss / w).sqrt(),
    first_bin: best_start,
    last_bin: best_start + best - 1,
    bins_used: best,
  }
}

///|
/// Steering vector for x_j(t)=x(t-delay_j). Its conjugate is the phase
/// compensation applied to the channel. Large phase arguments with fractional
/// cycles beyond binary64 resolution are rejected.
pub fn steering(
  frequency : Double,
  delays : Array[Double],
) -> Array[Phasor] raise MatrixError {
  guard finite(frequency) &&
    frequency >= 0.0 &&
    delays.length() >= 1 &&
    delays.length() <= 32 else {
    raise Invalid("invalid steering frequency or array size")
  }
  let v = []
  for delay in delays {
    let cycles = frequency * delay
    guard finite(cycles) && cycles.abs() < 4503599627370496.0 else {
      raise Invalid("unrepresentable steering phase")
    }
    let phase = -2.0 * @math.PI * (cycles - @math.round(cycles))
    v.push(z(@math.cos(phase), @math.sin(phase)))
  }
  v
}

///|
/// Return delay-and-sum power, averaged in amplitude over the selected sensors.
pub fn SpectralMatrix::beam_power(
  self : SpectralMatrix,
  b : Int32,
  delays : Array[Double],
) -> Double raise MatrixError {
  let d = steering(self.frequency(b), delays)
  guard d.length() == self.nchan else {
    raise Invalid("one delay per channel required")
  }
  let w = d.map(a => over(a.conjugate(), self.nchan.to_double()))
  self.at(b).weighted_power(w)
}

///|
pub(all) struct Beam {
  weights : Array[Phasor]
  modeled_power : Double
  measured_power : Double
  pivot_ratio : Double
}

///|
/// Minimum variance distortionless beam. steering_values are the physical
/// channel responses to a unit source, weights multiply channel Fourier
/// coefficients without conjugation. Loading in correlation units adds a
/// fraction of each channel's own auto-power to its covariance diagonal.
pub fn Hermitian::minimum_variance(
  self : Hermitian,
  steering_values : Array[Phasor],
  ridge~ : Double = 0.01,
  pivot_tol~ : Double = 1.0e-12,
) -> Beam raise MatrixError {
  guard steering_values.length() == self.size else {
    raise Invalid("steering dimension mismatch")
  }
  let ids = Array::makei(self.size, i => i)
  let f = factor_controls(self, ids, ridge, pivot_tol)
  let rhs = []
  let mut largest = 0.0
  for i in 0..<self.size {
    let w = steering_values[i]
    guard finite(w.real) && finite(w.imag) else {
      raise Invalid("non-finite steering vector")
    }
    let r = checked(over(w.conjugate(), f.scales[i]))
    largest = largest.max(r.real.abs().max(r.imag.abs()))
    rhs.push(r)
  }
  guard largest > 0.0 else { raise Invalid("zero steering vector") }
  let e = exponent(largest)
  for i in 0..<self.size {
    rhs[i] = z(@math.scalbn(rhs[i].real, -e), @math.scalbn(rhs[i].imag, -e))
  }
  let y = forward(f, rhs)
  let coeff = backward(f, y)
  let den = inner(y, y).real
  guard finite(den) && den > 0.0 else {
    raise Numerical("degenerate beam normalization")
  }
  let weights = []
  for i in 0..<self.size {
    let exp_scale = exponent(f.scales[i])
    let m = @math.scalbn(f.scales[i], -exp_scale)
    let w = over(over(coeff[i], den), m)
    weights.push(
      checked(
        z(
          @math.scalbn(w.real, -e - exp_scale),
          @math.scalbn(w.imag, -e - exp_scale),
        ),
      ),
    )
  }
  let modeled = @math.scalbn(1.0 / den, -2 * e)
  guard finite(modeled) else { raise Numerical("beam power outside binary64") }
  {
    weights,
    modeled_power: modeled,
    measured_power: self.weighted_power(weights),
    pivot_ratio: pivot_ratio(f),
  }
}

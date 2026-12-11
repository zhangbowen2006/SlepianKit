///|
pub(all) enum Correction {
  Unadjusted
  Bonferroni
  Holm
  BenjaminiHochberg
  BenjaminiYekutieli
}

///|
/// Adjust all submitted finite p-values in their original order. Tied ranks
/// have identical adjusted p after applying cumulative monotonicity.
pub fn adjust_pvalues(
  values : Array[Double],
  rule : Correction,
) -> Array[Double] raise @mt.MTError {
  let n = values.length()
  for p in values {
    checked_probability(p, false)
  }
  let out = Array::make(n, 0.0)
  if rule is Unadjusted {
    return Array::makei(n, i => values[i])
  }
  if rule is Bonferroni {
    return values.map(p => (p * n.to_double()).min(1.0))
  }
  let order = Array::makei(n, i => i)
  order.sort_by((a, b) => {
    if values[a] < values[b] {
      -1
    } else if values[a] > values[b] {
      1
    } else {
      a.compare(b)
    }
  })
  if rule is Holm {
    let mut current = 0.0
    for rank in 0..<n {
      let j = order[rank]
      current = current.max(((n - rank).to_double() * values[j]).min(1.0))
      out[j] = current
    }
  } else {
    let mut scale = n.to_double()
    if rule is BenjaminiYekutieli {
      let mut harmonic = 0.0
      for i in 0..<n {
        harmonic += 1.0 / (i + 1).to_double()
      }
      scale *= harmonic
    }
    let mut current = 1.0
    for offset in 0..<n {
      let rank = n - offset
      let j = order[rank - 1]
      current = current.min(values[j] * scale / rank.to_double())
      out[j] = current
    }
  }
  out
}

///|
pub(all) struct LineBin {
  bin : Int32
  frequency : Double
  coefficient_real : Double
  coefficient_imag : Double
  peak_amplitude : Double
  phase : Double
  statistic : Double
  p_value : Double
  numerator_df : Int32
  denominator_df : Int32
}

///|
pub struct LineGrid {
  priv bins : Array[LineBin?]
  nfft : Int32
  fs : Double
}

///|
pub fn LineGrid::at(self : LineGrid, bin : Int32) -> LineBin? raise @mt.MTError {
  guard bin >= 0 && bin < self.bins.length() else {
    raise @mt.Invalid("line-test bin outside grid")
  }
  self.bins[bin]
}

///|
/// Thomson line-component regression on each taper's DC gain. No regression
/// intercept is fitted. Perfect fits return infinite F and zero tail probability;
/// a frequency with no observed energy has no statistic. DC and Nyquist use
/// one real regressor. Near the endpoints the circular-complex model is only
/// approximate; using a physically selected band avoids those regions.
pub fn line_test(state : @mt.EigenCoefficients) -> LineGrid raise @mt.MTError {
  let plan = state.plan
  let k = plan.count
  guard k >= 2 else {
    raise @mt.Invalid("line test requires at least two tapers")
  }
  let gains = plan.gains()
  let mut leverage = 0.0
  for g in gains {
    leverage += g * g
  }
  guard leverage > 1.0e-14 * plan.n.to_double() else {
    raise @mt.Invalid("taper gains do not identify a line amplitude")
  }
  let bins = []
  for b in 0..<=(plan.nfft / 2) {
    let (r, i) = state.bin(b)
    let peak = normalize_bin(r, i)
    let mut mr = 0.0
    let mut mi = 0.0
    for j in 0..<k {
      mr += r[j] * gains[j]
      mi += i[j] * gains[j]
    }
    if peak == 0.0 {
      bins.push(None)
      continue
    }
    mr /= leverage
    mi /= leverage
    let mut sse = 0.0
    for j in 0..<k {
      let dr = r[j] - mr * gains[j]
      let di = i[j] - mi * gains[j]
      sse += dr * dr + di * di
    }
    let line_power = leverage * (mr * mr + mi * mi)
    let df = k - 1
    let f = if sse == 0.0 {
      1.0 / 0.0
    } else {
      df.to_double() * line_power / sse
    }
    let endpoint = b == 0 || b == plan.nfft / 2
    let p_value = if endpoint {
      student_two_sided_p(f.sqrt(), df.to_double())
    } else {
      @math.exp(-df.to_double() * @math.ln_1p(f / df.to_double()))
    }
    let ar = @math.scalbn(mr * peak, state.scale_exponent)
    let ai = @math.scalbn(mi * peak, state.scale_exponent)
    let amp = @math.hypot(ar, ai) * (if endpoint { 1.0 } else { 2.0 })
    guard finite(amp) else {
      raise @mt.Numerical("line amplitude exceeds binary64")
    }
    let factor = if endpoint { 1 } else { 2 }
    bins.push(
      Some({
        bin: b,
        frequency: b.to_double() / plan.nfft.to_double() * plan.fs,
        coefficient_real: ar,
        coefficient_imag: ai,
        peak_amplitude: amp,
        phase: @math.atan2(mi, mr),
        statistic: f,
        p_value,
        numerator_df: factor,
        denominator_df: factor * df,
      }),
    )
  }
  { bins, nfft: plan.nfft, fs: plan.fs, }
}

///|
pub(all) struct SelectedLine {
  peak : LineBin
  adjusted_p : Double
  first_bin : Int32
  last_bin : Int32
}

///|
/// Apply the chosen correction to all grid bins in the requested interval,
/// including invalid bins as p=1. Merge consecutive significant bins after
/// multiplicity correction. The most significant bin represents each run,
/// with the lowest frequency breaking an exact tie.
pub fn LineGrid::select_lines(
  self : LineGrid,
  low : Double,
  high : Double,
  alpha~ : Double = 0.05,
  correction~ : Correction = Holm,
) -> Array[SelectedLine] raise @mt.MTError {
  checked_probability(alpha, true)
  guard finite(low) &&
    finite(high) &&
    low >= 0.0 &&
    high <= self.fs / 2.0 &&
    low <= high else {
    raise @mt.Invalid("invalid test frequency interval")
  }
  let indices = []
  let p = []
  for j in 0..<self.bins.length() {
    let f = j.to_double() / self.nfft.to_double() * self.fs
    if f >= low && f <= high {
      indices.push(j)
      p.push(
        match self.bins[j] {
          Some(x) => x.p_value
          None => 1.0
        },
      )
    }
  }
  let q = adjust_pvalues(p, correction)
  let out = []
  let mut a = 0
  while a < q.length() {
    if q[a] > alpha {
      a += 1
      continue
    }
    let mut end = a
    let mut best = a
    while end + 1 < q.length() && q[end + 1] <= alpha {
      end += 1
      if p[end] < p[best] {
        best = end
      }
    }
    if self.bins[indices[best]] is Some(peak) {
      out.push({
        peak,
        adjusted_p: q[best],
        first_bin: indices[a],
        last_bin: indices[end],
      })
    }
    a = end + 1
  }
  out
}

///|
/// Evaluate fitted bin-centred harmonic components at sample indices with the
/// same origin as the FFT record. Nyquist and DC amplitudes are not doubled.
/// Synthesising between bins or fitting multiple off-grid sinusoids requires
/// a separate nonlinear model. Inputs are validated even if a caller built
/// a SelectedLine manually.
pub fn synthesize_lines(
  lines : Array[SelectedLine],
  fs : Double,
  start : Int32,
  count : Int32,
) -> Array[Double] raise @mt.MTError {
  guard finite(fs) &&
    fs > 0.0 &&
    start >= 0 &&
    count >= 0 &&
    count <= 1048576 &&
    lines.length() <= 1024 &&
    count.to_int64() * lines.length().to_int64() <= 32000000L else {
    raise @mt.Invalid("invalid synthesis clock or capacity")
  }
  let out = Array::make(count, 0.0)
  for l in lines {
    let p = l.peak
    guard finite(p.frequency) &&
      p.frequency >= 0.0 &&
      p.frequency <= fs * 0.5 &&
      finite(p.coefficient_real) &&
      finite(p.coefficient_imag) else {
      raise @mt.Invalid("invalid spectral line")
    }
    let endpoint = p.frequency == 0.0 || p.frequency == fs * 0.5
    let factor = if endpoint { 1.0 } else { 2.0 }
    let cycles = p.frequency / fs
    for i in 0..<count {
      let sample = start.to_double() + i.to_double()
      let t = sample * cycles
      let phase = 2.0 * @math.PI * (t - @math.floor(t))
      let v = factor *
        (
          p.coefficient_real * @math.cos(phase) -
          p.coefficient_imag * @math.sin(phase)
        )
      let val_ = out[i] + v
      guard finite(val_) else {
        raise @mt.Numerical("synthesised line overflow")
      }
      out[i] = val_
    }
  }
  out
}

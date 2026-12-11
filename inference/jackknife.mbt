///|
pub(all) struct PowerJackknife {
  density : Double
  std_error_log : Double
  log_bias : Double
  interval : Limits
}

///|
/// Equal taper weights give exchangeable leave-one-taper replicates under the
/// usual locally smooth spectrum approximation. No adaptive weights are fitted.
pub(all) struct PowerUncertainty {
  frequencies : Array[Double]
  values : Array[PowerJackknife?]
  confidence : Double
  taper_count : Int32
}

///|
fn jack_moments(replicates : Array[Double], full : Double) -> (Double, Double) {
  let mut mean = 0.0
  let mut m2 = 0.0
  for j in 0..<replicates.length() {
    let delta = replicates[j] - mean
    mean += delta / (j + 1).to_double()
    m2 += delta * (replicates[j] - mean)
  }
  let k = replicates.length().to_double()
  ((m2.max(0.0) * (k - 1.0) / k).sqrt(), (k - 1.0) * (mean - full))
}

///|
/// Prefix and suffix addition allows a dominant taper to be omitted without
/// subtracting nearly equal quantities. Returns sums, not averages.
fn omit_sums(v : Array[Double]) -> (Double, Array[Double]) {
  let leave = Array::make(v.length(), 0.0)
  let mut sum = 0.0
  for j in 0..<v.length() {
    leave[j] = sum
    sum += v[j]
  }
  let mut right = 0.0
  for h in 0..<v.length() {
    let j = v.length() - h - 1
    leave[j] += right
    right += v[j]
  }
  (sum, leave)
}

///|
fn normalize_bin(r : Array[Double], i : Array[Double]) -> Double {
  let mut peak = 0.0
  for j in 0..<r.length() {
    peak = peak.max(r[j].abs()).max(i[j].abs())
  }
  if peak > 0.0 {
    for j in 0..<r.length() {
      r[j] /= peak
      i[j] /= peak
    }
  }
  peak
}

///|
pub fn jackknife_psd(
  state : @mt.EigenCoefficients,
  confidence~ : Double = 0.95,
) -> PowerUncertainty raise @mt.MTError {
  let k = state.plan.count
  guard k >= 3 else {
    raise @mt.Invalid("delete-one inference requires at least three tapers")
  }
  let crit = student_critical(confidence, (k - 1).to_double())
  let bins = state.plan.nfft / 2 + 1
  let frequencies = Array::makei(bins, b => {
    b.to_double() / state.plan.nfft.to_double() * state.plan.fs
  })
  let values = []
  let log_scale = 2.0 * state.scale_exponent.to_double() * @math.ln(2.0) -
    @math.ln(state.plan.fs)
  for b in 0..<bins {
    let (r, i) = state.bin(b)
    let peak = normalize_bin(r, i)
    if peak == 0.0 {
      values.push(None)
      continue
    }
    let p = Array::makei(k, j => r[j] * r[j] + i[j] * i[j])
    let (sum, partial) = omit_sums(p)
    let mut valid = true
    for j in 0..<k {
      if partial[j] <= 0.0 {
        valid = false
        break
      }
      partial[j] = @math.ln(partial[j] / (k - 1).to_double())
    }
    if !valid {
      values.push(None)
      continue
    }
    let full = @math.ln(sum / k.to_double())
    let (se, bias) = jack_moments(partial, full)
    let side = if b == 0 || b == bins - 1 { 0.0 } else { @math.ln(2.0) }
    let ln_density = full + 2.0 * @math.ln(peak) + log_scale + side
    let density = @math.exp(ln_density)
    let lower = @math.exp(ln_density - crit * se)
    let upper = @math.exp(ln_density + crit * se)
    guard finite(upper) else {
      raise @mt.Numerical("log-jackknife upper limit exceeds binary64")
    }
    values.push(
      Some({
        density,
        std_error_log: se,
        log_bias: bias,
        interval: { lower, upper, },
      }),
    )
  }
  { frequencies, values, confidence, taper_count: k, }
}

///|
/// Angular interval is a center and half-width in radians. A half-width of pi
/// denotes the entire circle, not a wrapped pair of apparently tight limits.
pub(all) struct PhaseLimits {
  center : Double
  half_width : Double
  std_error : Double
}

///|
pub(all) struct PairUncertainty {
  coherence : Double?
  null_p : Double?
  coherence_interval : Limits?
  phase_interval : PhaseLimits?
}

///|
pub(all) struct CrossJackknife {
  frequencies : Array[Double]
  values : Array[PairUncertainty]
  confidence : Double
  taper_count : Int32
}

///|
/// Null survival for equal-weight magnitude-squared coherence with K
/// independent complex Gaussian replicates (or real replicates at endpoints).
pub fn coherence_null_p(
  msc : Double,
  k : Int32,
  real_bin~ : Bool = false,
) -> Double raise @mt.MTError {
  checked_probability(msc, false)
  guard k >= 2 && k <= 8192 else {
    raise @mt.Invalid("invalid replicate count")
  }
  if real_bin {
    if msc < 0.5 {
      1.0 - beta_p(0.5, 0.5 * (k - 1).to_double(), msc)
    } else {
      beta_p(0.5 * (k - 1).to_double(), 0.5, 1.0 - msc)
    }
  } else if msc == 1.0 {
    0.0
  } else {
    @math.exp((k - 1).to_double() * @math.ln_1p(-msc))
  }
}

///|
fn clean_msc(x : Double, y : Double, r : Double, i : Double) -> Double? {
  if x <= 0.0 || y <= 0.0 {
    return None
  }
  let v = (r * r + i * i) / x / y
  if !finite(v) {
    None
  } else {
    Some(v.max(0.0).min(1.0))
  }
}

///|
fn angle_diff(to : Double, from_ : Double) -> Double {
  let d = to - from_
  @math.atan2(@math.sin(d), @math.cos(d))
}

///|
/// Two co-timed records must use exactly the same ordered taper bank, grid
/// and centering policy. Variance is estimated across tapers, not across
/// adjacent bins. Endpoint coefficients are real; no phase CI is reported
/// there. Identical channels have unity coherence but no finite Fisher
/// transform, so retain the point value and omit its interval.
pub fn jackknife_cross(
  x : @mt.EigenCoefficients,
  y : @mt.EigenCoefficients,
  confidence~ : Double = 0.95,
) -> CrossJackknife raise @mt.MTError {
  let k = x.plan.count
  guard k >= 3 && x.demeaned == y.demeaned && x.plan.same_basis(y.plan) else {
    raise @mt.Invalid(
      "paired inference needs matching tapers, centering and grid, with at least three tapers",
    )
  }
  let crit = student_critical(confidence, (k - 1).to_double())
  let bins = x.plan.nfft / 2 + 1
  let frequencies = Array::makei(bins, b => {
    b.to_double() / x.plan.nfft.to_double() * x.plan.fs
  })
  let values = []
  for b in 0..<bins {
    let endpoint = b == 0 || b == bins - 1
    let (xr, xi) = x.bin(b)
    let (yr, yi) = y.bin(b)
    let sx = normalize_bin(xr, xi)
    let sy = normalize_bin(yr, yi)
    let missing : PairUncertainty = {
      coherence: None,
      null_p: None,
      coherence_interval: None,
      phase_interval: None,
    }
    if sx == 0.0 || sy == 0.0 {
      values.push(missing)
      continue
    }
    let (xx, ox) = omit_sums(
      Array::makei(k, j => xr[j] * xr[j] + xi[j] * xi[j]),
    )
    let (yy, oy) = omit_sums(
      Array::makei(k, j => yr[j] * yr[j] + yi[j] * yi[j]),
    )
    let (re, rr) = omit_sums(
      Array::makei(k, j => xr[j] * yr[j] + xi[j] * yi[j]),
    )
    let (im, ii) = omit_sums(
      Array::makei(k, j => xr[j] * yi[j] - xi[j] * yr[j]),
    )
    guard clean_msc(xx, yy, re, im) is Some(g) else {
      values.push(missing)
      continue
    }
    let phase = @math.atan2(im, re)
    let mut phase_ok = !endpoint && (im != 0.0 || re != 0.0)
    let mut fisher_ok = g < 1.0 - 1.0e-14
    let zrep = Array::make(k, 0.0)
    let prep = Array::make(k, 0.0)
    for j in 0..<k {
      match clean_msc(ox[j], oy[j], rr[j], ii[j]) {
        None => {
          fisher_ok = false
          phase_ok = false
        }
        Some(t) => {
          if t >= 1.0 - 1.0e-14 {
            fisher_ok = false
          } else {
            zrep[j] = @math.atanh(t.sqrt())
          }
          if ii[j] == 0.0 && rr[j] == 0.0 {
            phase_ok = false
          }
          prep[j] = angle_diff(@math.atan2(ii[j], rr[j]), phase)
        }
      }
    }
    let coherence_interval = if fisher_ok {
      let z = @math.atanh(g.sqrt())
      let (se, _) = jack_moments(zrep, z)
      let l = @math.tanh((z - crit * se).max(0.0))
      let h = @math.tanh(z + crit * se)
      Some({ lower: l * l, upper: h * h, })
    } else {
      None
    }
    let phase_interval = if phase_ok {
      let (se, _) = jack_moments(prep, 0.0)
      Some({
        center: phase,
        half_width: (crit * se).min(@math.PI),
        std_error: se,
      })
    } else {
      None
    }
    values.push({
      coherence: Some(g),
      null_p: Some(coherence_null_p(g, k, real_bin=endpoint)),
      coherence_interval,
      phase_interval,
    })
  }
  { frequencies, values, confidence, taper_count: k, }
}

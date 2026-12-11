///|
fn finite(x : Double) -> Bool {
  !x.is_inf() && !x.is_nan()
}

///|
fn checked_probability(p : Double, open_ : Bool) -> Unit raise @mt.MTError {
  guard finite(p) &&
    (if open_ { p > 0.0 && p < 1.0 } else { p >= 0.0 && p <= 1.0 }) else {
    raise @mt.Invalid("invalid probability")
  }
}

///|
fn check_df(df : Double) -> Unit raise @mt.MTError {
  guard finite(df) && df >= 1.0 && df <= 8192.0 else {
    raise @mt.Invalid("distribution degrees of freedom must be in [1,8192]")
  }
}

///|
/// Shift the positive argument by recurrence into Stirling's expansion.
/// Coefficients are Bernoulli numbers divided by 2n(2n-1).
fn log_gamma(x : Double) -> Double {
  let mut y = x
  let mut correction = 0.0
  while y < 12.0 {
    correction += @math.ln(y)
    y += 1.0
  }
  let inv = 1.0 / y
  let z = inv * inv
  let tail = 1.0 / 12.0 +
    z *
    (
      -1.0 / 360.0 +
      z *
      (
        1.0 / 1260.0 +
        z *
        (
          -1.0 / 1680.0 +
          z * (1.0 / 1188.0 + z * (-691.0 / 360360.0 + z / 156.0))
        )
      )
    )
  (y - 0.5) * @math.ln(y) - y + 0.91893853320467274178 + inv * tail - correction
}

///|
fn floor_den(x : Double) -> Double {
  if x.abs() >= 1.0e-280 {
    x
  } else if x < 0.0 {
    -1.0e-280
  } else {
    1.0e-280
  }
}

///|
/// Regularized lower/upper gamma. Use a small-x series for P or a continued
/// fraction for Q; each tiny tail is computed without subtracting from one.
fn gamma_pair(a : Double, x : Double) -> (Double, Double) raise @mt.MTError {
  if x == 0.0 {
    return (0.0, 1.0)
  }
  if x.is_inf() {
    return (1.0, 0.0)
  }
  let log_pref = a * @math.ln(x) - x - log_gamma(a)
  if x < a + 1.0 {
    let mut term = 1.0 / a
    let mut sum = term
    for i in 1..<=8192 {
      term *= x / (a + i.to_double())
      sum += term
      if term <= 2.0e-16 * sum {
        let logp = (log_pref + @math.ln(sum)).min(0.0)
        return (@math.exp(logp), -@math.expm1(logp))
      }
    }
  } else {
    let mut den = x - a + 1.0
    let mut d = 1.0 / floor_den(den)
    let mut c = 1.0e280
    let mut h = d
    for i in 1..<=8192 {
      let k = i.to_double()
      let an = k * (a - k)
      den += 2.0
      d = 1.0 / floor_den(den + an * d)
      c = floor_den(den + an / c)
      let step = c * d
      h *= step
      if (step - 1.0).abs() <= 2.0e-15 {
        let logq = (log_pref + @math.ln(h)).min(0.0)
        return (-@math.expm1(logq), @math.exp(logq))
      }
    }
  }
  raise @mt.Numerical("incomplete gamma iteration failed")
}

///|
/// Continued fraction for the regularized incomplete beta; swap parameters
/// near the right boundary to obtain a rapidly converging fraction.
fn b_fraction(a : Double, b : Double, x : Double) -> Double raise @mt.MTError {
  let mut c = 1.0
  let mut d = 1.0 / floor_den(1.0 - (a + b) * x / (a + 1.0))
  let mut value = d
  for m in 1..<=8192 {
    let md = m.to_double()
    let twice = 2.0 * md
    let even = md * (b - md) * x / ((a + twice - 1.0) * (a + twice))
    d = 1.0 / floor_den(1.0 + even * d)
    c = floor_den(1.0 + even / c)
    value *= d * c
    let odd = -(a + md) * (a + b + md) * x / ((a + twice) * (a + twice + 1.0))
    d = 1.0 / floor_den(1.0 + odd * d)
    c = floor_den(1.0 + odd / c)
    let step = c * d
    value *= step
    if (step - 1.0).abs() <= 2.0e-15 {
      return value
    }
  }
  raise @mt.Numerical("incomplete beta iteration failed")
}

///|
fn beta_p(a : Double, b : Double, x : Double) -> Double raise @mt.MTError {
  if x <= 0.0 {
    return 0.0
  }
  if x >= 1.0 {
    return 1.0
  }
  let front = log_gamma(a + b) -
    log_gamma(a) -
    log_gamma(b) +
    a * @math.ln(x) +
    b * @math.ln_1p(-x)
  if x < (a + 1.0) / (a + b + 2.0) {
    @math.exp((front + @math.ln(b_fraction(a, b, x) / a)).min(0.0))
  } else {
    -@math.expm1((front + @math.ln(b_fraction(b, a, 1.0 - x) / b)).min(0.0))
  }
}

///|
/// Upper tail of chi square. Restricted degrees match practical spectral
/// effective sample sizes and bound numerical work. Infinity denotes p=0.
pub fn chi_square_sf(value : Double, df : Double) -> Double raise @mt.MTError {
  check_df(df)
  guard value >= 0.0 else { raise @mt.Invalid("negative chi-square statistic") }
  let (_, q) = gamma_pair(0.5 * df, 0.5 * value)
  q
}

///|
/// Invert either tail without forming 1-p for very small p. Log-x
/// bracketing resolves the small quantiles possible at one degree of freedom.
fn chi_quantile(
  prob : Double,
  df : Double,
  lower_tail : Bool,
) -> Double raise @mt.MTError {
  checked_probability(prob, true)
  check_df(df)
  let target = if prob <= 0.5 { prob } else { 1.0 - prob }
  let is_lower = if prob <= 0.5 { lower_tail } else { !lower_tail }
  let mut upper = df.max(1.0)
  while true {
    let (p, q) = gamma_pair(0.5 * df, 0.5 * upper)
    if (if is_lower { p >= target } else { q <= target }) {
      break
    }
    upper *= 2.0
  }
  let mut lower_log = -745.0
  let mut upper_log = @math.ln(upper)
  for _ in 0..<80 {
    let mid = 0.5 * (lower_log + upper_log)
    let (p, q) = gamma_pair(0.5 * df, 0.5 * @math.exp(mid))
    let below = if is_lower { p < target } else { q > target }
    if below {
      lower_log = mid
    } else {
      upper_log = mid
    }
  }
  let result = @math.exp(0.5 * (lower_log + upper_log))
  if result <= 5.0e-324 {
    raise @mt.Numerical("quantile below representable range")
  } else {
    result
  }
}

///|
pub fn chi_square_isf(q : Double, df : Double) -> Double raise @mt.MTError {
  chi_quantile(q, df, false)
}

///|
pub fn chi_square_ppf(p : Double, df : Double) -> Double raise @mt.MTError {
  chi_quantile(p, df, true)
}

///|
/// Two-sided Student tail for |t|. Switching the beta representation
/// avoids loss of precision for small t where df/(df+t²) rounds to one.
pub fn student_two_sided_p(t : Double, df : Double) -> Double raise @mt.MTError {
  check_df(df)
  guard !t.is_nan() else { raise @mt.Invalid("invalid Student statistic") }
  let z = t.abs() / df.sqrt()
  if z.is_inf() {
    return 0.0
  }
  if z < 1.0 {
    let zz = z * z
    1.0 - beta_p(0.5, 0.5 * df, zz / (1.0 + zz))
  } else {
    let inv = 1.0 / z
    let zz = inv * inv
    beta_p(0.5 * df, 0.5, zz / (1.0 + zz))
  }
}

///|
pub fn student_critical(
  confidence : Double,
  df : Double,
) -> Double raise @mt.MTError {
  checked_probability(confidence, true)
  check_df(df)
  guard confidence >= 1.0e-12 else {
    raise @mt.Invalid("confidence below resolvable range")
  }
  let alpha = 1.0 - confidence
  let mut lo = 0.0
  let mut hi = 1.0
  while student_two_sided_p(hi, df) > alpha {
    hi *= 2.0
  }
  for _ in 0..<85 {
    let x = 0.5 * (lo + hi)
    let too_low = if confidence < 0.5 {
      beta_p(0.5, 0.5 * df, x * x / (df + x * x)) < confidence
    } else {
      student_two_sided_p(x, df) > alpha
    }
    if too_low {
      lo = x
    } else {
      hi = x
    }
  }
  0.5 * (lo + hi)
}

///|
pub(all) struct Limits {
  lower : Double
  upper : Double
}

///|
/// Pointwise chi-square interval for a spectral density and its effective
/// degrees of freedom. Caller supplies the probabilistic model.
pub fn chi_square_interval(
  density : Double,
  df : Double,
  confidence~ : Double = 0.95,
) -> Limits raise @mt.MTError {
  checked_probability(confidence, true)
  check_df(df)
  guard finite(density) && density >= 0.0 else {
    raise @mt.Invalid("invalid density")
  }
  let q = (1.0 - confidence) * 0.5
  let lo_mul = df / chi_square_isf(q, df)
  let hi_mul = df / chi_square_ppf(q, df)
  let upper = density * hi_mul
  guard finite(upper) else { raise @mt.Numerical("density interval overflow") }
  { lower: density * lo_mul, upper, }
}

///|
/// Compute local intervals for all frequencies. Equal-weight or eigenweight
/// interiors typically share exactly the same DOF, so reuse the quantiles.
pub fn density_intervals(
  spectrum : @mt.Spectrum,
  confidence~ : Double = 0.95,
) -> Array[Limits] raise @mt.MTError {
  checked_probability(confidence, true)
  guard spectrum.density.length() == spectrum.dof.length() &&
    spectrum.density.length() == spectrum.frequencies.length() else {
    raise @mt.Invalid("inconsistent density and DOF arrays")
  }
  let out = []
  let mut last = -1.0
  let mut factors = { lower: 0.0, upper: 0.0, }
  for i in 0..<spectrum.density.length() {
    let d = spectrum.density[i]
    guard finite(d) && d >= 0.0 else {
      raise @mt.Invalid("density must be finite and nonnegative")
    }
    let nu = spectrum.dof[i]
    if i == 0 || nu != last {
      factors = chi_square_interval(1.0, nu, confidence~)
      last = nu
    }
    let upper = d * factors.upper
    guard finite(upper) else { raise @mt.Numerical("interval overflow") }
    out.push({ lower: d * factors.lower, upper, })
  }
  out
}

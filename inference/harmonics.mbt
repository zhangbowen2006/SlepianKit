///|
pub(all) enum Baseline {
  NoBaseline
  Constant
  Linear
}

///|
pub(all) struct Harmonic {
  frequency : Double
  cosine : Double
  sine : Double
  amplitude : Double
  phase : Double
  cosine_se : Double
  sine_se : Double
}

///|
pub(all) struct HarmonicFit {
  fs : Double
  n : Int32
  baseline : Baseline
  offset_at_midpoint : Double
  slope_per_second : Double
  harmonics : Array[Harmonic]
  residual : Array[Double]
  residual_rms : Double
  residual_df : Int32
  diagonal_ratio : Double
}

///|
priv struct LeastSquares {
  coefficients : Array[Double]
  scaled_se : Array[Double]
  ratio : Double
  df : Int32
}

///|
/// Householder QR with column pivoting, using column-major storage. Recompute
/// norms over the trailing block rather than downdating squared norms near a
/// rank threshold. Matrix is consumed; y is copied by the caller.
fn least_squares(
  cols : Array[Array[Double]],
  rhs : Array[Double],
) -> LeastSquares raise @mt.MTError {
  let n = rhs.length()
  let p = cols.length()
  let perm = Array::makei(p, j => j)
  let mut first = 0.0
  let mut last = 0.0
  for j in 0..<p {
    let mut pivot = j
    let mut best = -1.0
    for q in j..<p {
      let mut ss = 0.0
      for t in j..<n {
        ss += cols[q][t] * cols[q][t]
      }
      if ss > best {
        best = ss
        pivot = q
      }
    }
    if pivot != j {
      let tmp = cols[j]
      cols[j] = cols[pivot]
      cols[pivot] = tmp
      let idx = perm[j]
      perm[j] = perm[pivot]
      perm[pivot] = idx
    }
    let v = cols[j]
    let norm = best.sqrt()
    if j == 0 {
      first = norm
    }
    guard norm > 1.0e-11 * first else {
      raise @mt.Numerical(
        "sinusoidal design is rank deficient or poorly conditioned",
      )
    }
    let old = v[j]
    let diag = if old >= 0.0 { -norm } else { norm }
    let delta = old - diag
    let tau = (diag - old) / diag
    v[j] = diag
    for t in (j + 1)..<n {
      v[t] /= delta
    }
    for q in (j + 1)..<p {
      let c = cols[q]
      let mut proj = c[j]
      for t in (j + 1)..<n {
        proj += v[t] * c[t]
      }
      proj *= tau
      c[j] -= proj
      for t in (j + 1)..<n {
        c[t] -= v[t] * proj
      }
    }
    let mut dot = rhs[j]
    for t in (j + 1)..<n {
      dot += v[t] * rhs[t]
    }
    dot *= tau
    rhs[j] -= dot
    for t in (j + 1)..<n {
      rhs[t] -= v[t] * dot
    }
    last = norm
  }
  let df = n - p
  let mut noise = 0.0
  for t in p..<n {
    noise += rhs[t] * rhs[t]
  }
  let sigma = (noise / df.to_double()).sqrt()
  let solution = Array::make(p, 0.0)
  for rev in 0..<p {
    let j = p - 1 - rev
    let mut v = rhs[j]
    for q in (j + 1)..<p {
      v -= cols[q][j] * solution[q]
    }
    solution[j] = v / cols[j][j]
  }
  // Row squared norms of R^-1 give the diagonal of (A^T A)^-1.
  let norms = Array::make(p, 0.0)
  let work = Array::make(p, 0.0)
  for q in 0..<p {
    for rev in 0..<=q {
      let j = q - rev
      let mut v = if j == q { 1.0 } else { 0.0 }
      for h in (j + 1)..<=q {
        v -= cols[h][j] * work[h]
      }
      work[j] = v / cols[j][j]
      norms[j] += work[j] * work[j]
    }
  }
  let coefficients = Array::make(p, 0.0)
  let scaled_se = Array::make(p, 0.0)
  for j in 0..<p {
    coefficients[perm[j]] = solution[j]
    scaled_se[perm[j]] = sigma * norms[j].sqrt()
  }
  { coefficients, scaled_se, df, ratio: last / first, }
}

///|
fn baseline_size(b : Baseline) -> Int32 {
  match b {
    NoBaseline => 0
    Constant => 1
    Linear => 2
  }
}

///|
fn trig_design(
  n : Int32,
  fs : Double,
  freqs : Array[Double],
  base : Baseline,
) -> Array[Array[Double]] {
  let cols = []
  if baseline_size(base) > 0 {
    cols.push(Array::make(n, 1.0))
  }
  if base is Linear {
    cols.push(
      Array::makei(n, i => {
        (2.0 * i.to_double() - (n - 1).to_double()) / (n - 1).to_double()
      }),
    )
  }
  for f in freqs {
    let cycles = f / fs
    let c = Array::make(n, 0.0)
    let s = Array::make(n, 0.0)
    for t in 0..<n {
      let arg = t.to_double() * cycles
      let a = 2.0 * @math.PI * (arg - @math.floor(arg))
      c[t] = @math.cos(a)
      s[t] = @math.sin(a)
    }
    cols.push(c)
    cols.push(s)
  }
  cols
}

///|
fn amplitude_scale(samples : Array[Double]) -> Double raise @mt.MTError {
  let mut scale = 0.0
  for x in samples {
    guard finite(x) else { raise @mt.Invalid("nonfinite input sample") }
    scale = scale.max(x.abs())
  }
  if scale == 0.0 {
    1.0
  } else {
    scale
  }
}

///|
/// Joint fit to specified (potentially off-grid) frequencies. The ordinate
/// model is offset + slope*(t-midpoint)/fs + Σ(c cos + s sin). Optional
/// coefficient standard errors assume independent, equal-variance residuals
/// at fixed frequencies. They do not include frequency-selection uncertainty.
pub fn fit_harmonics(
  samples : Array[Double],
  fs : Double,
  frequencies : Array[Double],
  baseline~ : Baseline = Constant,
) -> HarmonicFit raise @mt.MTError {
  let n = samples.length()
  let k = frequencies.length()
  let offset = baseline_size(baseline)
  guard n >= 3 &&
    n <= 8192 &&
    k >= 1 &&
    k <= 32 &&
    2 * k + offset < n &&
    finite(fs) &&
    fs > 0.0 else {
    raise @mt.Invalid(
      "invalid sample count, clock, or number of line parameters",
    )
  }
  for f in frequencies {
    guard finite(f) && f > 0.0 && f < fs * 0.5 else {
      raise @mt.Invalid("joint-fit line must be strictly interior to Nyquist")
    }
  }
  let scale = amplitude_scale(samples)
  let raw = samples.map(v => v / scale)
  let design = trig_design(n, fs, frequencies, baseline)
  let fit = least_squares(design, raw)
  let theta = fit.coefficients
  let center = (n - 1).to_double() * 0.5
  let base = if offset > 0 { theta[0] } else { 0.0 }
  let drift = if baseline is Linear { theta[1] } else { 0.0 }
  let residual = Array::makei(n, i => {
    samples[i] / scale - (base + drift * ((i.to_double() - center) / center))
  })
  let harmonics = []
  for j in 0..<k {
    let idx = offset + 2 * j
    let c = theta[idx]
    let s = theta[idx + 1]
    let cycles = frequencies[j] / fs
    for t in 0..<n {
      let a = t.to_double() * cycles
      let arg = 2.0 * @math.PI * (a - @math.floor(a))
      residual[t] -= c * @math.cos(arg) + s * @math.sin(arg)
    }
    let amplitude = @math.hypot(c, s) * scale
    let cosine_se = fit.scaled_se[idx] * scale
    let sine_se = fit.scaled_se[idx + 1] * scale
    guard finite(amplitude) && finite(cosine_se) && finite(sine_se) else {
      raise @mt.Numerical(
        "fitted amplitude or standard error is unrepresentable",
      )
    }
    harmonics.push({
      frequency: frequencies[j],
      cosine: c * scale,
      sine: s * scale,
      amplitude,
      phase: @math.atan2(-s, c),
      cosine_se,
      sine_se,
    })
  }
  let mut ss = 0.0
  for j in 0..<n {
    ss += residual[j] * residual[j]
    residual[j] *= scale
    guard finite(residual[j]) else {
      raise @mt.Numerical("residual exceeds binary64 range")
    }
  }
  let slope_per_second = drift / center * scale * fs
  let offset_at_midpoint = base * scale
  let residual_rms = (ss / n.to_double()).sqrt() * scale
  guard finite(slope_per_second) &&
    finite(offset_at_midpoint) &&
    finite(residual_rms) else {
    raise @mt.Numerical("fitted baseline or RMS exceeds binary64")
  }
  {
    fs,
    n,
    baseline,
    offset_at_midpoint,
    slope_per_second,
    harmonics,
    residual,
    residual_rms,
    residual_df: fit.df,
    diagonal_ratio: fit.ratio,
  }
}

///|
pub(all) struct SearchBand {
  lower : Double
  initial : Double
  upper : Double
}

///|
pub(all) struct RefinedFit {
  fit : HarmonicFit
  initial_rms : Double
  evaluations : Int32
  passes : Int32
  converged : Bool
}

///|
/// Profile the time-domain residual after all sine/cosine coefficients have
/// been refitted. Each line in turn is searched inside its own disjoint band.
/// Select narrow bands around credible detections, rather than a full range;
/// noisy or unresolved records may give local minima or weak identification.
pub fn refine_harmonics(
  samples : Array[Double],
  fs : Double,
  bands : Array[SearchBand],
  baseline~ : Baseline = Constant,
  max_passes~ : Int32 = 5,
  grid_fraction~ : Double = 1.0e-4,
) -> RefinedFit raise @mt.MTError {
  let k = bands.length()
  let n = samples.length()
  guard k >= 1 &&
    k <= 8 &&
    n >= 3 &&
    n <= 8192 &&
    max_passes >= 1 &&
    max_passes <= 12 &&
    finite(grid_fraction) &&
    grid_fraction >= 1.0e-8 &&
    grid_fraction <= 0.1 &&
    finite(fs) &&
    fs > 0.0 else {
    raise @mt.Invalid(
      "invalid line-refinement dimensions or stopping tolerance",
    )
  }
  let bin = fs / n.to_double()
  let epsilon = bin * grid_fraction
  guard epsilon > 0.0 else {
    raise @mt.Invalid("unrepresentable frequency tolerance")
  }
  for j in 0..<k {
    let a = bands[j]
    guard a.lower > 0.0 &&
      a.upper < fs * 0.5 &&
      a.lower < a.upper &&
      a.initial >= a.lower &&
      a.initial <= a.upper &&
      a.upper - a.lower <= 4.0 * bin &&
      (j == 0 || bands[j - 1].upper < a.lower) else {
      raise @mt.Invalid(
        "use sorted disjoint bands, at most four Rayleigh bins wide",
      )
    }
  }
  let freqs = bands.map(a => a.initial)
  let mut best = fit_harmonics(samples, fs, freqs, baseline~)
  let initial_rms = best.residual_rms
  let mut evaluations = 1
  let mut converged = false
  let mut passes = 0
  for pass in 0..<max_passes {
    let mut movement = 0.0
    for j in 0..<k {
      let band = bands[j]
      let previous = freqs[j]
      let mut best_f = previous
      let mut coarse_idx = 0
      let mut coarse_score = 1.0 / 0.0
      let step = (band.upper - band.lower) / 8.0
      for m in 0..<=8 {
        let f = band.lower + step * m.to_double()
        freqs[j] = f
        let candidate = fit_harmonics(samples, fs, freqs, baseline~)
        evaluations += 1
        if candidate.residual_rms < coarse_score {
          coarse_idx = m
          coarse_score = candidate.residual_rms
        }
        if candidate.residual_rms < best.residual_rms {
          best_f = f
          best = candidate
        }
      }
      let mut left = band.lower + step * (coarse_idx - 1).max(0).to_double()
      let mut right = band.lower + step * (coarse_idx + 1).min(8).to_double()
      let g = 0.6180339887498948
      let mut x1 = right - g * (right - left)
      let mut x2 = left + g * (right - left)
      freqs[j] = x1
      let mut q1 = fit_harmonics(samples, fs, freqs, baseline~)
      freqs[j] = x2
      let mut q2 = fit_harmonics(samples, fs, freqs, baseline~)
      evaluations += 2
      for _ in 0..<48 {
        if q1.residual_rms < best.residual_rms {
          best = q1
          best_f = x1
        }
        if q2.residual_rms < best.residual_rms {
          best = q2
          best_f = x2
        }
        if right - left <= epsilon {
          break
        }
        if q1.residual_rms <= q2.residual_rms {
          right = x2
          x2 = x1
          q2 = q1
          x1 = right - g * (right - left)
          freqs[j] = x1
          q1 = fit_harmonics(samples, fs, freqs, baseline~)
        } else {
          left = x1
          x1 = x2
          q1 = q2
          x2 = left + g * (right - left)
          freqs[j] = x2
          q2 = fit_harmonics(samples, fs, freqs, baseline~)
        }
        evaluations += 1
      }
      freqs[j] = best_f
      movement = movement.max((best_f - previous).abs())
    }
    passes = pass + 1
    if movement <= epsilon {
      converged = true
      break
    }
  }
  { fit: best, initial_rms, evaluations, passes, converged, }
}

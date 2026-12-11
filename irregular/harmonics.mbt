///|
pub(all) suberror PeriodError {
  BadSeries(String)
  Degenerate(String)
  SearchLimit(String)
}

///|
pub(all) enum Baseline {
  Zero
  Offset
  Drift
}

///|
fn finite(x : Double) -> Bool {
  !x.is_nan() && !x.is_inf()
}

///|
fn nbase(b : Baseline) -> Int32 {
  match b {
    Zero => 0
    Offset => 1
    Drift => 2
  }
}

///|
/// The epoch is the midpoint of the observation span. Keeping times relative
/// avoids loss of phase precision for large absolute timestamps. Weights are
/// normalized by their maximum (the least-squares optimum is unchanged).
pub struct Series {
  priv times : Array[Double]
  priv values : Array[Double]
  priv weights : Array[Double]
  priv origin : Double
  priv extent : Double
  priv n_used : Int32
}

///|
pub fn series(
  times : Array[Double],
  values : Array[Double],
  weights~ : Array[Double]? = None,
) -> Series raise PeriodError {
  let n = times.length()
  guard n >= 3 && n <= 1048576 && values.length() == n else {
    raise BadSeries("need 3..1048576 paired observations")
  }
  let w = match weights {
    None => Array::make(n, 1.0)
    Some(v) => {
      guard v.length() == n else { raise BadSeries("weight length mismatch") }
      v.copy()
    }
  }
  let mut used = 0
  let mut maximum = 0.0
  let mut first = 0
  let mut last = 0
  for i in 0..<n {
    guard finite(times[i]) && finite(values[i]) && finite(w[i]) && w[i] >= 0.0 else {
      raise BadSeries("nonfinite value or negative weight")
    }
    guard i == 0 || times[i] > times[i - 1] else {
      raise BadSeries("timestamps must be strictly increasing")
    }
    if w[i] > 0.0 {
      if used == 0 {
        first = i
      }
      last = i
      used += 1
      maximum = maximum.max(w[i])
    }
  }
  guard used >= 3 else {
    raise BadSeries("too few positive-weight observations")
  }
  let extent = times[last] - times[first]
  guard finite(extent) && extent > 0.0 else {
    raise BadSeries("unrepresentable observation span")
  }
  let origin = times[first] + extent / 2.0
  let t = []
  let v = []
  let effective = []
  for i in 0..<n {
    if w[i] > 0.0 {
      let scale = w[i] / maximum
      guard scale > 0.0 else {
        raise BadSeries("weight dynamic range exceeds binary64")
      }
      t.push(times[i] - origin)
      v.push(values[i])
      effective.push(scale)
    }
  }
  { times: t, values: v, weights: effective, origin, extent, n_used: used, }
}

///|
pub fn Series::epoch(self : Series) -> Double {
  self.origin
}

///|
pub fn Series::span(self : Series) -> Double {
  self.extent
}

///|
pub fn Series::count(self : Series) -> Int32 {
  self.n_used
}

///|
pub(all) struct Fit {
  frequency : Double
  epoch : Double
  intercept : Double
  slope : Double
  cosine : Array[Double]
  sine : Array[Double]
  rss : Double
  residual_dof : Int32
  pivot_ratio : Double
}

///|
fn cycle(t : Double, f : Double) -> Double raise PeriodError {
  let turns = t * f
  guard finite(turns) && turns.abs() <= 4503599627370496.0 else {
    raise BadSeries(
      "timestamp-frequency product cannot resolve a fraction of a cycle",
    )
  }
  2.0 * @math.PI * (turns - @math.round(turns))
}

///|
pub fn Fit::predict(self : Fit, time : Double) -> Double raise PeriodError {
  guard finite(time) && self.cosine.length() == self.sine.length() else {
    raise BadSeries("invalid timestamp or harmonics")
  }
  let t = time - self.epoch
  let theta = cycle(t, self.frequency)
  let mut y = self.intercept + self.slope * t
  for j in 0..<self.cosine.length() {
    let a = (j + 1).to_double() * theta
    y += self.cosine[j] * @math.cos(a) + self.sine[j] * @math.sin(a)
  }
  guard finite(y) else { raise Degenerate("prediction overflow") }
  y
}

///|
fn dot(a : Array[Double], b : Array[Double]) -> Double {
  let mut sum = 0.0
  let mut c = 0.0
  for i in 0..<a.length() {
    let y = a[i] * b[i] - c
    let tmp = sum + y
    c = tmp - sum - y
    sum = tmp
  }
  sum
}

///|
/// Column-pivoted, reorthogonalized modified Gram-Schmidt. Column norms are
/// recalculated from residuals, avoiding fragile approximate downdates on
/// poorly spaced timestamps. Performs a second projection before backsolve.
fn solve(
  cols : Array[Array[Double]],
  y : Array[Double],
  tol : Double,
) -> (Array[Double], Double) raise PeriodError {
  let p = cols.length()
  if p == 0 {
    return ([], 1.0)
  }
  let perm = Array::makei(p, i => i)
  let r = Array::makei(p, _ => Array::make(p, 0.0))
  let qty = Array::make(p, 0.0)
  let mut first = 0.0
  let mut smallest = 1.0
  for j in 0..<p {
    let mut pivot = j
    let mut maxsq = dot(cols[j], cols[j])
    for i in (j + 1)..<p {
      let a = dot(cols[i], cols[i])
      if a > maxsq {
        maxsq = a
        pivot = i
      }
    }
    guard finite(maxsq) && maxsq > 0.0 else {
      raise Degenerate("zero or nonfinite design column")
    }
    let norm = maxsq.sqrt()
    if j == 0 {
      first = norm
    }
    guard norm > tol * first else {
      raise Degenerate("rank-deficient harmonic design")
    }
    smallest = smallest.min(norm / first)
    if pivot != j {
      let swap = cols[j]
      cols[j] = cols[pivot]
      cols[pivot] = swap
      let ip = perm[j]
      perm[j] = perm[pivot]
      perm[pivot] = ip
      for a in 0..<j {
        let v = r[a][j]
        r[a][j] = r[a][pivot]
        r[a][pivot] = v
      }
    }
    r[j][j] = norm
    let q = cols[j]
    for i in 0..<q.length() {
      q[i] = q[i] / norm
    }
    qty[j] = dot(q, y)
    for k in (j + 1)..<p {
      let h = dot(q, cols[k])
      for i in 0..<q.length() {
        cols[k][i] -= h * q[i]
      }
      let h2 = dot(q, cols[k])
      for i in 0..<q.length() {
        cols[k][i] -= h2 * q[i]
      }
      r[j][k] = h + h2
    }
  }
  let z = Array::make(p, 0.0)
  for idx in 0..<p {
    let row = p - idx - 1
    let mut rhs = qty[row]
    for j in (row + 1)..<p {
      rhs -= r[row][j] * z[j]
    }
    z[row] = rhs / r[row][row]
    guard finite(z[row]) else { raise Degenerate("nonfinite fit coefficients") }
  }
  let out = Array::make(p, 0.0)
  for j in 0..<p {
    out[perm[j]] = z[j]
  }
  (out, smallest)
}

///|
fn Series::model(
  self : Series,
  f : Double,
  h : Int32,
  b : Baseline,
  tol : Double,
) -> Fit raise PeriodError {
  let n = self.n_used
  let base = nbase(b)
  let p = base + 2 * h
  guard h >= 0 &&
    h <= 8 &&
    p < n &&
    tol > 0.0 &&
    tol < 1.0 &&
    finite(f) &&
    f >= 0.0 &&
    (h == 0 || f > 0.0) else {
    raise BadSeries(
      "invalid frequency, harmonics, rank tolerance or observation count",
    )
  }
  guard n.to_int64() * p.to_int64() <= 4194304L else {
    raise SearchLimit("harmonic design storage limit")
  }
  let cols = Array::makei(p, _ => Array::make(n, 0.0))
  let y = Array::make(n, 0.0)
  let anchor = if base > 0 { self.values[0] } else { 0.0 }
  for i in 0..<n {
    let w = self.weights[i].sqrt()
    let t = self.times[i]
    y[i] = (self.values[i] - anchor) * w
    if base >= 1 {
      cols[0][i] = w
    }
    if base >= 2 {
      cols[1][i] = w * (t / self.extent)
    }
    let theta = cycle(t, f)
    for j in 0..<h {
      let a = (j + 1).to_double() * theta
      cols[base + j * 2][i] = w * @math.cos(a)
      cols[base + j * 2 + 1][i] = w * @math.sin(a)
    }
  }
  let (coeff, pivot_ratio) = solve(cols, y, tol)
  let centered_intercept = if base > 0 { coeff[0] } else { 0.0 }
  let intercept = anchor + centered_intercept
  guard finite(intercept) else { raise Degenerate("intercept overflow") }
  let slope = if base == 2 { coeff[1] / self.extent } else { 0.0 }
  let cosine = Array::makei(h, j => coeff[base + 2 * j])
  let sine = Array::makei(h, j => coeff[base + 2 * j + 1])
  let mut rss = 0.0
  let mut c = 0.0
  for i in 0..<n {
    let t = self.times[i]
    let a = cycle(t, f)
    let mut pred = centered_intercept + slope * t
    for j in 0..<h {
      let phase = a * (j + 1).to_double()
      pred += cosine[j] * @math.cos(phase) + sine[j] * @math.sin(phase)
    }
    let d = self.values[i] - anchor - pred
    let e = d * d * self.weights[i] - c
    let sum = rss + e
    c = sum - rss - e
    rss = sum
  }
  guard finite(rss) else {
    raise Degenerate("residual sum of squares overflow")
  }
  {
    frequency: f,
    epoch: self.origin,
    intercept,
    slope,
    cosine,
    sine,
    rss,
    residual_dof: n - p,
    pivot_ratio,
  }
}

///|
pub fn Series::fit(
  self : Series,
  f : Double,
  harmonics~ : Int32 = 1,
  baseline~ : Baseline = Offset,
  tolerance~ : Double = 1.0e-11,
) -> Fit raise PeriodError {
  guard harmonics >= 1 else { raise BadSeries("need at least one harmonic") }
  self.model(f, harmonics, baseline, tolerance)
}

///|
pub(all) struct Periodogram {
  frequencies : Array[Double]
  power : Array[Double?]
  null_rss : Double
  best_bin : Int32?
}

///|
/// Dimensionless reduction in weighted RSS relative to the same baseline.
/// Unidentifiable frequencies (e.g. exact Nyquist on a uniform clock) are
/// absent, not evidence for zero power. There is no intrinsic Nyquist limit
/// for arbitrary times; callers choose a physically meaningful range.
pub fn Series::scan(
  self : Series,
  frequencies : Array[Double],
  harmonics~ : Int32 = 1,
  baseline~ : Baseline = Offset,
  tolerance~ : Double = 1.0e-11,
) -> Periodogram raise PeriodError {
  let nf = frequencies.length()
  let p = 2 * harmonics + nbase(baseline)
  guard harmonics >= 1 &&
    harmonics <= 8 &&
    p < self.n_used &&
    nf > 0 &&
    nf <= 65536 else {
    raise BadSeries("invalid scan grid or design dimension")
  }
  guard nf.to_int64() * self.n_used.to_int64() * p.to_int64() * p.to_int64() <=
    536870912L else {
    raise SearchLimit("requested periodogram exceeds operation budget")
  }
  let initial_rss = self.model(0.0, 0, baseline, tolerance).rss
  // Compare with the centered variation, never with the squared DC offset.
  // Roundoff left after an exactly linear baseline cannot support a test.
  let null_rss = if baseline is Drift {
    let mut reference = 0.0
    for i in 0..<self.n_used {
      let d = self.values[i] - self.values[0]
      reference += self.weights[i] * d * d
    }
    if finite(reference) && initial_rss <= 5.1e-29 * reference {
      0.0
    } else {
      initial_rss
    }
  } else {
    initial_rss
  }
  let power : Array[Double?] = Array::make(nf, None)
  let mut best = -1
  let mut peak = -1.0
  for j in 0..<nf {
    guard frequencies[j] > 0.0 &&
      finite(frequencies[j]) &&
      (j == 0 || frequencies[j] > frequencies[j - 1]) else {
      raise BadSeries("frequencies must be finite, positive and increasing")
    }
    if null_rss == 0.0 {
      continue
    }
    let fit = self.fit(frequencies[j], harmonics~, baseline~, tolerance~) catch {
      Degenerate(_) => continue
      e => raise e
    }
    let gain = (1.0 - fit.rss / null_rss).max(0.0).min(1.0)
    power[j] = Some(gain)
    if gain > peak {
      peak = gain
      best = j
    }
  }
  {
    frequencies: frequencies.copy(),
    power,
    null_rss,
    best_bin: if best < 0 {
      None
    } else {
      Some(best)
    },
  }
}

///|
pub fn Series::sampling_window(
  self : Series,
  frequencies : Array[Double],
) -> Array[Double] raise PeriodError {
  guard frequencies.length().to_int64() * self.n_used.to_int64() <= 67108864L else {
    raise SearchLimit("sampling window grid too large")
  }
  let mut total = 0.0
  for w in self.weights {
    total += w
  }
  let out = []
  for f in frequencies {
    guard finite(f) && f >= 0.0 else {
      raise BadSeries("negative or nonfinite frequency")
    }
    let mut re = 0.0
    let mut im = 0.0
    for i in 0..<self.n_used {
      let a = cycle(self.times[i], f)
      re += self.weights[i] * @math.cos(a)
      im += self.weights[i] * @math.sin(a)
    }
    out.push(re / total * (re / total) + im / total * (im / total))
  }
  out
}

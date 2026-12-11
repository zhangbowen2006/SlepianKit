///|
pub(all) enum Detrend {
  NoDetrend
  Constant
  Linear
}

///|
pub(all) enum Average {
  Mean
  Median
}

///|
pub(all) struct WelchResult {
  frequencies : Array[Double]
  density : Array[Double]
  segments : Int32
  discarded_tail : Int32
  independent_equivalents : Double
}

///|
fn trend_remove(
  x : Array[Double],
  how : Detrend,
) -> Array[Double] raise FrameError {
  guard !x.is_empty() else { raise InvalidFrame("empty detrend record") }
  let out = x.copy()
  let mut delta = 0.0
  for i in 0..<out.length() {
    guard finite(out[i]) else { raise InvalidFrame("nonfinite sample") }
    if !(how is NoDetrend) {
      delta += (out[i] - x[0] - delta) / (i + 1).to_double()
    }
  }
  if how is NoDetrend {
    return out
  }
  for i in 0..<out.length() {
    out[i] = out[i] - x[0] - delta
  }
  if how is Linear && out.length() > 1 {
    let mid = (out.length() - 1).to_double() / 2.0
    let mut xy = 0.0
    let mut xx = 0.0
    for i in 0..<out.length() {
      let t = (i.to_double() - mid) / out.length().to_double()
      xy += t * out[i]
      xx += t * t
    }
    let slope = xy / xx
    for i in 0..<out.length() {
      out[i] -= slope * (i.to_double() - mid) / out.length().to_double()
    }
  }
  out
}

///|
/// Median bias correction for independent exponential ordinates. Overlapping
/// frames may remain correlated; the independent equivalent count is separate.
fn median_bias(m : Int32) -> Double {
  let mut b = 1.0
  for j in 1..<=((m - 1) / 2) {
    b += 1.0 / (2 * j + 1).to_double() - 1.0 / (2 * j).to_double()
  }
  b
}

///|
pub fn Plan::welch(
  self : Plan,
  x : Array[Double],
  average~ : Average = Mean,
  detrend~ : Detrend = Constant,
) -> WelchResult raise FrameError {
  let starts = self.starts(x.length(), Drop)
  guard !starts.is_empty() else {
    raise InvalidFrame("Welch needs at least one full frame")
  }
  let bins = self.transform.size() / 2 + 1
  let store = average is Median
  guard !store || starts.length().to_int64() * bins.to_int64() <= 8388608L else {
    raise InvalidFrame("median-Welch storage limit exceeded")
  }
  let rows : Array[Array[Double]] = []
  let density = Array::make(bins, 0.0)
  for j in 0..<starts.length() {
    let z = Array::makei(self.w.length(), i => x[starts[j] + i])
    let cleared = trend_remove(z, detrend)
    let p = self.density(self.frame(cleared, 0, Drop))
    if store {
      rows.push(p)
    } else {
      for b in 0..<bins {
        density[b] += (p[b] - density[b]) / (j + 1).to_double()
      }
    }
  }
  if store {
    let m = rows.length()
    let bias = median_bias(m)
    let col = Array::make(m, 0.0)
    for b in 0..<bins {
      for j in 0..<m {
        col[j] = rows[j][b]
      }
      col.sort()
      density[b] = (if m % 2 == 1 {
          col[m / 2]
        } else {
          col[m / 2] * 0.5 + col[m / 2 - 1] * 0.5
        }) /
        bias
    }
  }
  let count = starts.length()
  let mut inflation = 1.0
  for lag in 1..<count {
    if lag * self.hop >= self.w.length() {
      break
    }
    let shift = lag * self.hop
    let mut rho = 0.0
    for i in shift..<self.w.length() {
      rho += self.w[i] * self.w[i - shift]
    }
    rho /= self.stats.energy
    inflation += 2.0 * (1.0 - lag.to_double() / count.to_double()) * rho * rho
  }
  {
    frequencies: self.frequencies(),
    density,
    segments: count,
    discarded_tail: x.length() - starts[count - 1] - self.w.length(),
    independent_equivalents: count.to_double() / inflation,
  }
}

///|
/// Estimate a component's instantaneous frequency from the phase change
/// between a pair of frames, using the expected phase advance at each bin.
/// Low-power bins are returned as None. The residual phase is ambiguous by
/// integer multiples of Fs / (second.start-first.start).
pub fn Plan::instantaneous_hz(
  self : Plan,
  first : Slice,
  second : Slice,
  min_magnitude~ : Double = 0.0,
) -> Array[Double?] raise FrameError {
  guard finite(min_magnitude) && min_magnitude >= 0.0 else {
    raise InvalidFrame("invalid magnitude threshold")
  }
  let step = second.start.to_int64() - first.start.to_int64()
  guard step > 0L && step <= 16777216L else {
    raise InvalidFrame("frame separation invalid")
  }
  let n = self.transform.size()
  let bins = n / 2 + 1
  let a = first.coeff
  let b = second.coeff
  guard a.real.length() == bins &&
    a.imag.length() == bins &&
    b.real.length() == bins &&
    b.imag.length() == bins else {
    raise InvalidFrame("frame bin count mismatch")
  }
  let result : Array[Double?] = Array::make(bins, None)
  let dt = step.to_double()
  for k in 0..<bins {
    let ar = a.real[k]
    let ai = a.imag[k]
    let br = b.real[k]
    let bi = b.imag[k]
    guard finite(ar) && finite(ai) && finite(br) && finite(bi) else {
      raise InvalidFrame("nonfinite phase coefficient")
    }
    if @math.hypot(ar, ai) <= min_magnitude ||
      @math.hypot(br, bi) <= min_magnitude {
      continue
    }
    let expected = (k.to_int64() * step % n.to_int64()).to_double() /
      n.to_double()
    let cycles = (@math.atan2(bi, br) - @math.atan2(ai, ar)) / (2.0 * @math.PI) -
      expected
    let residual = cycles - @math.floor(cycles + 0.5)
    result[k] = Some(
      (k.to_double() / n.to_double() + residual / dt) * self.rate,
    )
  }
  result
}

///|
pub(all) struct Ridge {
  bins : Array[Int32]
  frequencies : Array[Double]
  densities : Array[Double]
  starts : Array[Int32]
}

///|
/// Frequencies supported by positive measured power. The fitted path in
/// `bins` and `frequencies` stays continuous across a silent interval, but
/// those path positions are predictions and should not be displayed as peaks.
pub fn Ridge::observed_hz(self : Ridge) -> Array[Double?] {
  Array::makei(self.frequencies.length(), i => {
    if i < self.densities.length() && self.densities[i] > 0.0 {
      Some(self.frequencies[i])
    } else {
      None
    }
  })
}

///|
/// Track a continuous spectral maximum in a bounded frequency band. A jump
/// of d bins costs penalty*d^2 in log-power units. Backtracking includes all
/// frames, so a transient local competitor need not divert the track.
/// Both band edges are inclusive. For odd NFFT the last available frequency
/// lies below Fs/2. Use `observed_hz` to mask unobserved points in the path.
pub fn Plan::ridge(
  self : Plan,
  frames : Array[Slice],
  lo : Double,
  hi : Double,
  max_jump : Int32,
  penalty : Double,
) -> Ridge raise FrameError {
  let axis = self.frequencies()
  guard !frames.is_empty() &&
    finite(lo) &&
    finite(hi) &&
    lo >= 0.0 &&
    lo <= hi &&
    hi <= self.rate * 0.5 &&
    finite(penalty) &&
    penalty >= 0.0 &&
    max_jump >= 0 &&
    max_jump <= 4096 else {
    raise InvalidFrame("invalid ridge bounds or transition penalty")
  }
  let mut left = 0
  while left < axis.length() && axis[left] < lo {
    left += 1
  }
  let mut right = axis.length() - 1
  while right >= 0 && axis[right] > hi {
    right -= 1
  }
  guard right >= left else { raise InvalidFrame("ridge band contains no bins") }
  let width = right - left + 1
  let cells = width.to_int64() * frames.length().to_int64()
  guard cells <= 8388608L &&
    cells * (2 * max_jump.min(width) + 1).to_int64() <= 134217728L else {
    raise InvalidFrame(
      "ridge search too large; narrow frequency band or reduce allowed drift",
    )
  }
  let pred : Array[Array[Int32]] = []
  let raw : Array[Array[Double]] = []
  let mut score = Array::make(width, 0.0)
  for t in 0..<frames.length() {
    guard t == 0 || frames[t].start > frames[t - 1].start else {
      raise InvalidFrame("ridge frames out of order")
    }
    let p = self.density(frames[t])
    let power = Array::makei(width, j => p[j + left])
    raw.push(power)
    let back = Array::make(width, 0)
    let next = Array::make(width, 0.0)
    for j in 0..<width {
      let likelihood = @math.ln(power[j].max(2.2250738585072014e-308))
      if t == 0 {
        next[j] = likelihood
        continue
      }
      let mut best = score[j]
      let mut arg = j
      for i in (j - max_jump).max(0)..<=(j + max_jump).min(width - 1) {
        let d = (i - j).to_double()
        let s = score[i] - penalty * d * d
        if s > best {
          best = s
          arg = i
        }
      }
      next[j] = best + likelihood
      back[j] = arg
    }
    score = next
    pred.push(back)
  }
  let mut winner = 0
  for i in 1..<width {
    if score[i] > score[winner] {
      winner = i
    }
  }
  let bins = Array::make(frames.length(), 0)
  let densities = Array::make(frames.length(), 0.0)
  for rev in 0..<frames.length() {
    let t = frames.length() - 1 - rev
    bins[t] = left + winner
    densities[t] = raw[t][winner]
    winner = pred[t][winner]
  }
  {
    bins,
    frequencies: bins.map(i => axis[i]),
    densities,
    starts: frames.map(f => f.start),
  }
}

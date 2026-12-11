///|
/// One contiguous source slice on a nominal sample lattice. Both stop fields
/// are exclusive. Corresponding samples can enter Welch, a DPSS monitor,
/// or the same cross-channel estimator without a gap being joined silently.
pub(all) struct ClockRun {
  first_row : Int32
  stop_row : Int32
  first_tick : Int64
  stop_tick : Int64
}

///|
pub(all) struct ClockReport {
  epoch : Double
  rate : Double
  ticks : Array[Int64]
  residual_seconds : Array[Double]
  accepted : Array[Bool]
  runs : Array[ClockRun]
  missing_ticks : Int64
  rejected : Int32
  rms_jitter_seconds : Double
  max_jitter_seconds : Double
  drift_ppm : Double?
}

///|
/// Assign measured timestamps to the nearest integer tick. A row whose
/// residual exceeds tolerance is kept in the report, excluded from runs.
/// A duplicate nominal tick is ambiguous and is an error. Epoch, timestamps
/// and rate must use a common unit (seconds and samples/second are usual).
pub fn audit_clock(
  times : Array[Double],
  epoch : Double,
  rate : Double,
  tolerance : Double,
) -> ClockReport raise PeriodError {
  guard !times.is_empty() &&
    times.length() <= 4194304 &&
    finite(epoch) &&
    finite(rate) &&
    rate > 0.0 else {
    raise BadSeries("invalid clock origin, rate or timestamp count")
  }
  guard finite(tolerance) && tolerance >= 0.0 && tolerance * rate < 0.5 else {
    raise BadSeries("clock tolerance must be below half a sample period")
  }
  let ticks = []
  let residual_seconds = []
  let accepted = []
  let runs = []
  let mut first = -1
  let mut count = 0
  let mut missing_ticks = 0L
  let mut max_jitter = 0.0
  let mut sumsq_scaled = 1.0
  let mut mx = 0.0
  let mut my = 0.0
  let mut cxy = 0.0
  let mut cxx = 0.0
  for i in 0..<times.length() {
    let t = times[i]
    guard finite(t) && (i == 0 || t > times[i - 1]) else {
      raise BadSeries("clock times must increase strictly")
    }
    let raw = (t - epoch) * rate
    guard finite(raw) && raw.abs() <= 281474976710656.0 else {
      raise BadSeries(
        "clock tick too far from epoch for reliable fractional resolution",
      )
    }
    let nearest = @math.round(raw)
    let tick = nearest.to_int64()
    if i > 0 {
      guard tick > ticks[i - 1] else {
        raise BadSeries("two observations map to one nominal tick")
      }
      missing_ticks += tick - ticks[i - 1] - 1L
    }
    let residual = (raw - nearest) / rate
    guard finite(residual) else {
      raise BadSeries("clock residual not representable")
    }
    let ok = residual.abs() <= tolerance
    let contiguous = i > 0 && tick == ticks[i - 1] + 1L
    if first >= 0 && (!ok || !contiguous) {
      runs.push({
        first_row: first,
        stop_row: i,
        first_tick: ticks[first],
        stop_tick: ticks[i - 1] + 1L,
      })
      first = -1
    }
    if ok && first < 0 {
      first = i
    }
    ticks.push(tick)
    residual_seconds.push(residual)
    accepted.push(ok)
    // Scaled sum of squares keeps RMS finite for long or very slow clocks.
    let magnitude = residual.abs()
    if magnitude > 0.0 {
      if max_jitter < magnitude {
        let q = max_jitter / magnitude
        sumsq_scaled = 1.0 + sumsq_scaled * q * q
        max_jitter = magnitude
      } else {
        let q = magnitude / max_jitter
        sumsq_scaled += q * q
      }
    }
    if ok {
      count += 1
      // Regression of fractional tick error on tick number gives relative
      // clock-rate drift over the accepted part of the record.
      let x = (tick - ticks[0]).to_double()
      let y = raw - nearest
      let dx = x - mx
      let dy = y - my
      mx += dx / count.to_double()
      my += dy / count.to_double()
      cxy += dx * (y - my)
      cxx += dx * (x - mx)
    }
  }
  let n = ticks.length()
  if first >= 0 {
    runs.push({
      first_row: first,
      stop_row: n,
      first_tick: ticks[first],
      stop_tick: ticks[n - 1] + 1L,
    })
  }
  {
    epoch,
    rate,
    ticks,
    residual_seconds,
    accepted,
    runs,
    missing_ticks,
    rejected: n - count,
    rms_jitter_seconds: max_jitter * (sumsq_scaled / n.to_double()).sqrt(),
    max_jitter_seconds: max_jitter,
    drift_ppm: if cxx > 0.0 {
      Some(1.0e6 * cxy / cxx)
    } else {
      None
    },
  }
}

///|
pub(all) struct JointRun {
  first_tick : Int64
  length : Int32
  starts : Array[Int32]
}

///|
pub(all) struct Alignment {
  runs : Array[JointRun]
  matched : Int32
  skew_rejected : Int32
  max_matched_skew : Double
  channel_unmatched : Array[Int32]
}

///|
/// Intersect acquisition clocks on the same lattice. Only equal ticks from
/// all channels whose *actual* timestamp spread meets max_skew are retained.
/// No interpolation or extrapolation is performed. An unmatched observation
/// splits a source slice even if nominal tick identifiers look contiguous.
pub fn align_clocks(
  axes : Array[Array[Double]],
  epoch : Double,
  rate : Double,
  tolerance : Double,
  max_skew : Double,
) -> Alignment raise PeriodError {
  let k = axes.length()
  guard k >= 2 && k <= 64 && finite(max_skew) && max_skew >= 0.0 else {
    raise BadSeries("need 2..64 channels and finite nonnegative skew")
  }
  let mut total = 0L
  let reports = []
  for time in axes {
    total += time.length().to_int64()
    guard total <= 4194304L else {
      raise SearchLimit("combined clock array exceeds bound")
    }
    reports.push(audit_clock(time, epoch, rate, tolerance))
  }
  let pos = Array::make(k, 0)
  let runs = []
  let mut matched = 0
  let mut skew_rejected = 0
  let mut max_matched_skew = 0.0
  let mut start_tick = 0L
  let mut run_len = 0
  let mut starts = Array::make(k, 0)
  while true {
    let mut done = false
    let mut largest = -9223372036854775807L
    for j in 0..<k {
      while pos[j] < reports[j].ticks.length() && !reports[j].accepted[pos[j]] {
        pos[j] += 1
      }
      if pos[j] >= reports[j].ticks.length() {
        done = true
        break
      }
      let t = reports[j].ticks[pos[j]]
      if t > largest {
        largest = t
      }
    }
    if done {
      break
    }
    let mut advanced = false
    for j in 0..<k {
      while pos[j] < reports[j].ticks.length() &&
            reports[j].ticks[pos[j]] < largest {
        pos[j] += 1
        advanced = true
      }
    }
    if advanced {
      continue
    }
    let mut lo = axes[0][pos[0]]
    let mut hi = lo
    for j in 1..<k {
      let t = axes[j][pos[j]]
      lo = lo.min(t)
      hi = hi.max(t)
    }
    let spread = hi - lo
    if spread <= max_skew {
      let mut contiguous = run_len > 0 &&
        largest == start_tick + run_len.to_int64()
      if contiguous {
        for j in 0..<k {
          if pos[j] != starts[j] + run_len {
            contiguous = false
            break
          }
        }
      }
      if !contiguous {
        if run_len > 0 {
          runs.push({ first_tick: start_tick, length: run_len, starts, })
        }
        start_tick = largest
        starts = pos.copy()
        run_len = 0
      }
      run_len += 1
      matched += 1
      max_matched_skew = max_matched_skew.max(spread)
    } else {
      skew_rejected += 1
    }
    for j in 0..<k {
      pos[j] += 1
    }
  }
  if run_len > 0 {
    runs.push({ first_tick: start_tick, length: run_len, starts, })
  }
  {
    runs,
    matched,
    skew_rejected,
    max_matched_skew,
    channel_unmatched: axes.map(a => a.length() - matched),
  }
}

///|
/// Extract the specified common slice; explicit run selection lets the
/// caller decide whether a shorter stationary segment is still long enough
/// to support the requested spectral bandwidth.
pub fn Alignment::extract(
  self : Alignment,
  channels : Array[Array[Double]],
  run : Int32,
) -> Array[Array[Double]] raise PeriodError {
  guard run >= 0 && run < self.runs.length() else {
    raise BadSeries("unknown joint run")
  }
  let r = self.runs[run]
  guard r.length > 0 && r.starts.length() == channels.length() else {
    raise BadSeries("incompatible channel shape")
  }
  let out = []
  for j in 0..<channels.length() {
    let start = r.starts[j]
    guard start >= 0 && start <= channels[j].length() - r.length else {
      raise BadSeries("data channel does not cover aligned time axis")
    }
    let y = Array::makei(r.length, i => channels[j][start + i])
    for v in y {
      guard finite(v) else {
        raise BadSeries("nonfinite sample in synchronized range")
      }
    }
    out.push(y)
  }
  out
}

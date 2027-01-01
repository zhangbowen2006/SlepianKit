///|
pub(all) suberror StreamError {
  InvalidInput(String)
  Closed(String)
  AnalysisError(String)
}

///|
#derive(Eq)
pub(all) enum Quality {
  Gap
  ClockOffset
  InvalidSample
}

///|
/// A half-open range of bad input ticks. Only the first trace_limit events
/// are stored. Counts include every row and every complete candidate window.
pub(all) struct Issue {
  first : Int64
  stop : Int64
  reason : Quality
}

///|
pub(all) struct Report {
  rows : Int64
  ticks : Int64
  missing_ticks : Int64
  invalid_rows : Int64
  clock_rejected_rows : Int64
  accepted : Int64
  rejected : Int64
  rejected_gap : Int64
  rejected_clock : Int64
  rejected_invalid : Int64
  accepted_start_mod : Int64
  tail : Int32
  peak_buffered : Int32
  buffer_capacity : Int32
  max_block : Int32
  trace : Array[Issue]
  omitted_issues : Int64
  cancelled : Bool
}

///|
pub(all) struct ResultSet {
  report : Report
  spectrum : @mc.SpectralMatrix?
}

///|
/// Synchronized input, with all window positions fixed to the original epoch.
/// Memory depends on the configuration, never the duration of the capture.
struct Stream {
  channels : Int32
  fs : Double
  n : Int32
  hop : Int64
  nfft : Int32
  epoch : Double
  tolerance : Double
  max_block : Int32
  trace_limit : Int32
  tapers : @mt.Tapers
  ring : Array[Array[Double]]
  average : @mc.MatrixAverage
  trace : Array[Issue]
  mut omitted : Int64
  mut cursor : Int32
  mut filled : Int32
  mut peak : Int32
  mut next : Int64
  mut rows : Int64
  mut missing : Int64
  mut invalid : Int64
  mut jitter : Int64
  mut last_gap : Int64
  mut last_bad : Int64
  mut last_jitter : Int64
  mut windows : Int64
  mut reject_gap : Int64
  mut reject_bad : Int64
  mut reject_jitter : Int64
  mut start_mod : Int64
  mut closed : Bool
  mut final_report : Report?
}

///|
fn finite(x : Double) -> Bool {
  !x.is_nan() && !x.is_inf()
}

///|
/// The first configured grid tick is zero. max_block caps a call, not a window.
/// trace_limit = 0 disables retaining locations without disabling counters.
pub fn open_stream(
  channels : Int32,
  fs : Double,
  frame : Int32,
  hop : Int32,
  nfft : Int32,
  nw : Double,
  k : Int32,
  epoch~ : Double = 0.0,
  tolerance~ : Double = 0.0,
  max_block~ : Int32 = 4096,
  trace_limit~ : Int32 = 32,
) -> Stream raise StreamError {
  guard channels >= 2 &&
    channels <= 32 &&
    frame >= 2 &&
    frame <= 8192 &&
    hop >= 1 &&
    hop <= frame &&
    nfft >= frame &&
    nfft <= 65536 else {
    raise InvalidInput("invalid channels, frame, hop or FFT size")
  }
  guard finite(fs) &&
    fs > 0.0 &&
    fs / nfft.to_double() >= 2.2250738585072014e-308 &&
    finite(epoch) &&
    finite(tolerance) &&
    tolerance >= 0.0 &&
    tolerance * fs < 0.5 else {
    raise InvalidInput("invalid grid or timestamp tolerance")
  }
  let pairs = channels * (channels + 1) / 2
  guard max_block >= 1 &&
    max_block <= 65536 &&
    max_block * channels <= 1048576 &&
    trace_limit >= 0 &&
    trace_limit <= 4096 &&
    pairs * (nfft / 2 + 1) <= 2097152 else {
    raise InvalidInput("stream exceeds block, trace or spectral matrix limits")
  }
  let tapers = @mt.dpss(frame, nw, k) catch {
    @mt.Invalid(msg) | @mt.Numerical(msg) => raise InvalidInput(msg)
  }
  {
    channels,
    fs,
    n: frame,
    hop: hop.to_int64(),
    nfft,
    epoch,
    tolerance,
    max_block,
    trace_limit,
    tapers,
    ring: Array::makei(channels, _ => Array::make(frame, 0.0)),
    average: @mc.matrix_average(),
    trace: [],
    omitted: 0L,
    cursor: 0,
    filled: 0,
    peak: 0,
    next: 0L,
    rows: 0L,
    missing: 0L,
    invalid: 0L,
    jitter: 0L,
    last_gap: -1L,
    last_bad: -1L,
    last_jitter: -1L,
    windows: 0L,
    reject_gap: 0L,
    reject_bad: 0L,
    reject_jitter: 0L,
    start_mod: 0L,
    closed: false,
    final_report: None,
  }
}

///|
fn Stream::issue(
  self : Stream,
  first : Int64,
  stop : Int64,
  reason : Quality,
) -> Unit {
  if self.trace.length() < self.trace_limit {
    self.trace.push({ first, stop, reason, })
  } else {
    self.omitted += 1L
  }
}

///|
fn Stream::due(self : Stream, stop : Int64) -> Int64 {
  if stop < self.n.to_int64() {
    0L
  } else {
    (stop - self.n.to_int64()) / self.hop + 1L
  }
}

///|
/// Skip an arbitrarily long hole in constant time. Every candidate that
/// ends inside the hole is rejected. Candidates ending later are checked
/// against last_gap, so a chunk cannot reset the frame grid.
fn Stream::advance_gap(self : Stream, stop : Int64) -> Unit {
  if stop > self.next {
    self.issue(self.next, stop, Gap)
    self.missing += stop - self.next
    self.last_gap = stop - 1L
    self.filled = 0
    self.cursor = 0
    let due = self.due(stop)
    self.reject_gap += due - self.windows
    self.windows = due
    self.next = stop
  }
}

///|
/// Declare the rest of an acquisition interval missing, including a trailing
/// outage when no later observation exists to establish its duration.
pub fn Stream::gap_until(self : Stream, stop : Int64) -> Unit raise StreamError {
  guard !self.closed else { raise Closed("stream already closed") }
  guard stop > self.next && stop <= 281474976710657L else {
    raise InvalidInput("gap end must advance the bounded tick clock")
  }
  self.advance_gap(stop)
}

///|
fn Stream::consume(
  self : Stream,
  tick : Int64,
  channels : Array[Array[Double]],
  row : Int32,
  clock_ok : Bool,
  valid : Bool,
) -> Unit raise StreamError {
  self.advance_gap(tick)
  self.next = tick + 1L
  self.rows += 1L
  if !clock_ok {
    self.jitter += 1L
    self.last_jitter = tick
    self.issue(tick, self.next, ClockOffset)
  }
  if !valid {
    self.invalid += 1L
    self.last_bad = tick
    self.issue(tick, self.next, InvalidSample)
  }
  if !clock_ok || !valid {
    self.filled = 0
    self.cursor = 0
  } else {
    for c in 0..<self.channels {
      self.ring[c][self.cursor] = channels[c][row]
    }
    self.cursor = (self.cursor + 1) % self.n
    self.filled = (self.filled + 1).min(self.n)
    self.peak = self.peak.max(self.filled)
  }
  if self.due(self.next) == self.windows {
    return
  }
  let start = self.windows * self.hop
  self.windows += 1L
  // Exclusive reason counts: missing ticks outrank clock failures, which
  // outrank explicitly invalid values, even when several affect a window.
  if self.last_gap >= start {
    self.reject_gap += 1L
  } else if self.last_jitter >= start {
    self.reject_jitter += 1L
  } else if self.last_bad >= start {
    self.reject_bad += 1L
  } else {
    guard self.filled == self.n else {
      self.closed = true
      raise AnalysisError("incomplete ring for an accepted window")
    }
    let frame = self.ring.map(col => {
      Array::makei(self.n, i => col[(self.cursor + i) % self.n])
    })
    self.average.push(@mc.estimate(frame, self.fs, self.tapers, self.nfft)) catch {
      @mc.Invalid(msg) | @mc.Numerical(msg) | @mc.Singular(msg) => {
        self.closed = true
        raise AnalysisError(msg)
      }
    }
    self.start_mod = (self.start_mod + start) % 1000000007L
  }
}

///|
/// Validate an entire block before advancing any state. Invalid placeholders
/// are ignored only where the caller explicitly marked the row invalid.
fn Stream::validate(
  self : Stream,
  channels : Array[Array[Double]],
  valid : Array[Bool]?,
) -> Int32 raise StreamError {
  guard !self.closed else { raise Closed("stream already closed") }
  guard channels.length() == self.channels else {
    raise InvalidInput("channel count mismatch")
  }
  let size = channels[0].length()
  guard size >= 1 && size <= self.max_block else {
    raise InvalidInput("block size out of range")
  }
  if valid is Some(mask) {
    guard mask.length() == size else {
      raise InvalidInput("invalid quality mask length")
    }
  }
  for col in channels {
    guard col.length() == size else {
      raise InvalidInput("ragged synchronized block")
    }
    for i in 0..<size {
      if valid is Some(mask) && !mask[i] {
        continue
      }
      guard finite(col[i]) else {
        raise InvalidInput("non-finite unmasked observation")
      }
    }
  }
  size
}

///|
fn valid_at(valid : Array[Bool]?, i : Int32) -> Bool {
  match valid {
    Some(mask) => mask[i]
    None => true
  }
}

///|
/// Positions are absolute, zero-based sample ticks. A jump declares missing
/// ticks. Out-of-order input fails without consuming any part of the block.
pub fn Stream::push_ticks(
  self : Stream,
  first : Int64,
  channels : Array[Array[Double]],
  valid~ : Array[Bool]? = None,
) -> Unit raise StreamError {
  let size = self.validate(channels, valid)
  guard first >= self.next && first <= 281474976710657L - size.to_int64() else {
    raise InvalidInput("overlapping or out-of-range input ticks")
  }
  for i in 0..<size {
    self.consume(first + i.to_int64(), channels, i, true, valid_at(valid, i))
  }
}

///|
/// audit_clock handles rounding and residuals. Cross-block ordering is
/// checked here against the last consumed tick, including rejected rows.
pub fn Stream::push_timed(
  self : Stream,
  times : Array[Double],
  channels : Array[Array[Double]],
  valid~ : Array[Bool]? = None,
) -> Unit raise StreamError {
  let size = self.validate(channels, valid)
  guard times.length() == size else {
    raise InvalidInput("timestamp count mismatch")
  }
  let clock = @clock.audit_clock(times, self.epoch, self.fs, self.tolerance) catch {
    @clock.BadSeries(msg) | @clock.Degenerate(msg) | @clock.SearchLimit(msg) =>
      raise InvalidInput(msg)
  }
  guard clock.ticks[0] >= self.next else {
    raise InvalidInput("duplicate or out-of-order tick across blocks")
  }
  for i in 0..<size {
    self.consume(
      clock.ticks[i],
      channels,
      i,
      clock.accepted[i],
      valid_at(valid, i),
    )
  }
}

///|
/// Decode one bounded WAVE range directly into the same grid. File offset
/// and analysis tick are separate so a later file can resume after an outage.
pub fn Stream::push_wave(
  self : Stream,
  wave : @rec.Wave,
  selection : Array[Int32],
  offset : Int32,
  count : Int32,
  first : Int64,
  valid~ : Array[Bool]? = None,
) -> Unit raise StreamError {
  guard !self.closed else { raise Closed("stream already closed") }
  guard selection.length() == self.channels &&
    count >= 1 &&
    count <= self.max_block &&
    wave.format().sample_rate.to_double() == self.fs else {
    raise InvalidInput("incompatible WAVE channels, rate or block size")
  }
  for i in 0..<selection.length() {
    for j in 0..<i {
      guard selection[i] != selection[j] else {
        raise InvalidInput("repeated WAVE channel")
      }
    }
  }
  let block = wave.read_channels(selection, offset, count) catch {
    @rec.InvalidWave(s)
    | @rec.UnsupportedWave(s)
    | @rec.RangeWave(s)
    | @rec.SourceError(s) => raise InvalidInput(s)
  }
  self.push_ticks(first, block, valid~)
}

///|
pub fn Stream::progress(self : Stream) -> Report {
  if self.final_report is Some(r) {
    return { ..r, trace: r.trace.copy(), }
  }
  let tail = if self.windows == 0L {
    self.next
  } else {
    self.next - ((self.windows - 1L) * self.hop + self.n.to_int64())
  }
  {
    rows: self.rows,
    ticks: self.next,
    missing_ticks: self.missing,
    invalid_rows: self.invalid,
    clock_rejected_rows: self.jitter,
    accepted: self.average.frames(),
    rejected: self.reject_gap + self.reject_bad + self.reject_jitter,
    rejected_gap: self.reject_gap,
    rejected_clock: self.reject_jitter,
    rejected_invalid: self.reject_bad,
    accepted_start_mod: self.start_mod,
    tail: tail.to_int(),
    peak_buffered: self.peak,
    buffer_capacity: self.n,
    max_block: self.max_block,
    trace: self.trace.copy(),
    omitted_issues: self.omitted,
    cancelled: false,
  }
}

///|
/// End exactly once. An expected length mismatch leaves the stream open for
/// outstanding input. A cancelled result exposes only already complete frames.
pub fn Stream::finish(
  self : Stream,
  expected_ticks~ : Int64? = None,
  cancel~ : Bool = false,
) -> ResultSet raise StreamError {
  guard !self.closed else { raise Closed("stream already closed") }
  if expected_ticks is Some(ticks) && !cancel && ticks != self.next {
    raise InvalidInput("capture ended before or after the declared end tick")
  }
  let spectrum = if self.average.frames() == 0L {
    None
  } else {
    Some(
      self.average.snapshot() catch {
        _ => raise AnalysisError("snapshot failed")
      },
    )
  }
  let report = self.progress()
  self.final_report = Some({
    ..report,
    trace: report.trace.copy(),
    cancelled: cancel,
  })
  self.closed = true
  self.average.clear()
  { report: { ..report, cancelled: cancel, }, spectrum, }
}

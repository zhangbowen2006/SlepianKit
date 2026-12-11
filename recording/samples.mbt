///|
fn Wave::bounds(
  self : Wave,
  start : Int32,
  count : Int32,
) -> Unit raise WaveError {
  guard start >= 0 &&
    count >= 0 &&
    start <= self.nframes &&
    count <= self.nframes - start else {
    raise RangeWave("frame range exceeds recording")
  }
}

///|
fn Wave::channel_index(self : Wave, ch : Int32) -> Unit raise WaveError {
  guard ch >= 0 && ch < self.fmt.channels else {
    raise RangeWave("unknown channel")
  }
}

///|
fn decode_sample(
  f : WaveFormat,
  b : Bytes,
  at : Int32,
  be : Bool,
) -> Double raise WaveError {
  if f.encoding == IEEEFloat {
    let v = if f.container_bits == 64 {
      u64(b, at, be).reinterpret_as_double()
    } else {
      Float::reinterpret_from_uint(u32(b, at, be)).to_double()
    }
    guard finite(v) else { raise InvalidWave("nonfinite IEEE audio sample") }
    return v
  }
  // Valid integer bits occupy the MSBs of the container. 8-bit PCM is
  // unsigned offset binary, including the 8-bit extensible representation.
  let n = f.container_bits / 8
  let raw = uint_word(b, at, n, be)
  let signed = if n == 1 {
    raw.reinterpret_as_int() - 128
  } else {
    let extra = 32 - f.container_bits
    (raw << extra).reinterpret_as_int() >> extra
  }
  let code = signed >> (f.container_bits - f.valid_bits)
  let scale = (1UL << (f.valid_bits - 1)).to_double()
  code.to_double() / scale
}

///|
fn Wave::block(
  self : Wave,
  start : Int32,
  count : Int32,
) -> Bytes raise WaveError {
  let stride = self.fmt.block_align
  let n = checked_length(
    count.to_uint64() * stride.to_uint64(),
    2147483647,
    "audio block",
  )
  self.read(self.audio.offset + start.to_uint64() * stride.to_uint64(), n)
}

///|
/// Read desired channels in one pass over bounded I/O blocks; preserves
/// order and supports input routed to several destinations. Returned rows
/// are independent, even if the caller selects the same channel twice.
pub fn Wave::read_channels(
  self : Wave,
  selected : Array[Int32],
  start : Int32,
  count : Int32,
) -> Array[Array[Double]] raise WaveError {
  self.bounds(start, count)
  guard !selected.is_empty() else {
    raise RangeWave("select one or more channels")
  }
  for ch in selected {
    self.channel_index(ch)
  }
  guard selected.length().to_uint64() * count.to_uint64() <= 16777216UL else {
    raise RangeWave("read exceeds 16M output samples; use a frame window")
  }
  let result = Array::makei(selected.length(), _ => Array::make(count, 0.0))
  let stride = self.fmt.block_align
  let unit = self.fmt.container_bits / 8
  let step = (65536 / stride).max(1)
  let mut done = 0
  while done < count {
    let frames = (count - done).min(step)
    let raw = self.block(start + done, frames)
    for j in 0..<selected.length() {
      let origin = selected[j] * unit
      let row = result[j]
      for t in 0..<frames {
        row[done + t] = decode_sample(
          self.fmt,
          raw,
          t * stride + origin,
          self.be(),
        )
      }
    }
    done += frames
  }
  result
}

///|
pub fn Wave::read_channel(
  self : Wave,
  channel : Int32,
  start : Int32,
  count : Int32,
) -> Array[Double] raise WaveError {
  self.read_channels([channel], start, count)[0]
}

///|
/// Map a single speaker bit from WAVE_FORMAT_EXTENSIBLE to its interleaved
/// channel index. Non-directional recordings with no mask return None.
pub fn WaveFormat::channel_for_speaker(
  self : WaveFormat,
  speaker : UInt32,
) -> Int32? {
  if speaker == 0U ||
    speaker.popcnt() != 1 ||
    (self.channel_mask & speaker) == 0U {
    return None
  }
  Some((self.channel_mask & (speaker - 1U)).popcnt())
}

///|
pub(all) struct ChannelStats {
  count : Int32
  minimum : Double
  maximum : Double
  mean : Double
  rms : Double
  std_population : Double
  full_scale_samples : Int32
}

///|
/// Bounded-memory summary. Constant-offset channels and large finite IEEE
/// amplitudes use a dynamic power-of-two-like scale (the maximal amplitude)
/// for second moments. Measurements are in normalized file units.
pub fn Wave::channel_stats(
  self : Wave,
  ch : Int32,
  start : Int32,
  count : Int32,
) -> ChannelStats raise WaveError {
  self.bounds(start, count)
  self.channel_index(ch)
  guard count > 0 else { raise RangeWave("empty channel statistics") }
  let mut n = 0
  let mut mean = 0.0
  let mut m2 = 0.0
  let mut square_sum = 0.0
  let mut scale = 0.0
  let mut low = 0.0
  let mut high = 0.0
  let mut full = 0
  let top = if self.fmt.encoding == IntegerPCM {
    1.0 - 1.0 / (1UL << (self.fmt.valid_bits - 1)).to_double()
  } else {
    1.0
  }
  let block_frames = (65536 / self.fmt.block_align).max(1)
  while n < count {
    let values = self.read_channel(ch, start + n, (count - n).min(block_frames))
    for value in values {
      if n == 0 {
        low = value
        high = value
      }
      low = low.min(value)
      high = high.max(value)
      if value <= -1.0 || value >= top {
        full += 1
      }
      let absval = value.abs()
      if absval > scale {
        let ratio = scale / absval
        mean *= ratio
        m2 *= ratio * ratio
        square_sum *= ratio * ratio
        scale = absval
      }
      let unit = if scale == 0.0 { 0.0 } else { value / scale }
      n += 1
      let delta = unit - mean
      mean += delta / n.to_double()
      m2 += delta * (unit - mean)
      square_sum += unit * unit
    }
  }
  {
    count,
    minimum: low,
    maximum: high,
    mean: mean * scale,
    rms: (square_sum / n.to_double()).sqrt() * scale,
    std_population: (m2.max(0.0) / n.to_double()).sqrt() * scale,
    full_scale_samples: full,
  }
}

///|
pub(all) struct Calibration {
  gain : Double
  offset : Double
  unit : String
}

///|
/// Derive physical units per normalized unit from two actual calibration
/// points. Coefficients can invert polarity (e.g. an inverted accelerometer).
pub fn calibration_from_points(
  file0 : Double,
  physical0 : Double,
  file1 : Double,
  physical1 : Double,
  unit : String,
) -> Calibration raise WaveError {
  guard finite(file0) &&
    finite(file1) &&
    finite(physical0) &&
    finite(physical1) &&
    file0 != file1 &&
    !unit.is_empty() else {
    raise RangeWave("invalid calibration points or unit")
  }
  let gain = (physical1 - physical0) / (file1 - file0)
  let offset = physical0 - gain * file0
  guard finite(gain) && finite(offset) else {
    raise RangeWave("calibration overflows")
  }
  { gain, offset, unit, }
}

///|
pub fn Wave::read_calibrated(
  self : Wave,
  ch : Int32,
  start : Int32,
  count : Int32,
  calibration : Calibration,
) -> Array[Double] raise WaveError {
  guard finite(calibration.gain) &&
    finite(calibration.offset) &&
    !calibration.unit.is_empty() else {
    raise RangeWave("invalid calibration")
  }
  let x = self.read_channel(ch, start, count)
  for i in 0..<x.length() {
    let v = x[i] * calibration.gain + calibration.offset
    guard finite(v) else { raise RangeWave("calibrated sample overflows") }
    x[i] = v
  }
  x
}

///|
pub(all) struct WaveWindow {
  start : Int32
  valid_frames : Int32
  channels : Array[Array[Double]]
}

///|
pub struct WindowReader {
  priv wave : Wave
  priv selected : Array[Int32]
  priv width : Int32
  priv hop : Int32
  priv stop : Int32
  priv partial : Bool
  priv mut pos : Int32
}

///|
/// Traverse [start,start+count). If partial=true, the first terminal short
/// window is returned at its true length and iteration then ends.
pub fn Wave::windows(
  self : Wave,
  channels : Array[Int32],
  start : Int32,
  count : Int32,
  width : Int32,
  hop : Int32,
  partial~ : Bool = false,
) -> WindowReader raise WaveError {
  self.bounds(start, count)
  guard width > 0 && hop > 0 && !channels.is_empty() else {
    raise RangeWave("invalid window selection")
  }
  guard channels.length().to_uint64() * width.to_uint64() <= 16777216UL else {
    raise RangeWave("window exceeds memory limit")
  }
  for channel in channels {
    self.channel_index(channel)
  }
  {
    wave: self,
    selected: channels.map(ch => ch),
    width,
    hop,
    stop: start + count,
    partial,
    pos: start,
  }
}

///|
pub fn WindowReader::next(self : WindowReader) -> WaveWindow? raise WaveError {
  let available = self.stop - self.pos
  if available <= 0 || (available < self.width && !self.partial) {
    return None
  }
  let count = self.width.min(available)
  let start = self.pos
  let channels = self.wave.read_channels(self.selected, start, count)
  // Advance only after a complete I/O request, so callers may retry a failed read.
  self.pos += if count < self.width {
    available
  } else {
    available.min(self.hop)
  }
  Some({ start, valid_frames: count, channels, })
}

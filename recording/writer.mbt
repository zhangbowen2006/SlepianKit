///|
/// Controls the quantizer when physical input falls beyond the signed code
/// range. Reject also catches +1.0: the maximal PCM code is 1 - 1/scale.
pub(all) enum ClipPolicy {
  Reject
  Saturate
}

///|
pub struct WaveWriter {
  priv fmt : WaveFormat
  priv kind : Container
  priv send : (Bytes) -> Bool
  priv expected : Int32
  priv clip : ClipPolicy
  priv mut received : Int32
  priv mut clipped : Int64
  priv mut state : Int32
}

///|
fn writer_format(
  channels : Int32,
  rate : Int32,
  bits : Int32,
  valid : Int32,
  mask : UInt32,
  encoding : Encoding,
  be : Bool,
) -> (Bytes, WaveFormat) raise WaveError {
  guard channels >= 1 &&
    channels <= 65535 &&
    rate >= 1 &&
    bits >= 1 &&
    bits <= 64 &&
    valid >= 1 &&
    valid <= bits else {
    raise RangeWave("invalid output format")
  }
  let stride = channels * (bits / 8)
  let bytes_per_s = stride.to_uint64() * rate.to_uint64()
  guard stride <= 65535 && bytes_per_s <= 0xffffffffUL else {
    raise RangeWave("output WAVE format arithmetic overflows")
  }
  let ext = mask != 0U ||
    valid != bits ||
    channels > 2 ||
    (encoding == IntegerPCM && bits > 16)
  let code = if encoding == IntegerPCM { 1 } else { 3 }
  let p = @buffer.Buffer()
  write_u16(p, if ext { 65534 } else { code }, be)
  write_u16(p, channels, be)
  write_u32(p, rate.reinterpret_as_uint(), be)
  write_u32(p, bytes_per_s.to_uint(), be)
  write_u16(p, stride, be)
  write_u16(p, bits, be)
  if ext {
    write_u16(p, 22, be)
    write_u16(p, valid, be)
    write_u32(p, mask, be)
    write_u32(p, code.reinterpret_as_uint(), be)
    write_u16(p, 0, be)
    write_u16(p, 16, be)
    p.write_bytes(b"\x80\x00\x00\xaa\x00\x38\x9b\x71")
  } else if encoding == IEEEFloat {
    write_u16(p, 0, be)
  }
  let raw = p.to_bytes()
  (raw, parse_fmt(raw, be))
}

///|
/// Plan the header once from the sample count so even RF64 can be written to
/// a forward-only sink. sink must consume the complete block and report true.
/// A sink failure makes that writer unusable; never retry a partial byte write.
pub fn begin_writer(
  channels : Int32,
  sample_rate : Int32,
  encoding : Encoding,
  bits : Int32,
  frames : Int32,
  sink : (Bytes) -> Bool,
  valid_bits~ : Int32? = None,
  channel_mask~ : UInt32 = 0U,
  container~ : Container = Riff,
  clip~ : ClipPolicy = Reject,
) -> WaveWriter raise WaveError {
  guard frames >= 0 else { raise RangeWave("negative output frame count") }
  let be = container == Rifx
  let (fmtdata, fmt) = writer_format(
    channels,
    sample_rate,
    bits,
    valid_bits.unwrap_or(bits),
    channel_mask,
    encoding,
    be,
  )
  let data_size = frames.to_uint64() * fmt.block_align.to_uint64()
  let ext = container == Rf64 || container == Bw64
  let chunks = @buffer.Buffer()
  write_chunk(chunks, "fmt ", fmtdata, be)
  if encoding == IEEEFloat {
    let fact = @buffer.Buffer()
    write_u32(fact, frames.reinterpret_as_uint(), be)
    write_chunk(chunks, "fact", fact.to_bytes(), be)
  }
  let total = 4UL +
    chunks.length().to_uint64() +
    8UL +
    data_size +
    data_size % 2UL +
    (if ext { 36UL } else { 0UL })
  guard ext || total < 0xffffffffUL else {
    raise RangeWave("choose RF64/BW64 for this output length")
  }
  let header = @buffer.Buffer()
  header.write_string_utf8(
    match container {
      Riff => "RIFF"
      Rifx => "RIFX"
      Rf64 => "RF64"
      Bw64 => "BW64"
    },
  )
  write_u32(header, if ext { 0xffffffffU } else { total.to_uint() }, be)
  header.write_bytes(b"WAVE")
  if ext {
    let sizes = @buffer.Buffer()
    sizes.write_uint64_le(total)
    sizes.write_uint64_le(data_size)
    sizes.write_uint64_le(
      if container == Bw64 {
        0UL
      } else {
        frames.to_uint64()
      },
    )
    sizes.write_uint_le(0U)
    write_chunk(header, "ds64", sizes.to_bytes(), false)
  }
  header.write_bytes(chunks.to_bytes())
  header.write_bytes(b"data")
  write_u32(header, if ext { 0xffffffffU } else { data_size.to_uint() }, be)
  guard sink(header.to_bytes()) else {
    raise SourceError("output rejected WAVE header")
  }
  {
    fmt,
    kind: container,
    send: sink,
    expected: frames,
    clip,
    received: 0,
    clipped: 0L,
    state: 0,
  }
}

///|
fn encode_value(
  b : @buffer.Buffer,
  v : Double,
  f : WaveFormat,
  be : Bool,
  policy : ClipPolicy,
) -> Bool raise WaveError {
  guard finite(v) else { raise RangeWave("cannot encode nonfinite sample") }
  if f.encoding == IEEEFloat {
    if f.container_bits == 64 {
      if be {
        b.write_double_be(v)
      } else {
        b.write_double_le(v)
      }
    } else {
      let s = Float::from_double(v)
      guard !s.is_inf() else { raise RangeWave("float32 sample overflow") }
      if be {
        b.write_float_be(s)
      } else {
        b.write_float_le(s)
      }
    }
    return false
  }
  let scale = (1UL << (f.valid_bits - 1)).to_double()
  let max_code = scale - 1.0
  let bounded = v.max(-1.0).min(max_code / scale)
  let clipped = bounded != v
  if clipped {
    match policy {
      Reject => raise RangeWave("integer sample outside representable range")
      Saturate => ()
    }
  }
  let code = (bounded * scale).round().to_int64()
  let mut bits = (code << (f.container_bits - f.valid_bits))
    .reinterpret_as_uint64()
    .to_uint()
  if f.container_bits == 8 {
    bits += 128U
  }
  let n = f.container_bits / 8
  for i in 0..<n {
    let j = if be { n - 1 - i } else { i }
    b.write_byte((bits >> (j * 8)).to_byte())
  }
  clipped
}

///|
/// Append planar channel blocks in native order. The entire batch is
/// validated before sending; failed numerical input leaves position unchanged.
pub fn WaveWriter::append(
  self : WaveWriter,
  planes : Array[Array[Double]],
) -> Unit raise WaveError {
  guard self.state == 0 else { raise RangeWave("writer closed or failed") }
  guard planes.length() == self.fmt.channels else {
    raise RangeWave("channel count differs from output format")
  }
  let n = planes[0].length()
  guard n <= self.expected - self.received &&
    n.to_uint64() * self.fmt.block_align.to_uint64() <= 16777216UL else {
    raise RangeWave(
      "batch length exceeds declared output or 16 MiB transfer limit",
    )
  }
  for plane in planes {
    guard plane.length() == n else { raise RangeWave("unequal plane lengths") }
  }
  if n == 0 {
    return
  }
  let payload = @buffer.Buffer()
  let mut clips = 0L
  for i in 0..<n {
    for plane in planes {
      if encode_value(payload, plane[i], self.fmt, self.kind == Rifx, self.clip) {
        clips += 1L
      }
    }
  }
  guard (self.send)(payload.to_bytes()) else {
    self.state = 2
    raise SourceError("output rejected audio block")
  }
  self.received += n
  self.clipped += clips
}

///|
/// Validate the declared frame count, append the RIFF word-alignment pad,
/// and return the number of samples actually saturated across all channels.
pub fn WaveWriter::finish(self : WaveWriter) -> Int64 raise WaveError {
  guard self.state == 0 else { raise RangeWave("writer closed or failed") }
  guard self.received == self.expected else {
    raise RangeWave("missing declared sample frames")
  }
  if self.fmt.block_align % 2 == 1 && self.received % 2 == 1 {
    guard (self.send)(b"\x00") else {
      self.state = 2
      raise SourceError("output rejected final pad")
    }
  }
  self.state = 1
  self.clipped
}

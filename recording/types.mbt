///|
/// Errors separate unsupported encodings from damaged containers or source I/O.
pub(all) suberror WaveError {
  InvalidWave(String)
  UnsupportedWave(String)
  RangeWave(String)
  SourceError(String)
}

///|
pub(all) enum Container {
  Riff
  Rifx
  Rf64
  Bw64
} derive(Eq)

///|
pub(all) enum Encoding {
  IntegerPCM
  IEEEFloat
} derive(Eq)

///|
pub(all) struct WaveFormat {
  channels : Int32
  sample_rate : Int32
  container_bits : Int32
  valid_bits : Int32
  block_align : Int32
  channel_mask : UInt32
  encoding : Encoding
  extensible : Bool
}

///|
/// Offset is the first byte of the payload, not the eight-byte chunk header.
pub(all) struct ChunkRef {
  id : String
  offset : UInt64
  size : UInt64
}

///|
pub(all) struct CuePoint {
  id : UInt32
  frame : Int32
  label : String?
  note : String?
  region_frames : Int32?
}

///|
/// Inclusive first and last sample, as specified by the RIFF smpl chunk.
pub(all) struct SampleLoop {
  id : UInt32
  mode : UInt32
  first : Int32
  last : Int32
  fraction : UInt32
  play_count : UInt32
}

///|
pub(all) struct Broadcast {
  description : String
  originator : String
  originator_reference : String
  date : String
  time : String
  reference : UInt64
  version : Int32
  umid : Bytes?
  loudness_value : Double?
  loudness_range : Double?
  max_true_peak_level : Double?
  max_momentary_loudness : Double?
  max_short_term_loudness : Double?
  coding_history : String
}

///|
pub struct Wave {
  priv reader : (UInt64, Int32) -> Bytes?
  priv physical_size : UInt64
  priv kind : Container
  priv fmt : WaveFormat
  priv spans : Array[ChunkRef]
  priv audio : ChunkRef
  priv nframes : Int32
}

///|
pub fn Wave::format(self : Wave) -> WaveFormat {
  self.fmt
}

///|
pub fn Wave::frame_count(self : Wave) -> Int32 {
  self.nframes
}

///|
pub fn Wave::container(self : Wave) -> Container {
  self.kind
}

///|
pub fn Wave::duration_seconds(self : Wave) -> Double {
  self.nframes.to_double() / self.fmt.sample_rate.to_double()
}

///|
/// The directory is copied. Reordering the result cannot modify the recording.
pub fn Wave::chunks(self : Wave) -> Array[ChunkRef] {
  self.spans.map(c => c)
}

///|
fn Wave::chunk(self : Wave, id : String) -> ChunkRef? {
  for c in self.spans {
    if c.id == id {
      return Some(c)
    }
  }
  None
}

///|
fn Wave::be(self : Wave) -> Bool {
  self.kind == Rifx
}

///|
fn checked_length(
  n : UInt64,
  max_size : Int32,
  what : String,
) -> Int32 raise WaveError {
  guard n <= max_size.to_uint64() else {
    raise RangeWave(what + " exceeds this operation's memory limit")
  }
  n.to_int()
}

///|
fn get_exact(
  size : UInt64,
  read_at : (UInt64, Int32) -> Bytes?,
  offset : UInt64,
  count : Int32,
) -> Bytes raise WaveError {
  guard count >= 0 && offset <= size && count.to_uint64() <= size - offset else {
    raise InvalidWave("read outside declared file")
  }
  if count == 0 {
    return b""
  }
  guard read_at(offset, count) is Some(bytes) && bytes.length() == count else {
    raise SourceError("range source did not return the requested bytes")
  }
  bytes
}

///|
fn Wave::read(
  self : Wave,
  offset : UInt64,
  count : Int32,
) -> Bytes raise WaveError {
  get_exact(self.physical_size, self.reader, offset, count)
}

///|
/// Metadata is optional, read lazily, and bounded separately from sample data.
fn Wave::metadata(self : Wave, c : ChunkRef) -> Bytes raise WaveError {
  self.read(c.offset, checked_length(c.size, 8388608, "metadata chunk"))
}

///|
fn uint_word(x : Bytes, off : Int32, n : Int32, be : Bool) -> UInt32 {
  let mut value = 0U
  for i in 0..<n {
    let j = if be { off + i } else { off + n - 1 - i }
    value = (value << 8) | x[j].to_uint()
  }
  value
}

///|
fn u16(x : Bytes, off : Int32, be : Bool) -> Int32 {
  uint_word(x, off, 2, be).reinterpret_as_int()
}

///|
fn u32(x : Bytes, off : Int32, be : Bool) -> UInt32 {
  uint_word(x, off, 4, be)
}

///|
fn u64(x : Bytes, off : Int32, be : Bool) -> UInt64 {
  let lo = if be { off + 4 } else { off }
  let hi = if be { off } else { off + 4 }
  (u32(x, hi, be).to_uint64() << 32) | u32(x, lo, be).to_uint64()
}

///|
/// RIFF tags are four raw bytes. The ISO-8859-1 mapping is reversible even
/// for unknown private tags. Do not decode arbitrary binary as UTF-8.
fn byte_text(
  x : Bytes,
  off : Int32,
  count : Int32,
  stop_at_zero : Bool,
) -> String {
  let b = StringBuilder()
  for i in off..<(off + count) {
    let v = x[i].to_int()
    if stop_at_zero && v == 0 {
      break
    }
    if v.to_char() is Some(c) {
      b.write_char(c)
    }
  }
  b.to_string()
}

///|
fn fourcc(x : Bytes, off : Int32) -> String {
  byte_text(x, off, 4, false)
}

///|
fn slice_bytes(x : Bytes, off : Int32, n : Int32) -> Bytes {
  x[off:off + n].to_owned()
}

///|
fn text_field(x : Bytes, off : Int32, n : Int32) -> String {
  let mut end = off
  while end < off + n && x[end] != b'\x00' {
    end += 1
  }
  // Prefer UTF-8 labels; old RIFF editors also store local eight-bit text.
  @utf8.decode(x[off:end]) catch {
    _ => byte_text(x, off, end - off, false)
  }
}

///|
fn write_u16(b : @buffer.Buffer, value : Int32, be : Bool) -> Unit {
  if be {
    b.write_uint16_be(value.to_uint16())
  } else {
    b.write_uint16_le(value.to_uint16())
  }
}

///|
fn write_u32(b : @buffer.Buffer, value : UInt32, be : Bool) -> Unit {
  if be {
    b.write_uint_be(value)
  } else {
    b.write_uint_le(value)
  }
}

///|
fn write_chunk(
  b : @buffer.Buffer,
  tag : String,
  payload : Bytes,
  be : Bool,
) -> Unit {
  b.write_string_utf8(tag)
  write_u32(b, payload.length().reinterpret_as_uint(), be)
  b.write_bytes(payload)
  if payload.length() % 2 != 0 {
    b.write_byte(b'\x00')
  }
}

///|
fn finite(v : Double) -> Bool {
  !v.is_nan() && !v.is_inf()
}

///|
pub extend Container with Eq::{not_equal, equal}

///|
pub extend Encoding with Eq::{not_equal, equal}

///|
priv struct SizeTable {
  riff : UInt64
  data_bytes : UInt64
  samples : UInt64
  rows : Map[String, Array[UInt64]]
  used : Map[String, Int32]
  mut used_data : Bool
}

///|
fn read_ds64(
  size : UInt64,
  r : (UInt64, Int32) -> Bytes?,
) -> SizeTable raise WaveError {
  let h = get_exact(size, r, 12UL, 8)
  guard fourcc(h, 0) == "ds64" else {
    raise InvalidWave("missing initial ds64")
  }
  let length = u32(h, 4, false).to_uint64()
  guard length >= 28UL && length <= size - 20UL else {
    raise InvalidWave("invalid ds64 length")
  }
  let base = get_exact(size, r, 20UL, 28)
  let row_count = u32(base, 24, false).to_uint64()
  guard row_count <= (length - 28UL) / 12UL && row_count <= 65536UL else {
    raise InvalidWave("invalid or excessive ds64 table")
  }
  let raw = get_exact(size, r, 48UL, row_count.to_int() * 12)
  let rows : Map[String, Array[UInt64]] = Map([])
  for i in 0..<row_count.to_int() {
    let tag = fourcc(raw, i * 12)
    let item = u64(raw, i * 12 + 4, false)
    match rows.get(tag) {
      Some(existing) => existing.push(item)
      None => rows[tag] = [item]
    }
  }
  {
    riff: u64(base, 0, false),
    data_bytes: u64(base, 8, false),
    samples: u64(base, 16, false),
    rows,
    used: Map([]),
    used_data: false,
  }
}

///|
fn actual_size(
  raw : UInt32,
  tag : String,
  table : SizeTable?,
) -> UInt64 raise WaveError {
  if raw != 0xffffffffU {
    return raw.to_uint64()
  }
  guard table is Some(t) else {
    raise InvalidWave("sentinel size outside RF64/BW64")
  }
  if tag == "data" && !t.used_data {
    t.used_data = true
    return t.data_bytes
  }
  guard t.rows.get(tag) is Some(rows) else {
    raise InvalidWave("chunk missing from ds64")
  }
  let idx = t.used.get(tag).unwrap_or(0)
  guard idx < rows.length() else {
    raise InvalidWave("insufficient ds64 entries")
  }
  t.used[tag] = idx + 1
  rows[idx]
}

///|
fn parse_fmt(p : Bytes, be : Bool) -> WaveFormat raise WaveError {
  guard p.length() >= 16 else { raise InvalidWave("truncated fmt fields") }
  let tag = u16(p, 0, be)
  let channels = u16(p, 2, be)
  let sample_rate = u32(p, 4, be).to_uint64()
  let byte_rate = u32(p, 8, be).to_uint64()
  let block_align = u16(p, 12, be)
  let container_bits = u16(p, 14, be)
  guard channels > 0 && sample_rate > 0UL && sample_rate <= 2147483647UL else {
    raise InvalidWave("invalid channels or sample rate")
  }
  let extensible = tag == 65534
  let (codec, valid_bits, channel_mask) = if extensible {
    guard p.length() >= 40 && u16(p, 16, be) >= 22 else {
      raise InvalidWave("truncated extensible format")
    }
    // The GUID's first three fields use the container byte order.
    guard u16(p, 28, be) == 0 &&
      u16(p, 30, be) == 16 &&
      p[32:40] == b"\x80\x00\x00\xaa\x00\x38\x9b\x71"[:] else {
      raise UnsupportedWave("non-PCM/IEEE subformat GUID")
    }
    (u32(p, 24, be).reinterpret_as_int(), u16(p, 18, be), u32(p, 20, be))
  } else {
    (tag, container_bits, 0U)
  }
  let encoding = match codec {
    1 => IntegerPCM
    3 => IEEEFloat
    _ => raise UnsupportedWave("encoded audio needs an external decoder")
  }
  guard valid_bits >= 1 && valid_bits <= container_bits else {
    raise InvalidWave("invalid validBits")
  }
  if encoding == IntegerPCM {
    guard container_bits == 8 ||
      container_bits == 16 ||
      container_bits == 24 ||
      container_bits == 32 else {
      raise UnsupportedWave("integer PCM requires 8/16/24/32-bit containers")
    }
  } else {
    guard (container_bits == 32 || container_bits == 64) &&
      valid_bits == container_bits else {
      raise UnsupportedWave("IEEE samples must be binary32 or binary64")
    }
  }
  guard channels * (container_bits / 8) == block_align &&
    byte_rate == sample_rate * block_align.to_uint64() else {
    raise InvalidWave("blockAlign or average byte rate contradicts fmt")
  }
  guard channel_mask == 0U || channel_mask.popcnt() == channels else {
    raise InvalidWave("speaker mask and channel count disagree")
  }
  {
    channels,
    sample_rate: sample_rate.to_int(),
    container_bits,
    valid_bits,
    block_align,
    channel_mask,
    encoding,
    extensible,
  }
}

///|
/// Parse an immutable memory buffer. Its audio payload is not converted until
/// a channel or frame range is requested.
pub fn open_wave(data : Bytes) -> Wave raise WaveError {
  open_source(data.length().to_uint64(), (offset, count) => {
    if offset > data.length().to_uint64() ||
      count < 0 ||
      count.to_uint64() > data.length().to_uint64() - offset {
      None
    } else {
      Some(slice_bytes(data, offset.to_int(), count))
    }
  })
}

///|
/// Index a seekable source using byte ranges. Offsets/sizes remain unsigned
/// 64-bit, so chunks above 4 GiB can be skipped without allocation. A callback
/// must return exactly count bytes, or None if the read cannot be satisfied.
pub fn open_source(
  size : UInt64,
  read_at : (UInt64, Int32) -> Bytes?,
) -> Wave raise WaveError {
  let root = get_exact(size, read_at, 0UL, 12)
  let kind = match fourcc(root, 0) {
    "RIFF" => Riff
    "RIFX" => Rifx
    "RF64" => Rf64
    "BW64" => Bw64
    _ => raise InvalidWave("missing RIFF/RIFX/RF64/BW64 signature")
  }
  guard fourcc(root, 8) == "WAVE" else {
    raise InvalidWave("container form is not WAVE")
  }
  let be = kind == Rifx
  let extended = kind == Rf64 || kind == Bw64
  let size32 = u32(root, 4, be)
  let table = if extended { Some(read_ds64(size, read_at)) } else { None }
  let declared = match table {
    Some(t) => if size32 == 0xffffffffU { t.riff } else { size32.to_uint64() }
    None => size32.to_uint64()
  }
  guard declared >= 4UL && declared <= size - 8UL else {
    raise InvalidWave("invalid RIFF form length")
  }
  let end = 8UL + declared
  let mut pos = 12UL
  let spans = []
  let mut format : WaveFormat? = None
  let mut audio : ChunkRef? = None
  let mut fact : UInt32? = None
  while pos < end {
    guard end - pos >= 8UL && spans.length() < 65536 else {
      raise InvalidWave("truncated header or excessive chunk count")
    }
    let h = get_exact(size, read_at, pos, 8)
    let tag = fourcc(h, 0)
    let raw = u32(h, 4, be)
    let length = actual_size(raw, tag, table)
    let offset = pos + 8UL
    guard length <= end - offset else {
      raise InvalidWave("chunk extends beyond RIFF end")
    }
    let c : ChunkRef = { id: tag, offset, size: length, }
    spans.push(c)
    match tag {
      "fmt " => {
        guard format is None else { raise InvalidWave("multiple fmt chunks") }
        let fmt_len = if length < 40UL { length.to_int() } else { 40 }
        let p = get_exact(size, read_at, offset, fmt_len)
        if length != 16UL {
          guard length >= 18UL && u16(p, 16, be).to_uint64() <= length - 18UL else {
            raise InvalidWave("invalid fmt extension length")
          }
        }
        format = Some(parse_fmt(p, be))
      }
      "data" => {
        guard audio is None else {
          raise UnsupportedWave("multiple data chunks")
        }
        audio = Some(c)
      }
      "fact" => {
        guard length >= 4UL else { raise InvalidWave("short fact") }
        fact = Some(u32(get_exact(size, read_at, offset, 4), 0, be))
      }
      "ds64" =>
        if extended && pos != 12UL {
          raise InvalidWave("misplaced second ds64")
        }
      "LIST" => {
        guard length >= 4UL else { raise InvalidWave("short LIST") }
        if fourcc(get_exact(size, read_at, offset, 4), 0) == "wavl" {
          raise UnsupportedWave("wavl with segmented or held samples")
        }
      }
      _ => ()
    }
    pos = offset + length
    if length % 2UL != 0UL {
      // scipy.io.wavfile and several common writers omit the final data pad.
      if pos == end && tag == "data" {
        break
      }
      guard pos < end else { raise InvalidWave("missing chunk padding") }
      pos += 1UL
    }
  }
  guard format is Some(fmt) && audio is Some(c) else {
    raise InvalidWave("missing fmt or data")
  }
  guard c.size % fmt.block_align.to_uint64() == 0UL else {
    raise InvalidWave("partial interleaved sample frame")
  }
  let n = c.size / fmt.block_align.to_uint64()
  let nframes = checked_length(n, 2147483647, "sample frame count")
  // EBU Tech 3306 section 3.4: a real 32-bit value takes precedence
  // over its ds64 slot. Producers can leave unused ds64 slots stale.
  if kind == Rf64 &&
    fact == Some(0xffffffffU) &&
    table is Some(t) &&
    t.samples != n {
    raise InvalidWave("extended fact sample count disagrees")
  }
  if fact is Some(f) && f != 0U && f != 0xffffffffU && f.to_uint64() != n {
    raise InvalidWave("fact sample count disagrees")
  }
  { reader: read_at, physical_size: size, kind, fmt, spans, audio: c, nframes, }
}

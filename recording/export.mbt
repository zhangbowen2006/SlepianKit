///|
fn Wave::slice_bext(
  self : Wave,
  c : ChunkRef,
  start : Int32,
  count : Int32,
) -> Bytes raise WaveError {
  let original = self.metadata(c)
  guard self.broadcast() is Some(bext) else {
    raise InvalidWave("missing Broadcast Extension")
  }
  guard bext.version <= 2 else {
    raise UnsupportedWave("cannot rewrite unknown bext version")
  }
  let day = self.fmt.sample_rate.to_uint64() * 86400UL
  guard bext.reference < day &&
    start.to_uint64() < day - bext.reference &&
    count.to_uint64() <= day - bext.reference - start.to_uint64() else {
    raise RangeWave(
      "slice crosses BWF midnight; explicit date handling required",
    )
  }
  let ref2 = bext.reference + start.to_uint64()
  let out = @buffer.Buffer()
  out.write_bytesview(original[:338])
  write_u32(out, ref2.to_uint(), self.be())
  write_u32(out, (ref2 >> 32).to_uint(), self.be())
  out.write_bytesview(original[346:348])
  if bext.version >= 1 && (start != 0 || count != self.nframes) {
    // The recording identifier cannot be re-issued for edited material.
    out.write_bytesview(Bytes::make(64, b'\x00'))
  } else {
    out.write_bytesview(original[348:412])
  }
  if bext.version >= 2 && (start != 0 || count != self.nframes) {
    // Whole-program integrated loudness is not valid for an excerpt.
    for _ in 0..<5 {
      write_u16(out, 32767, self.be())
    }
  } else {
    out.write_bytesview(original[412:422])
  }
  out.write_bytesview(original[422:])
  out.to_bytes()
}

///|
fn Wave::write_markers(
  self : Wave,
  dest : @buffer.Buffer,
  start : Int32,
  count : Int32,
) -> Unit raise WaveError {
  let end = start + count
  let points = self.cue_positions().filter(c => start <= c.1 && c.1 < end)
  if points.is_empty() {
    return
  }
  let be = self.be()
  let records = @buffer.Buffer()
  let retained : Map[UInt32, Int32] = Map([])
  write_u32(records, points.length().reinterpret_as_uint(), be)
  for point in points {
    let (id, original) = point
    retained[id] = original
    let frame = (original - start).reinterpret_as_uint()
    write_u32(records, id, be)
    write_u32(records, frame, be)
    records.write_bytesview(b"data")
    write_u32(records, 0U, be)
    write_u32(records, 0U, be)
    write_u32(records, frame, be)
  }
  write_chunk(dest, "cue ", records.to_bytes(), be)
  // Re-encoding a decoded string would corrupt legacy text. Keep repeated
  // notes, original code pages and the ltxt purpose/language/text bytes.
  self.visit_annotations((p, items) => {
    let labels = @buffer.Buffer()
    labels.write_bytesview(b"adtl")
    for item in items {
      let at = item.start
      let id = u32(p, at, be)
      guard retained.get(id) is Some(original) else { continue }
      let stop = at + item.length
      labels.write_bytesview(p[at - 8:at + 4])
      if item.id == "ltxt" {
        let n = u32(p, at + 4, be).to_uint64()
        guard n <= (self.nframes - original).to_uint64() else {
          raise InvalidWave("cue region exceeds recording")
        }
        write_u32(
          labels,
          n.to_int().min(end - original).reinterpret_as_uint(),
          be,
        )
        labels.write_bytesview(p[at + 8:stop])
      } else {
        labels.write_bytesview(p[at + 4:stop])
      }
      if item.length % 2 != 0 {
        labels.write_byte(b'\x00')
      }
    }
    if labels.length() > 4 {
      write_chunk(dest, "LIST", labels.to_bytes(), be)
    }
  })
}

///|
fn Wave::write_loops(
  self : Wave,
  dest : @buffer.Buffer,
  c : ChunkRef,
  start : Int32,
  count : Int32,
) -> Unit raise WaveError {
  let p = self.metadata(c)
  let loops = self
    .loops()
    .filter(loop_info => {
      start <= loop_info.first && loop_info.last < start + count
    })
  let be = self.be()
  let entries = u32(p, 28, be).reinterpret_as_int()
  let aux = u32(p, 32, be).reinterpret_as_int()
  let out = @buffer.Buffer()
  out.write_bytesview(p[:28])
  write_u32(out, loops.length().reinterpret_as_uint(), be)
  write_u32(out, aux.reinterpret_as_uint(), be)
  for loop_info in loops {
    write_u32(out, loop_info.id, be)
    write_u32(out, loop_info.mode, be)
    write_u32(out, (loop_info.first - start).reinterpret_as_uint(), be)
    write_u32(out, (loop_info.last - start).reinterpret_as_uint(), be)
    write_u32(out, loop_info.fraction, be)
    write_u32(out, loop_info.play_count, be)
  }
  let aux_start = 36 + entries * 24
  out.write_bytesview(p[aux_start:aux_start + aux])
  write_chunk(dest, "smpl", out.to_bytes(), be)
}

///|
/// Export a bit-exact slice, retaining the input sample encoding and byte
/// order, the BWF clock, INFO tags, selected cue labels and complete loops.
/// Uninterpreted timeline chunks (e.g. iXML or ADM) are deliberately omitted.
pub fn Wave::slice(
  self : Wave,
  start : Int32,
  count : Int32,
) -> Bytes raise WaveError {
  self.bounds(start, count)
  let audio_size = count.to_uint64() * self.fmt.block_align.to_uint64()
  guard audio_size <= 134217728UL else {
    raise RangeWave("in-memory export exceeds 128 MiB of audio")
  }
  let be = self.be()
  let ext = self.kind == Rf64 || self.kind == Bw64
  let meta = @buffer.Buffer()
  guard self.chunk("fmt ") is Some(fmt) else {
    raise InvalidWave("missing fmt")
  }
  write_chunk(meta, "fmt ", self.metadata(fmt), be)
  if self.chunk("bext") is Some(c) {
    write_chunk(meta, "bext", self.slice_bext(c, start, count), be)
  }
  if self.fmt.encoding == IEEEFloat || self.chunk("fact") is Some(_) {
    let fact = @buffer.Buffer()
    write_u32(fact, count.reinterpret_as_uint(), be)
    write_chunk(meta, "fact", fact.to_bytes(), be)
  }
  for c in self.spans {
    if c.id == "LIST" && fourcc(self.read(c.offset, 4), 0) == "INFO" {
      guard c.size <= 8388608UL && meta.length() <= 33554432 else {
        raise RangeWave("metadata export exceeds limit")
      }
      write_chunk(meta, "LIST", self.metadata(c), be)
    }
  }
  self.write_markers(meta, start, count)
  if self.chunk("smpl") is Some(c) {
    self.write_loops(meta, c, start, count)
  }
  let size = 4UL +
    (if ext { 36UL } else { 0UL }) +
    meta.length().to_uint64() +
    8UL +
    audio_size +
    audio_size % 2UL
  let out = @buffer.Buffer()
  match self.kind {
    Riff => out.write_bytesview(b"RIFF")
    Rifx => out.write_bytesview(b"RIFX")
    Rf64 => out.write_bytesview(b"RF64")
    Bw64 => out.write_bytesview(b"BW64")
  }
  write_u32(out, if ext { 0xffffffffU } else { size.to_uint() }, be)
  out.write_bytesview(b"WAVE")
  if ext {
    let ds = @buffer.Buffer()
    ds.write_uint64_le(size)
    ds.write_uint64_le(audio_size)
    ds.write_uint64_le(if self.kind == Bw64 { 0UL } else { count.to_uint64() })
    ds.write_uint_le(0U)
    write_chunk(out, "ds64", ds.to_bytes(), false)
  }
  out.write_bytesview(meta.to_bytes())
  out.write_bytesview(b"data")
  write_u32(out, if ext { 0xffffffffU } else { audio_size.to_uint() }, be)
  let step = (65536 / self.fmt.block_align).max(1)
  let mut done = 0
  while done < count {
    let n = (count - done).min(step)
    out.write_bytesview(self.block(start + done, n))
    done += n
  }
  if audio_size % 2UL != 0UL {
    out.write_byte(b'\x00')
  }
  out.to_bytes()
}

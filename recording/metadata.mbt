///|
fn loudness_value(p : Bytes, off : Int32, be : Bool) -> Double? {
  let raw = u16(p, off, be)
  if raw == 32767 {
    return None
  }
  let signed = if raw >= 32768 { raw - 65536 } else { raw }
  Some(signed.to_double() / 100.0)
}

///|
pub fn Wave::broadcast(self : Wave) -> Broadcast? raise WaveError {
  guard self.chunk("bext") is Some(c) else { return None }
  let p = self.metadata(c)
  guard p.length() >= 602 else {
    raise InvalidWave("short Broadcast Extension")
  }
  let be = self.be()
  let version = u16(p, 346, be)
  let reference = (u32(p, 342, be).to_uint64() << 32) |
    u32(p, 338, be).to_uint64()
  let umid = if version >= 1 {
    let raw = slice_bytes(p, 348, 64)
    if raw == Bytes::make(64, b'\x00') {
      None
    } else {
      Some(raw)
    }
  } else {
    None
  }
  let loud = i => {
    if version >= 2 {
      loudness_value(p, 412 + 2 * i, be)
    } else {
      None
    }
  }
  Some({
    description: text_field(p, 0, 256),
    originator: text_field(p, 256, 32),
    originator_reference: text_field(p, 288, 32),
    date: text_field(p, 320, 10),
    time: text_field(p, 330, 8),
    reference,
    version,
    umid,
    loudness_value: loud(0),
    loudness_range: loud(1),
    max_true_peak_level: loud(2),
    max_momentary_loudness: loud(3),
    max_short_term_loudness: loud(4),
    coding_history: text_field(p, 602, p.length() - 602),
  })
}

///|
priv struct LocalChunk {
  id : String
  start : Int32
  length : Int32
}

///|
fn list_items(p : Bytes, be : Bool) -> Array[LocalChunk] raise WaveError {
  let result = []
  let mut pos = 4
  while pos < p.length() {
    guard p.length() - pos >= 8 && result.length() < 65536 else {
      raise InvalidWave("broken LIST header")
    }
    let start = pos + 8
    let n = u32(p, pos + 4, be).to_uint64()
    guard n <= (p.length() - start).to_uint64() else {
      raise InvalidWave("LIST item extends outside LIST")
    }
    let length = n.to_int()
    result.push({ id: fourcc(p, pos), start, length, })
    pos = start + length
    if length % 2 != 0 {
      guard pos < p.length() else { raise InvalidWave("missing LIST item pad") }
      pos += 1
    }
  }
  result
}

///|
pub(all) struct InfoTag {
  key : String
  value : String
}

///|
/// Return all INFO fields in file order. Repeated keys are retained.
pub fn Wave::info_tags(self : Wave) -> Array[InfoTag] raise WaveError {
  let tags = []
  for c in self.spans {
    if c.id == "LIST" && fourcc(self.read(c.offset, 4), 0) == "INFO" {
      let p = self.metadata(c)
      for item in list_items(p, self.be()) {
        tags.push({
          key: item.id,
          value: text_field(p, item.start, item.length),
        })
      }
    }
  }
  tags
}

///|
priv struct Annotation {
  mut label : String?
  mut note : String?
  mut length : UInt32?
}

///|
fn Wave::visit_annotations(
  self : Wave,
  visit : (Bytes, Array[LocalChunk]) -> Unit raise WaveError,
) -> Unit raise WaveError {
  let mut bytes = 0UL
  for c in self.spans {
    if c.id != "LIST" || fourcc(self.read(c.offset, 4), 0) != "adtl" {
      continue
    }
    bytes += c.size
    guard bytes <= 33554432UL else {
      raise RangeWave("cue annotations exceed 32 MiB")
    }
    let p = self.metadata(c)
    let items = list_items(p, self.be()).filter(item => {
      item.id == "labl" || item.id == "note" || item.id == "ltxt"
    })
    for item in items {
      guard item.length >= (if item.id == "ltxt" { 20 } else { 4 }) else {
        raise InvalidWave("short cue annotation")
      }
    }
    visit(p, items)
  }
}

///|
fn Wave::annotations(self : Wave) -> Map[UInt32, Annotation] raise WaveError {
  let result : Map[UInt32, Annotation] = Map([])
  self.visit_annotations((p, items) => {
    for item in items {
      let id = u32(p, item.start, self.be())
      let a = match result.get(id) {
        Some(existing) => existing
        None => {
          let initial : Annotation = { label: None, note: None, length: None, }
          result[id] = initial
          initial
        }
      }
      match item.id {
        "labl" => a.label = Some(text_field(p, item.start + 4, item.length - 4))
        "note" => a.note = Some(text_field(p, item.start + 4, item.length - 4))
        _ => a.length = Some(u32(p, item.start + 4, self.be()))
      }
    }
  })
  result
}

///|
fn Wave::cue_positions(self : Wave) -> Array[(UInt32, Int32)] raise WaveError {
  guard self.chunk("cue ") is Some(c) else { return [] }
  let p = self.metadata(c)
  guard p.length() >= 4 else { raise InvalidWave("short cue directory") }
  let count = u32(p, 0, self.be()).to_uint64()
  guard count <= ((p.length() - 4) / 24).to_uint64() else {
    raise InvalidWave("truncated cue directory")
  }
  let seen : Map[UInt32, Bool] = Map([])
  let result = []
  for i in 0..<count.to_int() {
    let at = 4 + 24 * i
    let id = u32(p, at, self.be())
    guard !seen.contains(id) else { raise InvalidWave("duplicate cue id") }
    seen[id] = true
    guard fourcc(p, at + 8) == "data" &&
      u32(p, at + 12, self.be()) == 0U &&
      u32(p, at + 16, self.be()) == 0U else {
      raise UnsupportedWave(
        "cue references a segmented or compressed recording",
      )
    }
    let pos = u32(p, at + 20, self.be()).to_uint64()
    guard pos <= self.nframes.to_uint64() else {
      raise InvalidWave("cue past recording end")
    }
    result.push((id, pos.to_int()))
  }
  result
}

///|
/// Resolve offsets into a single data chunk. Repeated annotations of the
/// same kind are summarized by the last entry. Slicing preserves all entries.
pub fn Wave::cues(self : Wave) -> Array[CuePoint] raise WaveError {
  let positions = self.cue_positions()
  if positions.is_empty() {
    return []
  }
  let annotations = self.annotations()
  let result = []
  for point in positions {
    let (id, frame) = point
    let a = annotations.get(id)
    let label = match a {
      Some(v) => v.label
      None => None
    }
    let note = match a {
      Some(v) => v.note
      None => None
    }
    let region_frames = match a {
      Some({ length: Some(n), .. }) => {
        guard n.to_uint64() <= (self.nframes - frame).to_uint64() else {
          raise InvalidWave("cue region exceeds recording")
        }
        Some(n.reinterpret_as_int())
      }
      _ => None
    }
    result.push({ id, frame, label, note, region_frames, })
  }
  result
}

///|
pub fn Wave::loops(self : Wave) -> Array[SampleLoop] raise WaveError {
  guard self.chunk("smpl") is Some(c) else { return [] }
  let p = self.metadata(c)
  let be = self.be()
  guard p.length() >= 36 else { raise InvalidWave("short sampler header") }
  let count = u32(p, 28, be).to_uint64()
  let aux = u32(p, 32, be).to_uint64()
  guard count * 24UL + aux <= (p.length() - 36).to_uint64() else {
    raise InvalidWave("invalid sampler record count")
  }
  let result = []
  for i in 0..<count.to_int() {
    let at = 36 + 24 * i
    let first = u32(p, at + 8, be).to_uint64()
    let last = u32(p, at + 12, be).to_uint64()
    guard first <= last && last < self.nframes.to_uint64() else {
      raise InvalidWave("loop outside sample timeline")
    }
    result.push({
      id: u32(p, at, be),
      mode: u32(p, at + 4, be),
      first: first.to_int(),
      last: last.to_int(),
      fraction: u32(p, at + 16, be),
      play_count: u32(p, at + 20, be),
    })
  }
  result
}

///|
pub(all) struct Overlap {
  first_start : Int32
  second_start : Int32
  frame_count : Int32
}

///|
fn iso_date(s : String) -> Bool {
  let raw = @utf8.encode(s)
  guard raw.length() == 10 && raw[4] == b'-' && raw[7] == b'-' else {
    return false
  }
  let mut year = 0
  let mut month = 0
  let mut day = 0
  for i in 0..<10 {
    if i == 4 || i == 7 {
      continue
    }
    let v = raw[i].to_int() - 48
    if v < 0 || v > 9 {
      return false
    }
    if i < 4 {
      year = 10 * year + v
    } else if i < 7 {
      month = 10 * month + v
    } else {
      day = 10 * day + v
    }
  }
  guard year >= 1 && month >= 1 && month <= 12 else { return false }
  let last = match month {
    2 =>
      if year % 400 == 0 || (year % 4 == 0 && year % 100 != 0) {
        29
      } else {
        28
      }
    4 | 6 | 9 | 11 => 30
    _ => 31
  }
  day >= 1 && day <= last
}

///|
/// Map two acquisitions to a common sample timeline by the BWF reference.
/// Caller must establish that the instrument clocks are synchronized. Dates
/// must agree, and neither interval may span midnight.
pub fn align_broadcast(first : Wave, second : Wave) -> Overlap? raise WaveError {
  guard first.fmt.sample_rate == second.fmt.sample_rate else {
    raise RangeWave("sample rates differ")
  }
  guard first.broadcast() is Some(a) && second.broadcast() is Some(b) else {
    raise RangeWave("missing BWF reference")
  }
  guard iso_date(a.date) && a.date == b.date else {
    raise RangeWave("BWF dates disagree or are unavailable")
  }
  let day = 86400UL * first.fmt.sample_rate.to_uint64()
  guard a.reference < day &&
    b.reference < day &&
    first.nframes.to_uint64() <= day - a.reference &&
    second.nframes.to_uint64() <= day - b.reference else {
    raise RangeWave("cannot align across midnight")
  }
  let lo = if a.reference > b.reference { a.reference } else { b.reference }
  let ea = a.reference + first.nframes.to_uint64()
  let eb = b.reference + second.nframes.to_uint64()
  let hi = if ea < eb { ea } else { eb }
  if hi <= lo {
    return None
  }
  Some({
    first_start: (lo - a.reference).to_int(),
    second_start: (lo - b.reference).to_int(),
    frame_count: (hi - lo).to_int(),
  })
}

///|
fn make_samples(
  channels : Array[Array[Double]],
  encoding : Encoding,
  bits : Int32,
  kind : Container,
  valid_bits~ : Int32? = None,
) -> Bytes raise WaveError {
  let sink = @buffer.Buffer()
  let count = channels[0].length()
  let w = begin_writer(
    channels.length(),
    44100,
    encoding,
    bits,
    count,
    x => {
      sink.write_bytesview(x)
      true
    },
    valid_bits~,
    container=kind,
  )
  w.append(channels)
  ignore(w.finish())
  sink.to_bytes()
}

///|
test "normalized integer samples and IEEE samples on all byte orders" {
  for k in [Riff, Rifx, Rf64, Bw64] {
    for bits in [8, 16, 24, 32] {
      let samples = [-1.0, 0.0, 0.25, 0.5, -0.25]
      let data = make_samples([samples], IntegerPCM, bits, k)
      let w = open_wave(data)
      assert_true(w.container() == k)
      assert_true(
        w.format().container_bits == bits && w.format().sample_rate == 44100,
      )
      assert_true(w.read_channel(0, 0, 5) == samples)
      assert_true(
        open_wave(w.slice(1, 3)).read_channel(0, 0, 3) == [0.0, 0.25, 0.5],
      )
    }
    for bits in [32, 64] {
      let x = [-1.5, 4.25, -0.125, 0.0]
      let w = open_wave(make_samples([x], IEEEFloat, bits, k))
      assert_true(w.read_channel(0, 0, 4) == x)
    }
  }
}

///|
test "valid bits left-justified and speaker-rank mapping" {
  let source = @buffer.Buffer()
  let w = begin_writer(
    3,
    48000,
    IntegerPCM,
    24,
    1,
    x => {
      source.write_bytesview(x)
      true
    },
    valid_bits=Some(20),
    channel_mask=0x23U,
  )
  w.append([[0.5], [-1.0], [1.0 / 524288.0]])
  ignore(w.finish())
  let rec = open_wave(source.to_bytes())
  let f = rec.format()
  assert_true(
    f.valid_bits == 20 &&
    f.channel_for_speaker(32U) == Some(2) &&
    f.channel_for_speaker(4U) == None,
  )
  assert_true(
    rec.read_channels([2, 1, 0, 2], 0, 1) ==
    [[1.0 / 524288.0], [-1.0], [0.5], [1.0 / 524288.0]],
  )
  let raw = rec.block(0, 1)
  assert_true(raw == b"\x00\x00\x40\x00\x00\x80\x10\x00\x00")
}

///|
test "sink failure state and transactional input validation" {
  let sink = @buffer.Buffer()
  let writer = begin_writer(
    1,
    8,
    IntegerPCM,
    8,
    3,
    x => {
      sink.write_bytesview(x)
      true
    },
    clip=Saturate,
  )
  let too_long = try {
    writer.append([[0.0, 0.0, 0.0, 0.0]])
    false
  } catch {
    _ => true
  }
  assert_true(too_long && writer.received == 0)
  writer.append([[-2.0, 0.0, 2.0]])
  assert_true(writer.finish() == 2L)
  assert_true(
    open_wave(sink.to_bytes()).read_channel(0, 0, 3) ==
    [-1.0, 0.0, 127.0 / 128.0],
  )
  assert_true(
    try {
      ignore(writer.finish())
      false
    } catch {
      _ => true
    },
  )
  let accepted : Ref[Int32] = Ref(0)
  let bad = begin_writer(1, 8000, IntegerPCM, 16, 1, _ => {
    accepted.val += 1
    accepted.val == 1
  })
  assert_true(
    try {
      bad.append([[0.05]])
      false
    } catch {
      _ => true
    },
  )
  assert_true(
    try {
      bad.append([[0.05]])
      false
    } catch {
      _ => true
    },
  )
  assert_true(accepted.val == 2)
}

///|
test "physical calibration, stats and frame windows at irregular delivery boundary" {
  let x = [-1.0, -0.5, 0.0, 0.5, 0.75]
  let w = open_wave(make_samples([x], IntegerPCM, 16, Riff))
  let c = calibration_from_points(-1.0, 2.0, 1.0, -2.0, "m/s²")
  assert_true(w.read_calibrated(0, 1, 3, c) == [1.0, 0.0, -1.0])
  let stats = w.channel_stats(0, 0, 5)
  assert_true(
    stats.minimum == -1.0 &&
    stats.maximum == 0.75 &&
    stats.full_scale_samples == 1,
  )
  assert_true((stats.mean + 0.05).abs() < 1.0e-15)
  let views = w.windows([0], 0, 5, 3, 2, partial=true)
  guard views.next() is Some(a) &&
    views.next() is Some(b) &&
    views.next() is Some(c) else {
    fail("expected overlapping windows")
  }
  assert_true(a.start == 0 && a.channels[0] == [-1.0, -0.5, 0.0])
  assert_true(b.start == 2 && b.channels[0] == [0.0, 0.5, 0.75])
  assert_true(
    c.start == 4 &&
    c.valid_frames == 1 &&
    c.channels[0] == [0.75] &&
    views.next() is None,
  )
}

///|
test "RF64 large-offset callback skips a 4 GiB chunk without allocating it" {
  let size_of_junk = 4294967302UL
  let fmt_data = writer_format(1, 8, 16, 16, 0U, IntegerPCM, false).0
  let before = @buffer.Buffer()
  let later = @buffer.Buffer()
  write_chunk(later, "fmt ", fmt_data, false)
  later.write_bytesview(b"data")
  later.write_uint_le(0xffffffffU)
  later.write_bytesview(b"\x00\x80\x00\x40")
  let last = later.to_bytes()
  let prefix_size = 12UL + 48UL + 8UL
  let total = prefix_size + size_of_junk + last.length().to_uint64()
  before.write_bytesview(b"RF64")
  before.write_uint_le(0xffffffffU)
  before.write_bytesview(b"WAVEds64")
  before.write_uint_le(40U)
  before.write_uint64_le(total - 8UL)
  before.write_uint64_le(4UL)
  before.write_uint64_le(2UL)
  before.write_uint_le(1U)
  before.write_bytesview(b"JUNK")
  before.write_uint64_le(size_of_junk)
  before.write_bytesview(b"JUNK")
  before.write_uint_le(0xffffffffU)
  let prefix = before.to_bytes()
  let bytes_read = Ref(0)
  let rec = open_source(total, (offset, n) => {
    bytes_read.val += n
    if offset + n.to_uint64() <= prefix_size {
      Some(slice_bytes(prefix, offset.to_int(), n))
    } else if offset >= prefix_size + size_of_junk {
      Some(slice_bytes(last, (offset - prefix_size - size_of_junk).to_int(), n))
    } else {
      None
    }
  })
  assert_true(rec.read_channel(0, 0, 2) == [-1.0, 0.5])
  assert_true(bytes_read.val < 256)
}

///|
test "checked metadata scopes and terminal data padding" {
  let bb = @buffer.Buffer()
  bb.write_bytesview(b"RIFF")
  bb.write_uint_le(41U)
  bb.write_bytesview(b"WAVE")
  write_chunk(
    bb,
    "fmt ",
    writer_format(1, 8, 8, 8, 0U, IntegerPCM, false).0,
    false,
  )
  bb.write_bytesview(b"data")
  bb.write_uint_le(5U)
  bb.write_bytesview(b"\x00\x01\x02\x03\x04")
  let data = bb.to_bytes()
  let w = open_wave(data)
  assert_true(w.frame_count() == 5)
  assert_true(
    try {
      ignore(open_wave(slice_bytes(data, 0, data.length() - 1)))
      false
    } catch {
      _ => true
    },
  )
  assert_true(
    try {
      ignore(w.read_channel(1, 0, 1))
      false
    } catch {
      _ => true
    },
  )
  assert_true(
    try {
      ignore(w.read_channel(0, -1, 1))
      false
    } catch {
      _ => true
    },
  )
  assert_true(
    try {
      ignore(w.channel_stats(0, 0, 0))
      false
    } catch {
      _ => true
    },
  )
  assert_true(
    try {
      ignore(open_source(80UL, (_, _n) => Some(b"x")))
      false
    } catch {
      _ => true
    },
  )
}

///|
test "consume late metadata and align overlapping BWF records" {
  let original = open_wave(
    make_samples([[0.0, 0.25, 0.5, 0.0, -0.5]], IntegerPCM, 16, Riff),
  )
  let bare = original.slice(0, 5)
  let bw = @buffer.Buffer()
  let ext = @buffer.Buffer()
  ext.write_bytesview(Bytes::make(320, b'\x00'))
  ext.write_bytesview(b"2026-04-01")
  ext.write_bytesview(b"01:02:03")
  ext.write_uint_le(888U)
  ext.write_uint_le(0U)
  ext.write_bytesview(Bytes::make(256, b'\x00'))
  let ck = @buffer.Buffer()
  write_chunk(ck, "bext", ext.to_bytes(), false)
  bw.write_bytesview(b"RIFF")
  bw.write_uint_le((bare.length() - 8 + ck.length()).reinterpret_as_uint())
  bw.write_bytesview(bare[8:])
  bw.write_bytesview(ck.to_bytes())
  let parent = open_wave(bw.to_bytes())
  let child = open_wave(parent.slice(2, 3))
  guard align_broadcast(parent, child) is Some(o) else { fail("overlap") }
  assert_true(o.first_start == 2 && o.second_start == 0 && o.frame_count == 3)
  assert_true(child.read_channel(0, 0, 3) == [0.5, 0.0, -0.5])
}

///|
test "BWF excerpts may end at midnight but never contain the next day" {
  let bare = make_samples([[0.0, 0.25, -0.25, 0.5]], IntegerPCM, 16, Riff)
  let day = 44100UL * 86400UL
  let bext = @buffer.Buffer()
  bext.write_bytesview(Bytes::make(320, b'\x00'))
  bext.write_bytesview(b"2026-04-01")
  bext.write_bytesview(b"23:59:59")
  bext.write_uint64_le(day - 3UL)
  bext.write_bytesview(Bytes::make(256, b'\x00'))
  let file = @buffer.Buffer()
  file.write_bytesview(b"RIFF")
  file.write_uint_le((bare.length() + bext.length()).reinterpret_as_uint())
  file.write_bytesview(bare[8:])
  write_chunk(file, "bext", bext.to_bytes(), false)
  let source = open_wave(file.to_bytes())
  guard open_wave(source.slice(1, 2)).broadcast() is Some(b) else {
    fail("missing excerpt time reference")
  }
  assert_true(b.reference == day - 2UL)
  for bounds in [(0, 4), (1, 3), (3, 1)] {
    let rejected = try {
      ignore(source.slice(bounds.0, bounds.1))
      false
    } catch {
      RangeWave(_) => true
      _ => false
    }
    assert_true(rejected)
  }
}

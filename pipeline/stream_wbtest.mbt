///|
fn invalid_request(action : () -> Unit raise StreamError) -> Bool {
  try action() catch {
    InvalidInput(_) => true
    _ => false
  } noraise {
    _ => false
  }
}

///|
fn already_closed(action : () -> Unit raise StreamError) -> Bool {
  try action() catch {
    Closed(_) => true
    _ => false
  } noraise {
    _ => false
  }
}

///|
fn same_bits(
  actual : @mc.SpectralMatrix?,
  reference : @mc.SpectralMatrix,
) -> Unit raise {
  guard actual is Some(matrix) else { fail("no accepted spectrum") }
  assert_eq(matrix.channel_count(), reference.channel_count())
  assert_eq(matrix.bin_count(), reference.bin_count())
  for b in 0..<reference.bin_count() {
    assert_eq(matrix.frequency(b), reference.frequency(b))
    for i in 0..<reference.channel_count() {
      for j in 0..<reference.channel_count() {
        let x = matrix.value(b, i, j)
        let y = reference.value(b, i, j)
        assert_eq(x.real.reinterpret_as_int64(), y.real.reinterpret_as_int64())
        assert_eq(x.imag.reinterpret_as_int64(), y.imag.reinterpret_as_int64())
      }
    }
  }
}

///|
// All values are exactly representable as both Double and normalized PCM16.
fn source_rows(n : Int32) -> Array[Array[Double]] {
  Array::makei(3, channel => {
    Array::makei(n, i => {
      let v = ((channel + 1) * i * i + 3 * i + channel) % 29
      (v - 14).to_double() / 32.0
    })
  })
}

///|
fn encode_test_wave(rows : Array[Array[Double]]) -> Bytes raise {
  let mut bytes = b""
  let writer = @rec.begin_writer(
    rows.length(),
    128,
    IntegerPCM,
    16,
    rows[0].length(),
    part => {
      bytes = bytes + part
      true
    },
    container=Rf64,
  )
  writer.append(rows)
  assert_eq(writer.finish(), 0L)
  bytes
}

///|
test "RF64 subranges, reordered channels and masked gaps exactly match batch segmentation" {
  let raw = source_rows(72)
  let wave = @rec.open_wave(encode_test_wave(raw))
  let rows = [2, 0].map(c => Array::makei(61, i => raw[c][i + 5]))
  let mask = Array::makei(61, i => i != 16 && i != 17 && (i < 27 || i >= 31))
  let batch = @mc.segmented(
    rows,
    128.0,
    @mt.dpss(12, 2.5, 4),
    15,
    5,
    valid=Some(mask),
  )
  assert_true(batch.starts == [0, 35, 40, 45])
  for block in [1, 7, 12, 23, 61] {
    let stream = open_stream(2, 128.0, 12, 5, 15, 2.5, 4, max_block=block)
    for span in [(0, 27), (31, 61)] {
      let (start, stop) = span
      let mut tick = start
      while tick < stop {
        let count = block.min(stop - tick)
        stream.push_wave(
          wave,
          [2, 0],
          5 + tick,
          count,
          tick.to_int64(),
          valid=Some(Array::makei(count, i => mask[tick + i])),
        )
        tick += count
      }
    }
    let result = stream.finish(expected_ticks=Some(61L))
    let report = result.report
    assert_eq(report.rows, 57L)
    assert_eq(report.missing_ticks, 4L)
    assert_eq(report.invalid_rows, 2L)
    assert_eq(report.accepted, 4L)
    assert_eq(report.accepted_start_mod, 120L)
    assert_eq(report.rejected_gap, 3L)
    assert_eq(report.rejected_invalid, 3L)
    assert_eq(report.rejected, 6L)
    assert_eq(report.tail, batch.unused_tail)
    assert_eq(report.peak_buffered, 12)
    assert_eq(report.max_block, block)
    same_bits(result.spectrum, batch.spectrum)
  }
}

///|
test "short or unavailable WAVE reads and invalid selections leave the next tick intact" {
  let bytes = encode_test_wave(source_rows(20))
  let mut mode = 0
  let wave = @rec.open_source(bytes.length().to_uint64(), (offset, count) => {
    if mode == 1 {
      None
    } else {
      let size = if mode == 2 { count - 1 } else { count }
      Some(Bytes::makei(size, i => bytes[offset.to_int() + i]))
    }
  })
  let stream = open_stream(2, 128.0, 8, 4, 8, 2.0, 3, max_block=8)
  stream.push_wave(wave, [0, 1], 0, 4, 0L)
  for fault in [1, 2] {
    mode = fault
    assert_true(invalid_request(() => stream.push_wave(wave, [0, 1], 4, 4, 4L)))
    assert_eq(stream.progress().ticks, 4L)
  }
  mode = 0
  for channels in [[0, 0], [0, 3], [0], [-1, 1]] {
    assert_true(
      invalid_request(() => stream.push_wave(wave, channels, 4, 4, 4L)),
    )
  }
  for bounds in [(-1, 4), (19, 2), (4, 0), (4, 9)] {
    let (offset, count) = bounds
    assert_true(
      invalid_request(() => stream.push_wave(wave, [0, 1], offset, count, 4L)),
    )
  }
  let different = open_stream(2, 64.0, 8, 4, 8, 2.0, 3)
  assert_true(
    invalid_request(() => different.push_wave(wave, [0, 1], 0, 8, 0L)),
  )
  assert_eq(different.progress().rows, 0L)
  stream.push_wave(wave, [0, 1], 4, 4, 4L)
  let result = stream.finish(expected_ticks=Some(8L))
  let original = wave.read_channels([0, 1], 0, 8)
  same_bits(
    result.spectrum,
    @mc.estimate(original, 128.0, @mt.dpss(8, 2.0, 3), 8),
  )
}

///|
test "single timestamp block and arbitrary splits keep the epoch grid and reason precedence" {
  let raw = source_rows(32)
  let good = Array::makei(32, i => {
    i != 5 && i != 7 && i != 12 && i != 15 && i != 25
  })
  let batch = @mc.segmented(
    raw,
    1.0,
    @mt.dpss(8, 2.0, 3),
    8,
    4,
    valid=Some(good),
  )
  assert_true(batch.starts == [16])
  let ticks = Array::makei(31, i => if i < 5 { i } else { i + 1 })
  let times = ticks.map(t => {
    let offset = if t == 7 || t == 12 {
      0.25
    } else if t == 18 {
      0.125
    } else {
      0.0
    }
    1024.0 + t.to_double() + offset
  })
  for block in [1, 3, 8, 19, 31] {
    let stream = open_stream(
      3,
      1.0,
      8,
      4,
      8,
      2.0,
      3,
      epoch=1024.0,
      tolerance=0.125,
      trace_limit=3,
      max_block=block,
    )
    let mut pos = 0
    while pos < times.length() {
      let size = block.min(times.length() - pos)
      let indices = Array::makei(size, i => ticks[pos + i])
      let values = raw.map(col => indices.map(t => col[t]))
      let mask = indices.map(t => t != 7 && t != 15 && t != 25)
      stream.push_timed(
        Array::makei(size, i => times[pos + i]),
        values,
        valid=Some(mask),
      )
      pos += size
    }
    let result = stream.finish()
    same_bits(result.spectrum, batch.spectrum)
    let r = result.report
    assert_eq(r.rows, 31L)
    assert_eq(r.missing_ticks, 1L)
    assert_eq(r.clock_rejected_rows, 2L)
    assert_eq(r.invalid_rows, 3L)
    assert_eq(r.rejected_gap, 2L)
    assert_eq(r.rejected_clock, 2L)
    assert_eq(r.rejected_invalid, 2L)
    assert_eq(r.rejected, 6L)
    assert_eq(r.accepted, 1L)
    assert_eq(r.accepted_start_mod, 16L)
    assert_eq(r.trace.length(), 3)
    assert_eq(r.omitted_issues, 3L)
    assert_true(
      r.trace[0].reason == Gap &&
      r.trace[0].first == 5L &&
      r.trace[0].stop == 6L,
    )
    assert_true(r.trace[1].reason == ClockOffset && r.trace[1].first == 7L)
    assert_true(r.trace[2].reason == InvalidSample && r.trace[2].first == 7L)
    r.trace.clear()
    assert_eq(stream.progress().trace.length(), 3)
  }
}

///|
test "near the clock limit a long gap costs one trace slot and the next full frame is reusable" {
  let first = 281474976710648L
  let stream = open_stream(3, 8.0, 8, 4, 8, 2.0, 3, trace_limit=1)
  stream.gap_until(first)
  assert_true(invalid_request(() => stream.gap_until(first)))
  let rows = source_rows(8)
  stream.push_ticks(first, rows)
  assert_true(invalid_request(() => stream.push_ticks(first + 8L, rows)))
  stream.gap_until(281474976710657L)
  assert_true(invalid_request(() => stream.gap_until(281474976710658L)))
  let result = stream.finish()
  let r = result.report
  assert_eq(r.ticks, 281474976710657L)
  assert_eq(r.missing_ticks, first + 1L)
  assert_eq(r.rejected_gap, first / 4L)
  assert_eq(r.accepted, 1L)
  assert_eq(r.accepted_start_mod, first % 1000000007L)
  assert_eq(r.trace.length(), 1)
  assert_eq(r.trace[0].stop, first)
  assert_eq(r.omitted_issues, 1L)
  assert_eq(r.peak_buffered, 8)
  assert_eq(r.tail, 1)
  same_bits(result.spectrum, @mc.estimate(rows, 8.0, @mt.dpss(8, 2.0, 3), 8))
}

///|
test "invalid blocks are atomic, while an explicitly masked nonfinite sample is an invalid row" {
  let stream = open_stream(2, 1.0, 8, 4, 8, 2.0, 3, max_block=4, trace_limit=0)
  let values = [[1.0, 3.0], [4.0, 6.0]]
  stream.push_ticks(0L, values)
  let bad = 0.0 / 0.0
  for ts in [[2.0, 2.0], [3.0, 2.0], [2.0, 2.1], [1.0, 2.0], [2.0, bad], [2.0]] {
    assert_true(invalid_request(() => stream.push_timed(ts, values)))
  }
  assert_true(invalid_request(() => stream.push_ticks(1L, values)))
  assert_true(invalid_request(() => stream.push_ticks(2L, [[], []])))
  assert_true(invalid_request(() => stream.push_ticks(2L, [[1.0], []])))
  assert_true(invalid_request(() => stream.push_ticks(2L, [[1.0]])))
  let large = Array::make(5, 4.0)
  assert_true(invalid_request(() => stream.push_ticks(2L, [large, large])))
  assert_true(
    invalid_request(() => stream.push_ticks(2L, values, valid=Some([true]))),
  )
  let corrupt = [[9.0, bad], [2.0, 3.0]]
  assert_true(invalid_request(() => stream.push_ticks(20L, corrupt)))
  assert_eq(stream.progress().ticks, 2L)
  stream.push_ticks(2L, corrupt, valid=Some([true, false]))
  stream.push_ticks(4L, [Array::make(4, 1.0), Array::make(4, 2.0)])
  let result = stream.finish()
  assert_true(result.spectrum is None)
  assert_eq(result.report.invalid_rows, 1L)
  assert_eq(result.report.rejected_invalid, 1L)
  assert_eq(result.report.missing_ticks, 0L)
  assert_eq(result.report.omitted_issues, 1L)
  assert_true(result.report.trace.is_empty())
}

///|
test "expected length can be retried, cancellation preserves only completed windows and closes every input" {
  let stream = open_stream(3, 128.0, 8, 4, 8, 2.0, 3)
  let head = source_rows(8)
  stream.push_ticks(0L, head)
  assert_true(
    invalid_request(() => ignore(stream.finish(expected_ticks=Some(9L)))),
  )
  assert_true(
    invalid_request(() => ignore(stream.finish(expected_ticks=Some(7L)))),
  )
  stream.push_ticks(8L, source_rows(3))
  let result = stream.finish(expected_ticks=Some(999L), cancel=true)
  assert_true(result.report.cancelled && stream.progress().cancelled)
  assert_eq(result.report.accepted, 1L)
  assert_eq(result.report.tail, 3)
  same_bits(result.spectrum, @mc.estimate(head, 128.0, @mt.dpss(8, 2.0, 3), 8))
  let wave = @rec.open_wave(encode_test_wave(head))
  assert_true(
    already_closed(() => stream.push_wave(wave, [0, 1, 2], 0, 8, 11L)),
  )
  assert_true(already_closed(() => stream.push_ticks(11L, head)))
  assert_true(already_closed(() => stream.push_timed([1.0], source_rows(1))))
  assert_true(already_closed(() => stream.gap_until(12L)))
  assert_true(already_closed(() => ignore(stream.finish())))
}

///|
test "short captures have no spectrum, whereas a valid zero-power frame has undefined coherence" {
  for size in [0, 7, 8, 9] {
    let stream = open_stream(2, 10.0, 8, 4, 8, 2.0, 3)
    if size != 0 {
      stream.push_ticks(0L, [Array::make(size, 0.0), Array::make(size, 3.0)])
    }
    let result = stream.finish(expected_ticks=Some(size.to_int64()))
    assert_eq(result.report.tail, size % 8)
    assert_true(!result.report.cancelled)
    if size < 8 {
      assert_true(result.spectrum is None)
    } else {
      guard result.spectrum is Some(spectrum) else {
        fail("lost a valid silent frame")
      }
      for bin in 0..<spectrum.bin_count() {
        let pair = spectrum.pair(bin, 0, 1)
        assert_eq(pair.auto_x, 0.0)
        assert_eq(pair.auto_y, 0.0)
        assert_true(pair.coherence is None)
      }
    }
    assert_true(already_closed(() => ignore(stream.finish())))
  }
}

///|
test "oversize matrix, channel payload, trace and ambiguous clocks are refused at construction" {
  assert_true(
    invalid_request(() => ignore(open_stream(32, 128.0, 8, 4, 8192, 2.0, 3))),
  )
  assert_true(
    invalid_request(() => {
      ignore(open_stream(32, 128.0, 8, 4, 8, 2.0, 3, max_block=32769))
    }),
  )
  assert_true(
    invalid_request(() => {
      ignore(open_stream(2, 128.0, 8, 4, 8, 2.0, 3, trace_limit=4097))
    }),
  )
  assert_true(
    invalid_request(() => {
      ignore(open_stream(2, 1.0, 8, 4, 8, 2.0, 3, tolerance=0.5))
    }),
  )
  assert_true(
    invalid_request(() => ignore(open_stream(2, 1.0, 8, 9, 8, 2.0, 3))),
  )
  assert_true(
    invalid_request(() => ignore(open_stream(2, 1.0 / 0.0, 8, 4, 8, 2.0, 3))),
  )
}

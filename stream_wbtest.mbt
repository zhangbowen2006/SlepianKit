///|
test "overlap monitor agrees with batch at every bin across multiple wraps" {
  let xs = Array::makei(39, i => ((i * i + 7 * i) % 13).to_double())
  let m = monitor(9, 4, 64.0, 2.0, 3, 16, Eigen)
  let bank = dpss(9, 2.0, 3)
  let mut frames = 0
  for i in 0..<xs.length() {
    match m.push(xs[i]) {
      None => assert_true(i < 8 || (i - 8) % 4 != 0)
      Some(frame) => {
        assert_true(frame.start == (frames * 4).to_int64())
        let batch = estimate(
          Array::makei(9, j => xs[frames * 4 + j]),
          64.0,
          bank,
          16,
          Eigen,
        )
        assert_true(batch.density == frame.spectrum.density)
        frames += 1
      }
    }
  }
  assert_true(frames == 8)
  assert_true(m.sample_count() == 39L)
}

///|
test "gaps cannot join two disjoint acquisitions" {
  let m = monitor(4, 2, 8.0, 1.0, 2, 4, Equal)
  ignore(m.push(0.0))
  let bad = try {
    ignore(m.push(0.0 / 0.0))
    false
  } catch {
    _ => true
  }
  assert_true(bad)
  assert_true(m.sample_count() == 1L)
  m.reset()
  for i in 0..<3 {
    assert_true(m.push(i.to_double()) is None)
  }
  guard m.push(3.0) is Some(frame) else { fail("missing frame") }
  assert_true(frame.start == 0L)
}

///|
test "bin integration partitions full band and retains endpoint power" {
  let s : Spectrum = {
    frequencies: [0.0, 2.0, 4.0],
    density: [2.0, 3.0, 5.0],
    dof: [1.0, 2.0, 1.0],
    iterations: 0,
    converged: true,
  }
  assert_true(s.band_power(0.0, 4.0) == 20.0)
  assert_true(s.band_power(0.0, 2.0) + s.band_power(2.0, 4.0) == 20.0)
  assert_true(s.band_power(0.5, 1.5) == 0.0)
  assert_true(
    try {
      ignore(s.band_power(-1.0, 4.0))
      false
    } catch {
      _ => true
    },
  )
  assert_true(
    try {
      ignore(monitor(8, 0, 1.0, 2.0, 2, 8, Equal))
      false
    } catch {
      _ => true
    },
  )
}

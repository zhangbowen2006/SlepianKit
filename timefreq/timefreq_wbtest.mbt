///|
test "odd FFT reconstruction after arbitrary positive spectral mask" {
  let p = plan(Hann, 15, 6, 19, 100.0)
  let x = Array::makei(53, i => @math.cos(i.to_double() * 0.7))
  let frames = p.analyze(x, Reflect)
  let narrowed = []
  for f in frames {
    narrowed.push(p.apply_gains(f, Array::make(10, 0.25)))
  }
  let out = p.synthesize(narrowed, x.length())
  for i in 0..<out.length() {
    assert_true((out[i] - x[i] * 0.25).abs() < 1.0e-10)
  }
  assert_true(
    try {
      ignore(p.synthesize(p.analyze(x, Drop), x.length()))
      false
    } catch {
      _ => true
    },
  )
}

///|
test "Welch one rectangular frame retains DC and Nyquist energy" {
  let p = plan(Rectangular, 8, 8, 8, 8.0)
  let x = Array::makei(8, i => if i % 2 == 0 { 3.0 } else { 1.0 })
  let w = p.welch(x, average=Median, detrend=NoDetrend)
  assert_true((w.density[0] - 4.0).abs() < 1.0e-12)
  assert_true((w.density[4] - 1.0).abs() < 1.0e-12)
  assert_true(w.independent_equivalents == 1.0 && w.discarded_tail == 0)
}

///|
test "phase advance and continuous ridge agree for a coherent carrier" {
  let p = plan(Rectangular, 32, 8, 32, 32.0)
  let x = Array::makei(96, i => {
    @math.sin(2.0 * @math.PI * 5.0 * i.to_double() / 32.0)
  })
  let frames = p.analyze(x, Drop)
  let r = p.ridge(frames, 2.0, 9.0, 2, 0.1)
  assert_true(r.bins.iter().all(b => b == 5))
  guard p.instantaneous_hz(frames[0], frames[1], min_magnitude=0.1)[5]
    is Some(v) else {
    fail("missing carrier")
  }
  assert_true((v - 5.0).abs() < 1.0e-12)
}

///|
test "rejects repeated subnormal frequency centers for Welch" {
  assert_true(
    try {
      ignore(plan(Rectangular, 4, 2, 16, 5.0e-323))
      false
    } catch {
      _ => true
    },
  )
  let p = plan(Rectangular, 3, 1, 7, 123.0)
  assert_true(p.frequencies().length() == 4)
}

///|
fn near_mc(a : Double, b : Double, tol : Double) -> Unit raise {
  assert_true((a - b).abs() <= tol * (1.0 + a.abs().max(b.abs())))
}

///|
fn znear(a : Phasor, b : Phasor, tol : Double) -> Unit raise {
  near_mc(a.real, b.real, tol)
  near_mc(a.imag, b.imag, tol)
}

///|
test "conditional covariance drops a common independent reference" {
  // X=A+B, Y=2A+C. Their apparent coherence is solely from reference A.
  let h : Hermitian = {
    size: 3,
    data: [
      z(2.0, 0.0),
      z(2.0, 0.0),
      z(5.0, 0.0),
      z(1.0, 0.0),
      z(2.0, 0.0),
      z(1.0, 0.0),
    ],
  }
  guard h.pair(0, 1).coherence is Some(raw) else { fail("missing coherence") }
  near_mc(raw, 0.4, 1.0e-13)
  let cond = h.partial(0, 1, [2])
  guard cond.coherence is Some(after) else {
    fail("missing residual coherence")
  }
  near_mc(after, 0.0, 1.0e-12)
  near_mc(cond.residual_x, 1.0, 1.0e-12)
  near_mc(cond.residual_y, 1.0, 1.0e-12)
  let r = h.regress(1, [2])
  znear(r.coefficients[0], z(2.0, 0.0), 1.0e-13)
  near_mc(r.multiple_coherence, 0.8, 1.0e-13)
  near_mc(r.residual_power, 1.0, 1.0e-13)
}

///|
test "rank deficient controls reported or explicitly regularized" {
  let h : Hermitian = {
    size: 3,
    data: [
      z(1.0, 0.0),
      z(1.0, 0.0),
      z(1.0, 0.0),
      z(2.0, 0.0),
      z(2.0, 0.0),
      z(4.0, 0.0),
    ],
  }
  let rejected = try {
    ignore(h.regress(2, [0, 1]))
    false
  } catch {
    Singular(_) => true
    _ => false
  }
  assert_true(rejected)
  let r = h.regress(2, [0, 1], ridge=0.1)
  near_mc(r.coefficients[0].real, 2.0 / 2.1, 1.0e-12)
  near_mc(r.residual_power, 4.0 * (0.1 / 2.1) * (0.1 / 2.1), 1.0e-12)
  let degenerate = h.partial(0, 2, [1])
  assert_true(degenerate.coherence is None)
  assert_true(
    try {
      ignore(h.partial(0, 2, [0]))
      false
    } catch {
      Invalid(_) => true
      _ => false
    },
  )
}

///|
test "matrix modes reproduce complex channel shapes and steering orientation" {
  let h : Hermitian = {
    size: 2,
    data: [z(1.0, 0.0), z(0.0, -1.0), z(1.0, 0.0)],
  }
  let expected = [z(1.0, 0.0), z(0.0, -1.0)]
  let m = h.modes(2)
  near_mc(m.values[0], 2.0, 1.0e-12)
  near_mc(m.values[1], 0.0, 1.0e-12)
  near_mc(modal_assurance(m.shapes[0], expected), 1.0, 1.0e-12)
  near_mc(h.weighted_power([z(0.5, 0.0), z(0.0, 0.5)]), 1.0, 1.0e-12)
  near_mc(h.weighted_power([z(0.5, 0.0), z(0.0, -0.5)]), 0.0, 1.0e-12)
  let beam = h.minimum_variance(expected, ridge=0.02)
  near_mc(beam.modeled_power, 1.01, 1.0e-12)
  near_mc(beam.measured_power, 1.0, 1.0e-12)
  znear(
    plus(beam.weights[0], times(beam.weights[1], expected[1])),
    z(1.0, 0.0),
    1.0e-12,
  )
  let adj = h.calibrate([z(2.0, 0.0), z(0.0, 3.0)])
  znear(adj.get(0, 1), z(6.0, 0.0), 1.0e-12)
  znear(adj.get(1, 1), z(9.0, 0.0), 1.0e-12)
}

///|
test "multi-frame accumulation skips marked gaps and snapshots do not alias" {
  let xs = Array::makei(28, i => ((i * i + 3 * i) % 11).to_double())
  let ys = xs.map(x => 2.0 * x)
  let bank = @mt.dpss(8, 2.0, 3)
  let mask = Array::make(28, true)
  mask[9] = false
  let frames = segmented([xs, ys], 80.0, bank, 9, 4, valid=Some(mask))
  assert_eq(frames.starts, [0, 12, 16, 20])
  assert_eq(frames.unused_tail, 0)
  let mean = matrix_average()
  for start in frames.starts {
    let f = [xs, ys].map(a => Array::makei(8, i => a[start + i]))
    mean.push(estimate(f, 80.0, bank, 9))
  }
  let snapshot = mean.snapshot()
  assert_eq(mean.frames(), 4L)
  near_mc(mean.sum_weights(), 4.0, 1.0e-12)
  znear(snapshot.value(2, 0, 1), frames.spectrum.value(2, 0, 1), 1.0e-12)
  let before = snapshot.value(2, 0, 1)
  let flat = estimate([Array::make(8, 0.0), Array::make(8, 0.0)], 80.0, bank, 9)
  mean.push(flat, weight=4.0)
  znear(mean.snapshot().value(2, 0, 1), by(before, 0.5), 1.0e-12)
  znear(snapshot.value(2, 0, 1), before, 0.0)
  mean.clear()
  assert_eq(mean.frames(), 0L)
  assert_true(
    try {
      ignore(mean.snapshot())
      false
    } catch {
      Invalid(_) => true
      _ => false
    },
  )
}

///|
test "group delay fit never unwraps across a spectral hole" {
  let s = allocate(2, 200.0, 40)
  let lag = 0.033
  for b in 0..<s.bins {
    let theta = -2.0 * @math.PI * s.frequency(b) * lag
    s.re[0][b] = 1.0
    s.re[2][b] = 1.0
    if b != 8 {
      s.re[1][b] = @math.cos(theta)
      s.im[1][b] = @math.sin(theta)
    }
  }
  let d = s.delay(0, 1, 0.0, 100.0)
  assert_eq(d.first_bin, 9)
  assert_eq(d.last_bin, 19)
  near_mc(d.seconds, lag, 1.0e-12)
  near_mc(d.rms_phase_residual, 0.0, 1.0e-12)
  let beam = s.beam_power(9, [0.0, lag])
  near_mc(beam, 1.0, 1.0e-12)
  let match_shape = s.track_shape(
    [
      z(1.0, 0.0),
      z(
        @math.cos(-2.0 * @math.PI * 45.0 * lag),
        @math.sin(-2.0 * @math.PI * 45.0 * lag),
      ),
    ],
    9,
    9,
  )
  assert_eq(match_shape.length(), 1)
  near_mc(match_shape[0].assurance, 1.0, 1.0e-12)
}

///|
test "odd-NFFT one-sided density doubles the last non-Nyquist bin" {
  let n = 9
  let x = Array::makei(n, i => {
    @math.cos(2.0 * @math.PI * 4.0 * i.to_double() / 9.0)
  })
  let bank : @mt.Tapers = {
    vectors: [Array::make(n, 1.0 / 3.0)],
    ratios: [1.0],
  }
  let s = estimate([x], 9.0, bank, n, demean=false)
  near_mc(s.value(4, 0, 0).real, 0.5, 1.0e-12)
  near_mc(s.band(0.0, 4.5).powers()[0], 0.5, 1.0e-12)
  near_mc(s.band(0.0, 4.0).powers()[0], 0.0, 1.0e-12)
  assert_true(
    try {
      ignore(s.at(5))
      false
    } catch {
      Invalid(_) => true
      _ => false
    },
  )
}

///|
test "adjacent half-open bands place all 29 Hz power in the right band" {
  let x = Array::makei(100, i => {
    @math.cos(2.0 * @math.PI * 29.0 * i.to_double() / 100.0)
  })
  let bank : @mt.Tapers = { vectors: [Array::make(100, 0.1)], ratios: [1.0], }
  let s = estimate([x], 100.0, bank, 100, demean=false)
  near_mc(s.band(28.0, 29.0).powers()[0], 0.0, 1.0e-12)
  near_mc(s.band(29.0, 30.0).powers()[0], 0.5, 1.0e-12)
  assert_eq(s.frequency(29), 29.0)
}

///|
test "DPSS matrix reduces to two-channel API on the shared FFT domain" {
  let n = 64
  let x = Array::makei(n, i => {
    @math.sin(0.41 * i.to_double()) + 0.2 * (i % 3).to_double()
  })
  let y = Array::makei(n, i => @math.cos(0.35 * i.to_double()) - 0.3 * x[i])
  let bank = @mt.dpss(n, 3.0, 5)
  let scalar = @mt.cross_spectrum(x, y, 200.0, bank, n)
  let m = estimate([x, y], 200.0, bank, n)
  for b in 0..<m.bin_count() {
    let v = m.value(b, 0, 1)
    znear(v, z(scalar.real[b], scalar.imag[b]), 1.0e-12)
    znear(m.value(b, 1, 0), v.conjugate(), 1.0e-12)
  }
}

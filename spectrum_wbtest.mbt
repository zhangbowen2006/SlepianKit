///|
fn spec_near(a : Double, b : Double, tol : Double) -> Unit raise {
  assert_true((a - b).abs() <= tol, msg="expected \{b}, got \{a}")
}

///|
fn spec_rect(n : Int32) -> Tapers {
  { vectors: [Array::make(n, 1.0 / n.to_double().sqrt())], ratios: [1.0], }
}

///|
test "complex FFT matches direct DFT and inverse roundtrip at powers of two" {
  for n in [1, 2, 8, 16, 32] {
    let re = Array::makei(n, i => (i % 5).to_double() - 2.0)
    let im = Array::makei(n, i => (3 * i % 7).to_double() - 4.0)
    let a = re.copy()
    let b = im.copy()
    fft_inplace(a, b, false)
    for j in 0..<n {
      let mut real = 0.0
      let mut imag = 0.0
      for t in 0..<n {
        let phase = -2.0 * @math.PI * (j * t).to_double() / n.to_double()
        let c = @math.cos(phase)
        let s = @math.sin(phase)
        real += re[t] * c - im[t] * s
        imag += re[t] * s + im[t] * c
      }
      spec_near(a[j], real, 1.0e-11)
      spec_near(b[j], imag, 1.0e-11)
    }
    fft_inplace(a, b, true)
    for t in 0..<n {
      spec_near(a[t], re[t], 1.0e-12)
      spec_near(b[t], im[t], 1.0e-12)
    }
  }
}

///|
test "one-sided sinusoid calibration and DC Nyquist treatment" {
  let n = 32
  let x = Array::makei(n, t => {
    2.0 * @math.cos(2.0 * @math.PI * (3 * t).to_double() / 32.0)
  })
  let s = estimate(x, 64.0, spec_rect(n), n, Equal)
  spec_near(s.frequencies[3], 6.0, 0.0)
  spec_near(s.density[3], 1.0, 1.0e-12)
  spec_near(s.density[0], 0.0, 1.0e-20)
  spec_near(s.dof[0], 1.0, 0.0)
  spec_near(s.dof[3], 2.0, 0.0)
  spec_near(s.dof[16], 1.0, 0.0)
  let alternator = Array::makei(n, t => if t % 2 == 0 { 1.0 } else { -1.0 })
  let ny = estimate(alternator, 64.0, spec_rect(n), n, Equal)
  spec_near(ny.density[16], 0.5, 1.0e-12)
  let dc = estimate(
    Array::make(n, 1.0),
    64.0,
    spec_rect(n),
    n,
    Equal,
    demean=false,
  )
  spec_near(dc.density[0], 0.5, 1.0e-12)
}

///|
test "zero padding preserves integrated power for real odd-length record" {
  let x = [0.5, -1.5, 0.0, 1.25, -0.75, 2.0, -3.0]
  for nfft in [8, 32, 256] {
    let s = estimate(x, 1000.0, spec_rect(7), nfft, Equal, demean=false)
    let mut power = 0.0
    for v in s.density {
      power += v * 1000.0 / nfft.to_double()
    }
    let mut ss = 0.0
    for v in x {
      ss += v * v
    }
    spec_near(power, ss / 7.0, 1.0e-12)
  }
}

///|
test "eigen and adaptive scalar fixed point and effective DOF" {
  let tapers : Tapers = {
    vectors: [[1.0, 0.0, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0]],
    ratios: [0.9375, 0.5, 0.25],
  }
  // Impulse tapers make all bins share eigenspectra [1,16,4]. The independent
  // scalar fixed point uses variance 30/4 (reference evaluated in binary64).
  let samples = [1.0, 4.0, 2.0, -3.0]
  let e = estimate(samples, 1.0, tapers, 4, Eigen, demean=false)
  spec_near(e.density[0], (0.9375 + 8.0 + 1.0) / 1.6875, 1.0e-12)
  assert_eq(e.iterations, 0)
  let a = estimate(
    samples,
    1.0,
    tapers,
    4,
    Adaptive,
    demean=false,
    tolerance=1.0e-13,
  )
  assert_true(a.converged)
  assert_true(a.iterations > 1)
  spec_near(a.density[0], 4.779516834366371, 1.0e-12)
  spec_near(a.density[1], 2.0 * a.density[0], 1.0e-12)
  spec_near(a.dof[0], 1.9400096373924998, 1.0e-12)
  spec_near(a.dof[1], 2.0 * a.dof[0], 1.0e-12)
  let unfinished = estimate(
    samples,
    1.0,
    tapers,
    4,
    Adaptive,
    demean=false,
    max_iter=1,
  )
  assert_false(unfinished.converged)
  assert_eq(unfinished.iterations, 1)
}

///|
test "demeaning a constant is exactly zero even at extreme amplitudes" {
  for value in [0.0, 1.0e-310, 7.25, 1.0e300] {
    let a = estimate(Array::make(9, value), 3.0, spec_rect(9), 16, Adaptive)
    assert_true(a.converged)
    for v in a.density {
      assert_eq(v, 0.0)
    }
    for v in a.dof {
      assert_true(v >= 1.0 && v <= 2.0)
    }
  }
}

///|
test "density scaling avoids intermediate overflow and underflow" {
  let n = 4
  let huge = estimate(
    Array::make(n, 1.0e160),
    1.0e100,
    spec_rect(n),
    n,
    Equal,
    demean=false,
  )
  spec_near(huge.density[0] / 4.0e220, 1.0, 1.0e-12)
  let tiny = estimate(
    Array::make(n, 1.0e-160),
    1.0e-100,
    spec_rect(n),
    n,
    Equal,
    demean=false,
  )
  spec_near(tiny.density[0] / 4.0e-220, 1.0, 1.0e-12)
  let overflows = try {
    ignore(
      estimate(
        Array::make(n, 1.0e300),
        1.0,
        spec_rect(n),
        n,
        Equal,
        demean=false,
      ),
    )
    false
  } catch {
    Numerical(_) => true
    _ => false
  }
  assert_true(overflows)
}

///|
test "invalid samples rates grids and manually constructed tapers are rejected" {
  let r = spec_rect(4)
  let x = [1.0, 2.0, 3.0, 4.0]
  fn rejects(
    x : Array[Double],
    fs : Double,
    tapers : Tapers,
    nfft : Int32,
  ) -> Bool {
    try {
      ignore(estimate(x, fs, tapers, nfft, Equal))
      false
    } catch {
      Invalid(_) => true
      _ => false
    }
  }
  assert_true(rejects([1.0, 2.0, 3.0, 0.0 / 0.0], 1.0, r, 4))
  assert_true(rejects(x, 0.0, r, 4))
  assert_true(rejects(x, 1.0 / 0.0, r, 4))
  assert_true(rejects(x, 1.0, r, 6))
  assert_true(rejects(x, 1.0, r, 2))
  assert_true(rejects(x, 1.0, r, 131072))
  assert_true(
    rejects(
      x,
      1.0,
      { vectors: [r.vectors[0], r.vectors[0]], ratios: [1.0, 1.0], },
      4,
    ),
  )
  assert_true(
    rejects(x, 1.0, { vectors: [[1.0, 1.0, 1.0, 1.0]], ratios: [0.5], }, 4),
  )
  assert_true(rejects(x, 1.0, { vectors: r.vectors, ratios: [1.01], }, 4))
  assert_true(rejects(x, 1.0, { vectors: r.vectors, ratios: [0.0], }, 4))
}

///|
test "subnormal bin spacing must define distinct, equally spaced centers" {
  let u = 1L.reinterpret_as_double()
  let x = [0.0, 0.0, 0.0, 0.0]
  let bank = dpss(4, 1.0, 2)
  let bad = 10.0 * u
  let a = Ok(estimate(x, bad, bank, 16, Equal)) catch { e => Err(e) }
  let b = Ok(cross_spectrum(x, x, bad, bank, 16)) catch { e => Err(e) }
  let c = Ok(monitor(4, 1, bad, 1.0, 2, 16, Equal)) catch { e => Err(e) }
  assert_true(
    a is Err(Invalid(_)) && b is Err(Invalid(_)) && c is Err(Invalid(_)),
  )
  // Exactly representable subnormal spacing remains supported.
  let s = estimate(x, 16.0 * u, bank, 16, Equal)
  for i in 0..<s.frequencies.length() {
    assert_eq(s.frequencies[i], i.to_double() * u)
  }
  assert_eq(s.band_power(0.0, 8.0 * u), 0.0)
}

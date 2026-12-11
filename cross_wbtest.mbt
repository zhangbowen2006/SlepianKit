///|
test "complex spectrum and coherence match scipy.signal.csd across all bins" {
  let x = [1.0, -2.0, 0.0, 5.0, 3.0, -4.0, 2.0, 1.0, -1.5, 2.0, -3.0]
  let y = [3.0, -1.0, 2.0, 1.0, 4.0, -1.0, 1.0, -3.0, 2.0, 5.0, 0.0]
  // Independent SciPy oracle: get h,lambda = windows.dpss(11,2,3,
  // return_ratios=True); call csd(x,y,fs=24,window=h[j],nperseg=11,
  // noverlap=0,nfft=16,detrend='constant',scaling='density') for each j.
  // Combine with np.average(weights=lambda), then form |Pxy|²/(Pxx*Pyy).
  let r = [
    0.008369247112293672, 0.08500534187512426, 0.03136570910655194, 0.08367804152385973,
    0.23690484783961654, 0.42107956395657703, 0.19601709547547252, 0.41872188077201516,
    0.14730281118844746,
  ]
  let i = [
    0.0, -0.029741661662626723, -0.18405966336650417, -0.06793688226109237, -0.03283206554521631,
    -0.04650540205524782, 0.17749780317158245, 0.20703222493684256, 0.0,
  ]
  let c = [
    0.01824019357528706, 0.2228982928241166, 0.2502546592347657, 0.047041746964573576,
    0.15651078046536893, 0.2921517324064998, 0.23751221657895996, 0.46139977177269886,
    0.3193886819728259,
  ]
  let s = cross_spectrum(x, y, 24.0, dpss(11, 2.0, 3), 16)
  for b in 0..<9 {
    spec_near(s.frequencies[b], b.to_double() * 1.5, 0.0)
    spec_near(s.real[b], r[b], 1.0e-11)
    spec_near(s.imag[b], i[b], 1.0e-11)
    guard s.coherence[b] is Some(v) else { fail("missing coherence") }
    spec_near(v, c[b], 1.0e-11)
  }
}

///|
test "swapping channels conjugates cross spectrum and leaves coherence invariant" {
  let t = dpss(16, 2.5, 4)
  let x = Array::makei(16, i => (i % 7).to_double() - 0.75)
  let y = Array::makei(16, i => (i * i % 13).to_double() + 1.0)
  let a = cross_spectrum(x, y, 8.0, t, 32, demean=false)
  let b = cross_spectrum(y, x, 8.0, t, 32, demean=false)
  let same = cross_spectrum(x, x, 8.0, t, 32, demean=false)
  let p = estimate(x, 8.0, t, 32, Eigen, demean=false)
  for k in 0..<a.real.length() {
    spec_near(a.real[k], b.real[k], 1.0e-12)
    spec_near(a.imag[k], -b.imag[k], 1.0e-12)
    guard a.coherence[k] is Some(ac) && b.coherence[k] is Some(bc) else {
      fail("expected coherence")
    }
    spec_near(ac, bc, 1.0e-12)
    spec_near(same.real[k], p.density[k], 1.0e-12)
    spec_near(same.imag[k], 0.0, 1.0e-12)
    guard same.coherence[k] is Some(cc) else {
      fail("expected identical signal coherence")
    }
    spec_near(cc, 1.0, 1.0e-12)
  }
}

///|
test "coherence has no units and is undefined for a constant demeaned channel" {
  let t = dpss(8, 2.0, 3)
  let x = Array::makei(8, i => (i - 2).to_double())
  let y = Array::makei(8, i => (i % 3).to_double())
  let a = cross_spectrum(x, y, 10.0, t, 16)
  let b = cross_spectrum(
    x.map(z => z * 1.0e150),
    y.map(z => z * 1.0e-150),
    10.0,
    t,
    16,
  )
  let z = cross_spectrum(x, Array::make(8, 123.0), 10.0, t, 16)
  for k in 0..<a.real.length() {
    spec_near(a.real[k], b.real[k], 1.0e-12)
    spec_near(a.imag[k], b.imag[k], 1.0e-12)
    guard a.coherence[k] is Some(ac) && b.coherence[k] is Some(bc) else {
      fail("expected coherence")
    }
    spec_near(ac, bc, 1.0e-12)
    assert_true(z.coherence[k] is None)
    assert_eq(z.real[k], 0.0)
    assert_eq(z.imag[k], 0.0)
  }
}

///|
test "cross spectrum rejects trivial one-taper coherence and misaligned records" {
  let x = [1.0, 2.0, 3.0, 4.0]
  let r = spec_rect(4)
  let insufficient = try {
    ignore(cross_spectrum(x, x, 10.0, r, 4))
    false
  } catch {
    Invalid(_) => true
    _ => false
  }
  assert_true(insufficient)
  let t = dpss(4, 1.5, 2)
  let misaligned = try {
    ignore(cross_spectrum(x, [1.0, 2.0], 10.0, t, 4))
    false
  } catch {
    Invalid(_) => true
    _ => false
  }
  assert_true(misaligned)
}

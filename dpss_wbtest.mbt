///|
test "DPSS symmetric coefficients and ratios against SciPy" {
  // scipy.signal.windows.dpss(8, 1.5, 4, sym=True, norm=2, return_ratios=True)
  let bank = dpss(8, 1.5, 4)
  let at0 = [
    0.0898043864679050, 0.2831143776189667, 0.5111023866193088, 0.5905595688524675,
  ]
  let at3 = [
    0.5196883893079555, 0.1769915991624195, -0.2897907343734029, -0.1969128685750501,
  ]
  let ratios = [
    0.9993005492156000, 0.9745656852157323, 0.7445720305147336, 0.2531829428682210,
  ]
  for i in 0..<4 {
    assert_true((bank.vectors[i][0] - at0[i]).abs() < 1.0e-12)
    assert_true((bank.vectors[i][3] - at3[i]).abs() < 1.0e-12)
    assert_true((bank.ratios[i] - ratios[i]).abs() < 1.0e-12)
  }
}

///|
test "DPSS extreme lengths, half-bandwidths, parity and orthogonality" {
  for
    (n, nw, k) in [
      (2, 0.5, 2),
      (3, 0.02, 3),
      (12, 5.9999, 12),
      (75, 0.01, 32),
      (256, 4.0, 12),
      (8192, 3.25, 6),
    ] {
    let bank = dpss(n, nw, k)
    for i in 0..<k {
      let v = bank.vectors[i]
      assert_eq(v.length(), n)
      let parity = if i % 2 == 0 { 1.0 } else { -1.0 }
      for m in 0..<n {
        assert_eq(v[m], parity * v[n - 1 - m])
      }
      if i > 0 {
        assert_true(bank.ratios[i - 1] + 1.0e-10 >= bank.ratios[i])
      }
      for j in 0..<=i {
        let mut dot = 0.0
        for m in 0..<n {
          dot += v[m] * bank.vectors[j][m]
        }
        let wanted = if i == j { 1.0 } else { 0.0 }
        assert_true((dot - wanted).abs() < 1.0e-11)
      }
    }
  }
}

///|
test "every concentration ratio equals the direct bandlimiting Rayleigh quotient" {
  let n = 19
  let w = 1.8 / n.to_double()
  let bank = dpss(n, 1.8, n)
  let mut trace = 0.0
  for j in 0..<n {
    let taper = bank.vectors[j]
    let mut energy = 0.0
    for a in 0..<n {
      let mut filtered = 0.0
      for b in 0..<n {
        let delta = (a - b).to_double()
        let kernel = if a == b {
          2.0 * w
        } else {
          @math.sin(2.0 * @math.PI * w * delta) / (@math.PI * delta)
        }
        filtered += kernel * taper[b]
      }
      assert_true((filtered - bank.ratios[j] * taper[a]).abs() < 1.0e-12)
      energy += taper[a] * filtered
    }
    assert_true((energy - bank.ratios[j]).abs() < 1.0e-12)
    trace += bank.ratios[j]
  }
  assert_true((trace - 3.6).abs() < 1.0e-12)
}

///|
test "DPSS invalid dimensions and nonfinite bandwidth produce a typed error" {
  for
    (n, nw, k) in [
      (1, 0.2, 1),
      (8193, 3.0, 1),
      (10, 0.0, 2),
      (10, 5.0, 1),
      (10, 1.0, 0),
      (4, 1.0, 5),
      (64, 3.0, 33),
      (64, 0.0 / 0.0, 3),
      (64, 1.0 / 0.0, 3),
      (8, 1L.reinterpret_as_double(), 1),
      (8, 8L.reinterpret_as_double(), 1),
    ] {
    let result = Ok(dpss(n, nw, k)) catch { err => Err(err) }
    assert_true(result is Err(Invalid(_)))
  }
}

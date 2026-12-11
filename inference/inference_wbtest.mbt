///|
fn near(x : Double, y : Double, tol : Double) -> Unit raise {
  assert_true(
    finite(x) && (x - y).abs() <= tol * (1.0 + y.abs()),
    msg="numeric mismatch: \{x} vs \{y}",
  )
}

///|
test "distribution tails invert at fractional degrees including small probabilities" {
  near(chi_square_sf(3.841458820694124, 1.0), 0.05, 2.0e-13)
  near(chi_square_isf(0.025, 2.0), 7.3777589082278725, 1.0e-13)
  near(student_critical(0.95, 5.0), 2.570581835636314, 1.0e-11)
  for df in [1.0, 2.5, 12.0, 37.0, 512.0] {
    for p in [1.0e-9, 0.01, 0.5, 0.98] {
      let x = chi_square_isf(p, df)
      near(chi_square_sf(x, df), p, 8.0e-12)
    }
  }
  near(coherence_null_p(0.5, 5), 0.0625, 1.0e-15)
  let tiny = chi_square_ppf(1.0e-12, 1.0)
  assert_true(tiny > 1.0e-24 && tiny < 2.0e-24)
}

///|
test "adjustment preserves order of tied, reordered and empty families" {
  let p = [0.05, 0.001, 0.02, 0.02, 1.0]
  let q = adjust_pvalues(p, BenjaminiHochberg)
  near(q[0], 0.0625, 1.0e-14)
  near(q[1], 0.005, 1.0e-14)
  near(q[2], 0.1 / 3.0, 1.0e-14)
  near(q[2], q[3], 0.0)
  near(q[4], 1.0, 0.0)
  assert_true(adjust_pvalues([], Holm).length() == 0)
  assert_true(
    try {
      ignore(adjust_pvalues([0.1, 1.2], Holm))
      false
    } catch {
      _ => true
    },
  )
}

///|
test "line regression detects an injected bin and synthesizes in the original time coordinate" {
  let n = 128
  let fs = 128.0
  let x = Array::makei(n, t => {
    2.5 * @math.cos(2.0 * @math.PI * 28.0 * t.to_double() / fs + 0.2)
  })
  let bank = @mt.dpss(n, 3.0, 5)
  let st = @mt.eigencoefficients(x, fs, bank, n, demean=false)
  let grid = line_test(st)
  guard grid.at(28) is Some(z) else { fail("tone missing") }
  assert_true(z.p_value < 1.0e-12)
  near(z.peak_amplitude, 2.5, 7.0e-4)
  let lines = grid.select_lines(25.0, 31.0, alpha=1.0e-8)
  assert_eq(lines.length(), 1)
  let reconstructed = synthesize_lines(lines, fs, 5, 10)
  for i in 0..<10 {
    near(reconstructed[i], x[i + 5], 3.0e-3)
  }
}

///|
test "jackknife reports undefined bins and perfectly coherent pairs explicitly" {
  let plan = @mt.EigenPlan::new(@mt.dpss(32, 2.5, 4), 32.0, 64)
  let x = plan.transform(Array::makei(32, i => (i * i % 13).to_double()))
  let z = plan.transform(Array::make(32, 2.0))
  let j = jackknife_psd(z)
  assert_true(j.values[7] is None)
  let null_pair = jackknife_cross(x, z)
  assert_true(null_pair.values[2].coherence is None)
  let same = jackknife_cross(x, x)
  guard same.values[7].coherence is Some(coh) else { fail("missing MSC") }
  near(coh, 1.0, 1.0e-13)
  assert_true(same.values[7].coherence_interval is None)
  let changed = @mt.EigenPlan::new(@mt.dpss(32, 2.6, 4), 32.0, 64).transform(
    Array::make(32, 1.0),
  )
  assert_true(
    try {
      ignore(jackknife_cross(x, changed))
      false
    } catch {
      _ => true
    },
  )
}

///|
test "disjoint off-grid tones estimated jointly with linear baseline" {
  let n = 120
  let fs = 120.0
  let x = Array::makei(n, j => {
    let t = j.to_double() / fs
    0.9 +
    0.12 * (j.to_double() - 59.5) / fs +
    2.0 * @math.cos(2.0 * @math.PI * 12.32 * t) +
    0.8 * @math.sin(2.0 * @math.PI * 21.14 * t)
  })
  let fit = fit_harmonics(x, fs, [12.32, 21.14], baseline=Linear)
  near(fit.offset_at_midpoint, 0.9, 2.0e-13)
  near(fit.slope_per_second, 0.12, 2.0e-12)
  near(fit.harmonics[0].cosine, 2.0, 1.0e-13)
  near(fit.harmonics[1].sine, 0.8, 1.0e-13)
  assert_true(fit.residual_rms < 4.0e-14)
  let refit = refine_harmonics(
    x,
    fs,
    [
      { lower: 11.8, initial: 12.0, upper: 12.6, },
      { lower: 20.8, initial: 21.0, upper: 21.5, },
    ],
    baseline=Linear,
  )
  near(refit.fit.harmonics[0].frequency, 12.32, 1.0e-5)
  near(refit.fit.harmonics[1].frequency, 21.14, 1.0e-5)
  assert_true(refit.fit.residual_rms < refit.initial_rms * 0.001)
  assert_true(refit.converged)
  assert_true(
    try {
      ignore(fit_harmonics(x, fs, [12.0, 12.0]))
      false
    } catch {
      _ => true
    },
  )
}

///|
test "prepared basis snapshots its taper inputs" {
  let bank = @mt.dpss(16, 2.5, 4)
  let plan = @mt.EigenPlan::new(bank, 16.0, 16)
  let x = Array::makei(16, i => (i * i).to_double())
  let v = plan.transform(x)
  bank.vectors[0][1] += 100.0
  bank.ratios[0] = -1.0
  let w = plan.transform(x)
  let (a, b) = v.bin(2)
  let (ar, br) = w.bin(2)
  assert_true(a == ar && b == br)
  assert_true(
    try {
      ignore(plan.transform([]))
      false
    } catch {
      _ => true
    },
  )
}

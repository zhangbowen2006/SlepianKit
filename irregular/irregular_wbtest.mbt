///|
test "removes weighted DC before fitting and refuses a singular trial frequency" {
  let ts = Array::makei(48, i => i.to_double())
  let x = Array::makei(48, i => 1.0e12 + 0.125 * (i % 4).to_double())
  let s = series(ts, x)
  let result = s.scan([0.1, 0.25, 0.5])
  assert_true(result.power[2] is None)
  assert_true(result.best_bin is Some(1))
  let flat = series(ts, Array::make(48, 3.3))
  assert_true(flat.scan([0.2, 0.21]).best_bin is None)
  let ramp = series(ts, ts.map(t => 100.0 + 0.25 * t))
  assert_true(ramp.scan([0.1], baseline=Drift).power[0] is None)
}

///|
test "zero weights omit observations and epoch is explicit" {
  let t = Array::makei(24, i => 1000000.0 + i.to_double())
  let x = Array::makei(24, i => 2.0 + @math.cos(@math.PI * i.to_double() / 4.0))
  let w = Array::makei(24, i => if i % 5 == 1 { 0.0 } else { 1.0 })
  let fit = series(t, x, weights=Some(w)).fit(0.125)
  for i in 0..<24 {
    assert_true((fit.predict(t[i]) - x[i]).abs() < 1.0e-12)
  }
  assert_true(fit.residual_dof == 16)
}

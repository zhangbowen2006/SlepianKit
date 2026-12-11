///|
test "arbitrary complex FFT convention is the negative-exponent DFT" {
  for n in [1, 2, 5, 13, 64, 91] {
    let a = Array::makei(n, i => @math.sin(i.to_double() * 1.7))
    let b = Array::makei(n, i => @math.cos(i.to_double() * 0.2))
    let r = a.copy()
    let v = b.copy()
    fft(r, v)
    for k in 0..<n {
      let mut er = 0.0
      let mut ev = 0.0
      for j in 0..<n {
        let x = -2.0 * @math.PI * (j * k).to_double() / n.to_double()
        er += a[j] * @math.cos(x) - b[j] * @math.sin(x)
        ev += a[j] * @math.sin(x) + b[j] * @math.cos(x)
      }
      assert_true((r[k] - er).abs() < 1.0e-9 && (v[k] - ev).abs() < 1.0e-9)
    }
    fft(r, v, inverse=true)
    for i in 0..<n {
      assert_true(
        (r[i] - a[i]).abs() < 1.0e-10 && (v[i] - b[i]).abs() < 1.0e-10,
      )
    }
  }
}

///|
test "half-spectrum rejects imaginary DC, retains odd last bin" {
  let f = plan(7)
  let x = [2.0, 1.0, 8.0, 3.0, 0.0, -2.0, 1.0]
  let z = f.real_forward(x)
  assert_true(z.imag[3].abs() > 0.1)
  let back = f.real_inverse(z)
  for i in 0..<7 {
    assert_true((back[i] - x[i]).abs() < 1.0e-12)
  }
  z.imag[0] = 1.0
  assert_true(
    try {
      ignore(f.real_inverse(z))
      false
    } catch {
      _ => true
    },
  )
}

///|
pub(all) suberror MatrixError {
  Invalid(String)
  Singular(String)
  Numerical(String)
}

///|
/// Rectangular representation. Cross spectra use conj(X_i) * X_j.
pub(all) struct Phasor {
  real : Double
  imag : Double
}

///|
fn z(r : Double, i : Double) -> Phasor {
  { real: r, imag: i, }
}

///|
fn zero() -> Phasor {
  z(0.0, 0.0)
}

///|
pub fn Phasor::conjugate(self : Phasor) -> Phasor {
  z(self.real, -self.imag)
}

///|
pub fn Phasor::amplitude(self : Phasor) -> Double {
  @math.hypot(self.real, self.imag)
}

///|
pub fn Phasor::phase(self : Phasor) -> Double? {
  if self.real == 0.0 && self.imag == 0.0 {
    None
  } else {
    Some(@math.atan2(self.imag, self.real))
  }
}

///|
fn plus(a : Phasor, b : Phasor) -> Phasor {
  z(a.real + b.real, a.imag + b.imag)
}

///|
fn minus(a : Phasor, b : Phasor) -> Phasor {
  z(a.real - b.real, a.imag - b.imag)
}

///|
fn times(a : Phasor, b : Phasor) -> Phasor {
  z(a.real * b.real - a.imag * b.imag, a.real * b.imag + a.imag * b.real)
}

///|
fn dotterm(a : Phasor, b : Phasor) -> Phasor {
  z(a.real * b.real + a.imag * b.imag, a.real * b.imag - a.imag * b.real)
}

///|
fn by(a : Phasor, s : Double) -> Phasor {
  z(a.real * s, a.imag * s)
}

///|
fn over(a : Phasor, s : Double) -> Phasor {
  z(a.real / s, a.imag / s)
}

///|
fn finite(x : Double) -> Bool {
  !x.is_nan() && !x.is_inf()
}

///|
fn checked(zv : Phasor) -> Phasor raise MatrixError {
  guard finite(zv.real) && finite(zv.imag) else {
    raise Numerical("complex output exceeds binary64 range")
  }
  zv
}

///|
fn quotient(a : Phasor, b : Phasor) -> Phasor? raise MatrixError {
  let sb = b.real.abs().max(b.imag.abs())
  if sb == 0.0 {
    return None
  }
  let sa = a.real.abs().max(a.imag.abs())
  if sa == 0.0 {
    return Some(zero())
  }
  let ea = exponent(sa)
  let eb = exponent(sb)
  let na = z(@math.scalbn(a.real, -ea), @math.scalbn(a.imag, -ea))
  let nb = z(@math.scalbn(b.real, -eb), @math.scalbn(b.imag, -eb))
  let v = over(dotterm(nb, na), nb.real * nb.real + nb.imag * nb.imag)
  Some(checked(z(@math.scalbn(v.real, ea - eb), @math.scalbn(v.imag, ea - eb))))
}

///|
fn exponent(x : Double) -> Int32 {
  if x == 0.0 {
    return 0
  }
  let field = ((x.reinterpret_as_int64() >> 52) & 2047L).to_int()
  if field != 0 {
    field - 1023
  } else {
    exponent(x * 4503599627370496.0) - 52
  }
}

///|
fn index_upper(i : Int32, j : Int32) -> Int32 {
  j * (j + 1) / 2 + i
}

///|
fn check_channel(id : Int32, n : Int32) -> Unit raise MatrixError {
  guard id >= 0 && id < n else { raise Invalid("channel index outside matrix") }
}

///|
fn check_set(
  ids : Array[Int32],
  n : Int32,
  excluded : Array[Int32],
) -> Unit raise MatrixError {
  guard ids.length() <= n else { raise Invalid("too many selected channels") }
  let seen = Array::make(n, false)
  for id in excluded {
    check_channel(id, n)
    guard !seen[id] else { raise Invalid("channels must be distinct") }
    seen[id] = true
  }
  for id in ids {
    check_channel(id, n)
    guard !seen[id] else { raise Invalid("repeated or disallowed channel") }
    seen[id] = true
  }
}

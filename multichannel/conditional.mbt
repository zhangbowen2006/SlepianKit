///|
/// Cholesky of a correlation submatrix. An absolute pivot test makes sense
/// after equilibration to unit diagonal, regardless of the input channels' units.
priv struct Factor {
  lower : Array[Array[Phasor]]
  scales : Array[Double]
  pivots : Array[Double]
}

///|
fn factor_controls(
  h : Hermitian,
  ids : Array[Int32],
  ridge : Double,
  tolerance : Double,
) -> Factor raise MatrixError {
  guard finite(ridge) &&
    ridge >= 0.0 &&
    ridge <= 1.0 &&
    finite(tolerance) &&
    tolerance > 0.0 &&
    tolerance < 1.0 else {
    raise Invalid("require ridge in [0,1] and pivot tolerance in (0,1)")
  }
  let n = ids.length()
  let scales = []
  let pivots = []
  let l = Array::makei(n, _ => Array::make(n, zero()))
  for id in ids {
    let power = get_h(h, id, id).real
    guard power > 0.0 else {
      raise Singular("zero-power reference cannot be scaled")
    }
    scales.push(power.sqrt())
  }
  for i in 0..<n {
    for j in 0..<=i {
      let mut s = if i == j {
        z(1.0 + ridge, 0.0)
      } else {
        guard correlation_entry(h, ids[i], ids[j]) is Some(v) else {
          raise Singular("undefined reference correlation")
        }
        v
      }
      for k in 0..<j {
        s = minus(s, times(l[i][k], l[j][k].conjugate()))
      }
      if i == j {
        guard s.real > tolerance * (1.0 + ridge) else {
          raise Singular(
            "ill-conditioned reference matrix; reduce controls or specify ridge",
          )
        }
        pivots.push(s.real)
        l[i][j] = z(s.real.sqrt(), 0.0)
      } else {
        l[i][j] = checked(over(s, l[j][j].real))
      }
    }
  }
  { lower: l, scales, pivots, }
}

///|
fn forward(f : Factor, b : Array[Phasor]) -> Array[Phasor] raise MatrixError {
  let y = []
  for i in 0..<b.length() {
    let mut sum = b[i]
    for k in 0..<i {
      sum = minus(sum, times(f.lower[i][k], y[k]))
    }
    y.push(checked(over(sum, f.lower[i][i].real)))
  }
  y
}

///|
fn backward(f : Factor, y : Array[Phasor]) -> Array[Phasor] raise MatrixError {
  let n = y.length()
  let a = Array::make(n, zero())
  for ii in 0..<n {
    let i = n - ii - 1
    let mut sum = y[i]
    for k in (i + 1)..<n {
      sum = minus(sum, times(f.lower[k][i].conjugate(), a[k]))
    }
    a[i] = checked(over(sum, f.lower[i][i].real))
  }
  a
}

///|
fn rhs(
  h : Hermitian,
  ids : Array[Int32],
  target : Int32,
) -> Array[Phasor] raise MatrixError {
  let result = []
  for c in ids {
    guard correlation_entry(h, c, target) is Some(q) else {
      raise Singular("target has zero power")
    }
    result.push(q)
  }
  result
}

///|
fn inner(x : Array[Phasor], y : Array[Phasor]) -> Phasor {
  let mut v = zero()
  for i in 0..<x.length() {
    v = plus(v, dotterm(x[i], y[i]))
  }
  v
}

///|
pub(all) struct Regression {
  coefficients : Array[Phasor]
  multiple_coherence : Double
  residual_power : Double
  pivot_ratio : Double
  loading : Double
}

///|
fn pivot_ratio(f : Factor) -> Double {
  if f.pivots.is_empty() {
    return 1.0
  }
  let mut minp = f.pivots[0]
  let mut maxp = minp
  for p in f.pivots {
    minp = minp.min(p)
    maxp = maxp.max(p)
  }
  minp / maxp
}

///|
/// Model the response Y as sum_j a_j X_j. Return coefficients in the user's
/// units and explained variance against the original, unloaded channels.
/// ridge*I is added to the reference *correlation* matrix during fitting.
pub fn Hermitian::regress(
  self : Hermitian,
  response : Int32,
  references : Array[Int32],
  ridge~ : Double = 0.0,
  pivot_tol~ : Double = 1.0e-12,
) -> Regression raise MatrixError {
  guard !references.is_empty() else {
    raise Invalid("regression needs a reference")
  }
  check_set(references, self.size, [response])
  let factor = factor_controls(self, references, ridge, pivot_tol)
  let y = rhs(self, references, response)
  let u = forward(factor, y)
  let a = backward(factor, u)
  let power = get_h(self, response, response).real
  let sy = power.sqrt()
  let coefficients = []
  for i in 0..<a.length() {
    let se = exponent(sy)
    let re = exponent(factor.scales[i])
    let ratio = @math.scalbn(sy, -se) / @math.scalbn(factor.scales[i], -re)
    coefficients.push(
      checked(
        z(
          @math.scalbn(a[i].real * ratio, se - re),
          @math.scalbn(a[i].imag * ratio, se - re),
        ),
      ),
    )
  }
  // y^H A^-1 y is the reduction for augmented references. Remove the
  // ridge penalty to evaluate the same coefficients on noiseless references.
  let explained = inner(u, u).real + ridge * inner(a, a).real
  guard finite(explained) && explained <= 1.0 + 1.0e-8 else {
    raise Numerical("model is not positive semidefinite")
  }
  let g = explained.max(0.0).min(1.0)
  {
    coefficients,
    multiple_coherence: g,
    residual_power: (1.0 - g) * power,
    pivot_ratio: pivot_ratio(factor),
    loading: ridge,
  }
}

///|
pub(all) struct ConditionalPair {
  residual_x : Double
  residual_y : Double
  normalized_cross : Phasor
  coherence : Double?
  phase_radians : Double?
  pivot_ratio : Double
}

///|
/// Remove the shared linear component of control channels by Schur complement.
/// Positive ridge models independent reference noise on their normalized
/// diagonals. Undefined coherence is retained for an exactly explained signal.
pub fn Hermitian::partial(
  self : Hermitian,
  x : Int32,
  y : Int32,
  controls : Array[Int32],
  ridge~ : Double = 0.0,
  pivot_tol~ : Double = 1.0e-12,
) -> ConditionalPair raise MatrixError {
  check_set(controls, self.size, [x, y])
  let factor = factor_controls(self, controls, ridge, pivot_tol)
  let xx = get_h(self, x, x).real
  let yy = get_h(self, y, y).real
  guard xx > 0.0 && yy > 0.0 else {
    raise Singular("zero-power target cannot be conditioned")
  }
  let u = forward(factor, rhs(self, controls, x))
  let v = forward(factor, rhs(self, controls, y))
  let rx = 1.0 - inner(u, u).real
  let ry = 1.0 - inner(v, v).real
  guard rx >= -1.0e-9 && ry >= -1.0e-9 else {
    raise Numerical("negative residual power")
  }
  guard correlation_entry(self, x, y) is Some(xy) else {
    raise Singular("undefined target correlation")
  }
  let residual = minus(xy, inner(u, v))
  let mut coherence = None
  let mut phase = None
  if rx > pivot_tol && ry > pivot_tol {
    let v = over(over(residual, rx.sqrt()), ry.sqrt())
    let c = v.real * v.real + v.imag * v.imag
    guard finite(c) && c <= 1.0 + 1.0e-6 else {
      raise Numerical("conditional Cauchy-Schwarz bound exceeded")
    }
    coherence = Some(c.min(1.0))
    phase = residual.phase()
  }
  {
    residual_x: rx.max(0.0) * xx,
    residual_y: ry.max(0.0) * yy,
    normalized_cross: residual,
    coherence,
    phase_radians: phase,
    pivot_ratio: pivot_ratio(factor),
  }
}

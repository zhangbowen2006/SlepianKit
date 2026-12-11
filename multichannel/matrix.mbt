///|
/// Packed Hermitian matrix for one frequency or one band. Read-only after construction.
pub struct Hermitian {
  priv size : Int32
  priv data : Array[Phasor]
}

///|
pub fn Hermitian::dimension(self : Hermitian) -> Int32 {
  self.size
}

///|
fn get_h(mat : Hermitian, i : Int32, j : Int32) -> Phasor {
  if i <= j {
    mat.data[index_upper(i, j)]
  } else {
    mat.data[index_upper(j, i)].conjugate()
  }
}

///|
pub fn Hermitian::get(
  self : Hermitian,
  i : Int32,
  j : Int32,
) -> Phasor raise MatrixError {
  check_channel(i, self.size)
  check_channel(j, self.size)
  get_h(self, i, j)
}

///|
/// Returns the diagonal (power density for a bin, squared units for a band).
pub fn Hermitian::powers(self : Hermitian) -> Array[Double] {
  Array::makei(self.size, i => get_h(self, i, i).real)
}

///|
/// Preserve user sensor order when selecting a subarray.
pub fn Hermitian::select(
  self : Hermitian,
  ids : Array[Int32],
) -> Hermitian raise MatrixError {
  guard !ids.is_empty() else { raise Invalid("empty selection") }
  check_set(ids, self.size, [])
  let data = []
  for j in 0..<ids.length() {
    for i in 0..<=j {
      data.push(get_h(self, ids[i], ids[j]))
    }
  }
  { size: ids.length(), data, }
}

///|
fn correlation_entry(
  mat : Hermitian,
  i : Int32,
  j : Int32,
) -> Phasor? raise MatrixError {
  let ai = get_h(mat, i, i).real
  let aj = get_h(mat, j, j).real
  if ai <= 0.0 || aj <= 0.0 {
    return None
  }
  if i == j {
    return Some(z(1.0, 0.0))
  }
  let si = ai.sqrt()
  let sj = aj.sqrt()
  // Divide by the larger scale first. For a PSD matrix the intermediate
  // magnitude is bounded by the smaller channel's standard deviation.
  Some(checked(over(over(get_h(mat, i, j), si.max(sj)), si.min(sj))))
}

///|
pub(all) struct PairMeasurement {
  auto_x : Double
  auto_y : Double
  cross : Phasor
  coherence : Double?
  phase_radians : Double?
  h1 : Phasor?
  h2 : Phasor?
}

///|
/// Transfer estimate y/x, H1=Sxy/Sxx and H2=Syy/conj(Sxy). A zero divisor
/// makes that estimate undefined. The squared coherence is dimensionless.
pub fn Hermitian::pair(
  self : Hermitian,
  x : Int32,
  y : Int32,
) -> PairMeasurement raise MatrixError {
  check_channel(x, self.size)
  check_channel(y, self.size)
  let xx = get_h(self, x, x).real
  let yy = get_h(self, y, y).real
  let xy = get_h(self, x, y)
  let c = match correlation_entry(self, x, y) {
    None => None
    Some(v) => Some((v.real * v.real + v.imag * v.imag).min(1.0))
  }
  let h1 = quotient(xy, z(xx, 0.0))
  let h2 = quotient(z(yy, 0.0), xy.conjugate())
  {
    auto_x: xx,
    auto_y: yy,
    cross: xy,
    coherence: c,
    phase_radians: xy.phase(),
    h1,
    h2,
  }
}

///|
pub fn SpectralMatrix::pair(
  self : SpectralMatrix,
  b : Int32,
  x : Int32,
  y : Int32,
) -> PairMeasurement raise MatrixError {
  self.at(b).pair(x, y)
}

///|
/// Combination y = sum_i weights[i]*x_i of channel Fourier coefficients.
/// Power is w^H S w under the Sij=conj(X_i)*X_j convention.
pub fn Hermitian::weighted_power(
  self : Hermitian,
  weights : Array[Phasor],
) -> Double raise MatrixError {
  guard weights.length() == self.size else {
    raise Invalid("one beam weight per channel required")
  }
  let mut max_entry = 0.0
  let mut max_weight = 0.0
  for v in self.data {
    max_entry = max_entry.max(v.real.abs().max(v.imag.abs()))
  }
  for w in weights {
    guard finite(w.real) && finite(w.imag) else {
      raise Invalid("non-finite channel weight")
    }
    max_weight = max_weight.max(w.real.abs().max(w.imag.abs()))
  }
  if max_entry == 0.0 || max_weight == 0.0 {
    return 0.0
  }
  let es = exponent(max_entry)
  let ew = exponent(max_weight)
  let norm = weights.map(v => {
    z(@math.scalbn(v.real, -ew), @math.scalbn(v.imag, -ew))
  })
  let mut power = 0.0
  let mut magnitude = 0.0
  let mut corr = 0.0
  for j in 0..<self.size {
    for i in 0..<=j {
      let h = get_h(self, i, j)
      let a = z(@math.scalbn(h.real, -es), @math.scalbn(h.imag, -es))
      let u = times(dotterm(norm[i], a), norm[j]).real
      let term = if i == j { u } else { 2.0 * u }
      magnitude += term.abs()
      let y = term - corr
      let n = power + y
      corr = n - power - y
      power = n
    }
  }
  guard power >= -1.0e-12 * magnitude else {
    raise Numerical("negative combined channel power")
  }
  let restored = @math.scalbn(power.max(0.0), es + 2 * ew)
  guard finite(restored) else { raise Numerical("combined power overflow") }
  restored
}

///|
/// Transform to engineering units with complex channel gains. A phase response
/// or calibrated polarity may be applied together with sensitivity correction.
pub fn Hermitian::calibrate(
  self : Hermitian,
  gains : Array[Phasor],
) -> Hermitian raise MatrixError {
  guard gains.length() == self.size else {
    raise Invalid("one calibration gain per channel required")
  }
  let exps = []
  let scaled = []
  for g in gains {
    guard finite(g.real) && finite(g.imag) else {
      raise Invalid("non-finite gain")
    }
    let e = exponent(g.real.abs().max(g.imag.abs()))
    exps.push(e)
    scaled.push(z(@math.scalbn(g.real, -e), @math.scalbn(g.imag, -e)))
  }
  let entries = []
  for j in 0..<self.size {
    for i in 0..<=j {
      let s = get_h(self, i, j)
      let e = exponent(s.real.abs().max(s.imag.abs()))
      let sn = z(@math.scalbn(s.real, -e), @math.scalbn(s.imag, -e))
      let y = times(dotterm(scaled[i], scaled[j]), sn)
      let exp = exps[i] + exps[j] + e
      entries.push(
        checked(
          z(
            @math.scalbn(y.real, exp),
            if i == j {
              0.0
            } else {
              @math.scalbn(y.imag, exp)
            },
          ),
        ),
      )
    }
  }
  { size: self.size, data: entries, }
}

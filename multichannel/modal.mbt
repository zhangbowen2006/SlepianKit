///|
pub(all) struct ModeSet {
  values : Array[Double]
  shapes : Array[Array[Phasor]]
  relative_residual : Double
  sweeps : Int32
}

///|
fn rotate_columns(
  v : Array[Array[Phasor]],
  p : Int32,
  q : Int32,
  c : Double,
  su : Phasor,
) -> Unit {
  for row in v {
    let vp = row[p]
    let vq = row[q]
    row[p] = minus(by(vp, c), times(su.conjugate(), vq))
    row[q] = plus(times(su, vp), by(vq, c))
  }
}

///|
fn off_diagonal(a : Array[Array[Phasor]]) -> Double {
  let mut biggest = 0.0
  for q in 1..<a.length() {
    for p in 0..<q {
      biggest = biggest.max(a[p][q].amplitude())
    }
  }
  biggest
}

///|
fn canonical_shape(v : Array[Array[Phasor]], column : Int32) -> Array[Phasor] {
  let n = v.length()
  let mut max_amp = 0.0
  let mut pivot = zero()
  for row in v {
    let a = row[column].amplitude()
    if a > max_amp {
      max_amp = a
      pivot = row[column]
    }
  }
  // S stores conj(X)*X^T. Conjugate its eigenvectors for the physical
  // channel phase convention, then make their dominant component real.
  let align = over(pivot, max_amp)
  Array::makei(n, i => times(v[i][column].conjugate(), align))
}

///|
/// Frequency-domain decomposition of a measured Hermitian matrix. A complex
/// unitary Jacobi sweep solves all modes in one bin; the caller chooses the
/// retained count. Repeated singular/eigenvalues identify a subspace only.
pub fn Hermitian::modes(
  self : Hermitian,
  count : Int32,
  tolerance~ : Double = 1.0e-12,
  max_sweeps~ : Int32 = 64,
) -> ModeSet raise MatrixError {
  let m = self.size
  guard count >= 1 &&
    count <= m &&
    finite(tolerance) &&
    tolerance > 0.0 &&
    tolerance < 0.01 &&
    max_sweeps >= 1 &&
    max_sweeps <= 256 else {
    raise Invalid("invalid eigensolver configuration")
  }
  let mut scale = 0.0
  for i in 0..<m {
    scale = scale.max(get_h(self, i, i).real)
  }
  if scale == 0.0 {
    raise Singular("zero matrix has no identifiable mode")
  }
  let a = Array::makei(m, i => {
    Array::makei(m, j => over(get_h(self, i, j), scale))
  })
  let v = Array::makei(m, i => {
    Array::makei(m, j => z(if i == j { 1.0 } else { 0.0 }, 0.0))
  })
  let mut residual = off_diagonal(a)
  let mut sweeps = 0
  while residual > tolerance && sweeps < max_sweeps {
    for q in 1..<m {
      for p in 0..<q {
        let g = a[p][q]
        let r = g.amplitude()
        if r <= tolerance * 0.25 {
          continue
        }
        let d = a[q][q].real - a[p][p].real
        let tau = d / (2.0 * r)
        let t = (if tau < 0.0 { -1.0 } else { 1.0 }) /
          (tau.abs() + @math.hypot(1.0, tau))
        let c = 1.0 / @math.hypot(1.0, t)
        let su = by(over(g, r), t * c)
        for k in 0..<m {
          if k == p || k == q {
            continue
          }
          let ap = a[k][p]
          let aq = a[k][q]
          let kp = minus(by(ap, c), times(su.conjugate(), aq))
          let kq = plus(times(su, ap), by(aq, c))
          a[k][p] = kp
          a[p][k] = kp.conjugate()
          a[k][q] = kq
          a[q][k] = kq.conjugate()
        }
        a[p][p] = z(a[p][p].real - t * r, 0.0)
        a[q][q] = z(a[q][q].real + t * r, 0.0)
        a[p][q] = zero()
        a[q][p] = zero()
        rotate_columns(v, p, q, c, su)
      }
    }
    sweeps += 1
    residual = off_diagonal(a)
  }
  guard residual <= tolerance else {
    raise Numerical("modal decomposition did not converge")
  }
  let used = Array::make(m, false)
  let values = []
  let shapes = []
  for _ in 0..<count {
    let mut j = -1
    for i in 0..<m {
      if !used[i] && (j < 0 || a[i][i].real > a[j][j].real) {
        j = i
      }
    }
    used[j] = true
    let d = a[j][j].real
    guard d >= -tolerance * m.to_double() else {
      raise Numerical("significantly negative modal power")
    }
    let val = d.max(0.0) * scale
    guard finite(val) else { raise Numerical("modal power overflow") }
    values.push(val)
    shapes.push(canonical_shape(v, j))
  }
  { values, shapes, relative_residual: residual, sweeps, }
}

///|
fn normalized_shape(x : Array[Phasor]) -> Array[Phasor] raise MatrixError {
  let mut scale = 0.0
  for a in x {
    guard finite(a.real) && finite(a.imag) else {
      raise Invalid("non-finite mode shape")
    }
    scale = scale.max(a.real.abs().max(a.imag.abs()))
  }
  guard scale > 0.0 else { raise Invalid("zero-length mode shape") }
  let u = x.map(a => over(a, scale))
  let norm = inner(u, u).real.sqrt()
  u.map(a => over(a, norm))
}

///|
/// Modal assurance criterion, invariant under nonzero complex gain and phase.
pub fn modal_assurance(
  x : Array[Phasor],
  y : Array[Phasor],
) -> Double raise MatrixError {
  guard x.length() == y.length() && !x.is_empty() else {
    raise Invalid("incompatible shapes")
  }
  let a = normalized_shape(x)
  let b = normalized_shape(y)
  let h = inner(a, b)
  (h.real * h.real + h.imag * h.imag).min(1.0)
}

///|
pub(all) struct TrackedMode {
  bin : Int32
  frequency : Double
  mode_index : Int32
  modal_power : Double
  assurance : Double
  shape : Array[Phasor]
}

///|
/// Match a template at each frequency independently to avoid accumulated mode
/// swapping through crossings. Rows below the MAC threshold are omitted.
pub fn SpectralMatrix::track_shape(
  self : SpectralMatrix,
  template : Array[Phasor],
  first : Int32,
  last : Int32,
  candidates~ : Int32 = 2,
  min_mac~ : Double = 0.8,
) -> Array[TrackedMode] raise MatrixError {
  guard first >= 0 &&
    last >= first &&
    last < self.bins &&
    candidates >= 1 &&
    candidates <= self.nchan &&
    template.length() == self.nchan &&
    finite(min_mac) &&
    min_mac >= 0.0 &&
    min_mac <= 1.0 else {
    raise Invalid("invalid tracking range or threshold")
  }
  let base = normalized_shape(template)
  let result = []
  for b in first..<=last {
    let h = self.at(b)
    let mut has_power = false
    for x in h.powers() {
      if x > 0.0 {
        has_power = true
        break
      }
    }
    if !has_power {
      continue
    }
    let modes = h.modes(candidates)
    let mut best = -1
    let mut score = -1.0
    let mut align = zero()
    for j in 0..<candidates {
      if modes.values[j] <= modes.values[0] * 1.0e-13 {
        continue
      }
      let dot = inner(base, modes.shapes[j])
      let mac = (dot.real * dot.real + dot.imag * dot.imag).min(1.0)
      if mac > score {
        score = mac
        best = j
        align = dot
      }
    }
    if best >= 0 && score >= min_mac {
      let length = align.amplitude()
      let rotation = if length == 0.0 {
        z(1.0, 0.0)
      } else {
        over(align.conjugate(), length)
      }
      let shape = modes.shapes[best].map(a => times(a, rotation))
      result.push({
        bin: b,
        frequency: self.frequency(b),
        mode_index: best,
        modal_power: modes.values[best],
        assurance: score,
        shape,
      })
    }
  }
  result
}

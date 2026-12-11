///|
/// Unit-energy symmetric DPSS, highest concentration first. Row k contains
/// the samples of the k-th taper. Ratios are fractions of energy in [-W, W]
/// in cycles per sample, with W = NW / N.
pub(all) struct Tapers {
  vectors : Array[Array[Double]]
  ratios : Array[Double]
}

///|
// Negative infinitesimal is the Sturm convention when an elimination pivot
// vanishes. The entire tridiagonal has already been scaled by 1/N².
fn dpss_pivot(x : Double) -> Double {
  if x.abs() < 1.0e-200 {
    -1.0e-200
  } else {
    x
  }
}

///|
// Inertia of T - xI from the signs of its LDLᵀ pivots.
fn dpss_count(d : Array[Double], e2 : Array[Double], x : Double) -> Int32 {
  let mut p = dpss_pivot(d[0] - x)
  let mut count = if p < 0.0 { 1 } else { 0 }
  for i = 1; i < d.length(); i = i + 1 {
    p = dpss_pivot(d[i] - x - e2[i - 1] / p)
    if p < 0.0 {
      count += 1
    }
  }
  count
}

///|
fn dpss_eigenvalue(
  d : Array[Double],
  e2 : Array[Double],
  index : Int32,
) -> Double {
  // Scaling puts every Gershgorin interval strictly inside [-1,1].
  let mut lo = -1.0
  let mut hi = 1.0
  for step = 0; step < 70; step = step + 1 {
    let mid = lo + 0.5 * (hi - lo)
    if mid == lo || mid == hi {
      break
    }
    if dpss_count(d, e2, mid) > index {
      hi = mid
    } else {
      lo = mid
    }
  }
  lo + (hi - lo) * 0.5
}

///|
// Meet left and right factorizations at a row where the residual of a unit
// trial component is smallest. This avoids amplifying an edge value through
// an entire exponentially small tail and needs no dense eigenvector matrix.
fn dpss_vector(
  d : Array[Double],
  e : Array[Double],
  e2 : Array[Double],
  lambda : Double,
  rank : Int32,
  previous : Array[Array[Double]],
) -> Array[Double] raise MTError {
  let n = d.length()
  let left = Array::make(n, 0.0)
  let right = Array::make(n, 0.0)
  left[0] = dpss_pivot(d[0] - lambda)
  right[n - 1] = dpss_pivot(d[n - 1] - lambda)
  for i = 1; i < n; i = i + 1 {
    left[i] = dpss_pivot(d[i] - lambda - e2[i - 1] / left[i - 1])
    let j = n - 1 - i
    right[j] = dpss_pivot(d[j] - lambda - e2[j] / right[j + 1])
  }
  let mut pivot_row = 0
  let mut smallest = 2.0
  for i = 0; i < n; i = i + 1 {
    let mut residual = d[i] - lambda
    if i > 0 {
      residual -= e2[i - 1] / left[i - 1]
    }
    if i + 1 < n {
      residual -= e2[i] / right[i + 1]
    }
    if residual.abs() < smallest {
      smallest = residual.abs()
      pivot_row = i
    }
  }
  let v = Array::make(n, 0.0)
  v[pivot_row] = 1.0
  for i = pivot_row - 1; i >= 0; i = i - 1 {
    v[i] = -(e[i] / left[i]) * v[i + 1]
  }
  for i = pivot_row + 1; i < n; i = i + 1 {
    v[i] = -(e[i - 1] / right[i]) * v[i - 1]
  }
  let parity = if rank % 2 == 0 { 1.0 } else { -1.0 }
  for i = 0; i < (n + 1) / 2; i = i + 1 {
    let j = n - 1 - i
    let half = (v[i] + parity * v[j]) * 0.5
    v[i] = half
    v[j] = parity * half
  }
  // Modified Gram-Schmidt within this parity class preserves the reflected
  // symmetry exactly and removes the tiny index-to-index numerical leakage.
  for j = rank % 2; j < rank; j = j + 2 {
    let q = previous[j]
    let mut dot = 0.0
    for i = 0; i < n; i = i + 1 {
      dot += v[i] * q[i]
    }
    for i = 0; i < n; i = i + 1 {
      v[i] -= dot * q[i]
    }
  }
  let mut norm_sq = 0.0
  for z in v {
    norm_sq += z * z
  }
  guard norm_sq > 0.0 && !norm_sq.is_inf() else {
    raise Numerical("could not normalize DPSS eigenvector")
  }
  let scale = 1.0 / norm_sq.sqrt()
  for i = 0; i < n; i = i + 1 {
    v[i] *= scale
  }
  let mut orientation = 0.0
  if rank % 2 == 0 {
    for z in v {
      orientation += z
    }
    // The mean of a high-order, very low bandwidth taper can be below
    // machine precision. Choose a reproducible lobe in this degenerate case.
    if orientation.abs() < 1.0e-14 {
      orientation = v[0]
    }
  } else {
    let threshold = (1.0 / n.to_double()).max(1.0e-7)
    for z in v {
      if z * z > threshold {
        orientation = z
        break
      }
    }
    if orientation == 0.0 {
      orientation = v[0]
    }
  }
  if orientation < 0.0 {
    for i = 0; i < n; i = i + 1 {
      v[i] = -v[i]
    }
  }
  let mut max_residual = 0.0
  for i = 0; i < n; i = i + 1 {
    let mut r = (d[i] - lambda) * v[i]
    if i > 0 {
      r += e[i - 1] * v[i - 1]
    }
    if i + 1 < n {
      r += e[i] * v[i + 1]
    }
    max_residual = max_residual.max(r.abs())
  }
  guard max_residual < 1.0e-10 else {
    raise Numerical("DPSS tridiagonal residual exceeded tolerance")
  }
  v
}

///|
// The energy ratio is a quadratic form of the band-limiting sinc operator.
// Vector autocorrelations via a zero-padded FFT avoid forming N² entries.
fn dpss_concentration(
  v : Array[Double],
  kernel : Array[Double],
) -> Double raise MTError {
  let n = v.length()
  let mut size = 1
  while size < 2 * n - 1 {
    size *= 2
  }
  let re = Array::make(size, 0.0)
  let im = Array::make(size, 0.0)
  for i = 0; i < n; i = i + 1 {
    re[i] = v[i]
  }
  fft_inplace(re, im, false)
  for i = 0; i < size; i = i + 1 {
    re[i] = re[i] * re[i] + im[i] * im[i]
    im[i] = 0.0
  }
  fft_inplace(re, im, true)
  let mut sum = 0.0
  let mut correction = 0.0
  for i = 0; i < n; i = i + 1 {
    let term = re[i] * kernel[i] - correction
    let next = sum + term
    correction = next - sum - term
    sum = next
  }
  guard sum >= -1.0e-9 && sum <= 1.0 + 1.0e-9 else {
    raise Numerical("invalid DPSS concentration ratio")
  }
  sum.max(0.0).min(1.0)
}

///|
/// Compute symmetric unit-L2 DPSS for a real record of n samples.
/// The half-bandwidth W is nw/n cycles per sample. Supports 2..8192 samples
/// and 1..min(32,n) tapers, with 0 < nw < n/2. Low-concentration tapers
/// are retained so the caller can choose a cut-off for their application.
/// W must be a normal binary64 number to retain precision in the sinc kernel.
pub fn dpss(n : Int32, nw : Double, k : Int32) -> Tapers raise MTError {
  guard n >= 2 && n <= 8192 else { raise Invalid("DPSS n must be in 2..8192") }
  guard nw > 0.0 && nw < n.to_double() / 2.0 else {
    raise Invalid("require 0 < NW < n/2")
  }
  guard k >= 1 && k <= 32 && k <= n else {
    raise Invalid("require 1 <= k <= min(32,n)")
  }
  let dn = n.to_double()
  let w = nw / dn
  guard w >= 2.2250738585072014e-308 else {
    raise Invalid("NW/n is too small to represent a normal binary64 bandwidth")
  }
  let angle = 2.0 * @math.PI * w
  let cosine = @math.cos(angle)
  let diagonal = Array::makei(n, fn(i) {
    let t = (n - 1 - 2 * i).to_double() / (2.0 * dn)
    t * t * cosine
  })
  let off = Array::makei(n - 1, fn(i) {
    (i + 1).to_double() * (n - i - 1).to_double() / (2.0 * dn * dn)
  })
  let sq = off.map(fn(x) { x * x })
  let kernel = Array::makei(n, fn(i) {
    if i == 0 {
      2.0 * w
    } else {
      2.0 * @math.sin(angle * i.to_double()) / (@math.PI * i.to_double())
    }
  })
  let vectors = []
  let ratios = []
  for rank = 0; rank < k; rank = rank + 1 {
    let lam = dpss_eigenvalue(diagonal, sq, n - rank - 1)
    let v = dpss_vector(diagonal, off, sq, lam, rank, vectors)
    ratios.push(dpss_concentration(v, kernel))
    vectors.push(v)
  }
  { vectors, ratios, }
}

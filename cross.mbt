///|
/// One-sided cross spectral density (input-x units times input-y units / Hz)
/// and magnitude-squared coherence per bin. `None` means one or both tapered
/// auto-spectra at that frequency are zero.
pub(all) struct CrossSpectrum {
  frequencies : Array[Double]
  real : Array[Double]
  imag : Array[Double]
  coherence : Array[Double?]
}

///|
/// Pair equally sampled, co-timed real records using the concentration-weighted
/// mean of conj(X) * Y. A positive time delay in y produces a negative phase
/// in the cross spectrum. At least two positive-weight tapers are needed:
/// single-taper coherence would be identically one at nonzero bins.
pub fn cross_spectrum(
  x : Array[Double],
  y : Array[Double],
  fs : Double,
  tapers : Tapers,
  nfft : Int32,
  demean~ : Bool = true,
) -> CrossSpectrum raise MTError {
  guard x.length() == y.length() else {
    raise Invalid("paired records must have the same length")
  }
  spec_validate_grid(x.length(), nfft, fs)
  spec_validate_tapers(tapers, x.length())
  let mut positive = 0
  let mut top = 0.0
  for r in tapers.ratios {
    if r > 0.0 {
      positive += 1
      top = top.max(r)
    }
  }
  guard positive >= 2 else {
    raise Invalid("coherence needs at least two positive-weight tapers")
  }
  let (u, _, ex) = spec_prepare(x, demean)
  let (v, _, ey) = spec_prepare(y, demean)
  let bins = nfft / 2 + 1
  let real = Array::make(bins, 0.0)
  let imag = Array::make(bins, 0.0)
  let pxx = Array::make(bins, 0.0)
  let pyy = Array::make(bins, 0.0)
  let xr = Array::make(nfft, 0.0)
  let xi = Array::make(nfft, 0.0)
  let yr = Array::make(nfft, 0.0)
  let yi = Array::make(nfft, 0.0)
  let mut total = 0.0
  for a in 0..<tapers.vectors.length() {
    let w = tapers.ratios[a] / top
    if w > 0.0 {
      total += w
      spec_transform(u, tapers.vectors[a], xr, xi)
      spec_transform(v, tapers.vectors[a], yr, yi)
      for b in 0..<bins {
        pxx[b] += w * (xr[b] * xr[b] + xi[b] * xi[b])
        pyy[b] += w * (yr[b] * yr[b] + yi[b] * yi[b])
        real[b] += w * (xr[b] * yr[b] + xi[b] * yi[b])
        imag[b] += w * (xr[b] * yi[b] - xi[b] * yr[b])
      }
    }
  }
  let coherence : Array[Double?] = Array::make(bins, None)
  let frequencies = Array::makei(bins, b => {
    b.to_double() / nfft.to_double() * fs
  })
  let fs_exp = spec_exponent(fs)
  let fs_mantissa = @math.scalbn(fs, -fs_exp)
  for b in 0..<bins {
    // Coherence is dimensionless. Compute it before restoring physical units:
    // large or very small channel units must not change the answer.
    if pxx[b] > 0.0 && pyy[b] > 0.0 {
      let nx = pxx[b].sqrt()
      let ny = pyy[b].sqrt()
      let cr = real[b] / nx / ny
      let ci = imag[b] / nx / ny
      let g = cr * cr + ci * ci
      guard spec_finite(g) else { raise Numerical("non-finite coherence") }
      coherence[b] = Some(g.min(1.0))
    }
    let endpoint = b == 0 || b + 1 == bins
    let factor = (if endpoint { 1.0 } else { 2.0 }) / (total * fs_mantissa)
    real[b] = @math.scalbn(real[b] * factor, ex + ey - fs_exp)
    imag[b] = if endpoint {
      0.0
    } else {
      @math.scalbn(imag[b] * factor, ex + ey - fs_exp)
    }
    guard spec_finite(real[b]) && spec_finite(imag[b]) else {
      raise Numerical("cross spectrum exceeds the finite binary64 range")
    }
  }
  { frequencies, real, imag, coherence, }
}

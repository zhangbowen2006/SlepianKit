///|
/// Prepared unit-energy orthogonal tapers. Its copies cannot be mutated through
/// the input Tapers, so two asynchronous consumers can reuse the same plan.
pub struct EigenPlan {
  priv bank : Tapers
  priv dc_gain : Array[Double]
  n : Int32
  nfft : Int32
  fs : Double
  count : Int32
}

///|
pub fn EigenPlan::new(
  tapers : Tapers,
  fs : Double,
  nfft : Int32,
) -> EigenPlan raise MTError {
  guard tapers.vectors.length() > 0 else { raise Invalid("empty taper bank") }
  let n = tapers.vectors[0].length()
  validate_grid(n, nfft, fs)
  spec_validate_tapers(tapers, n)
  let bank : Tapers = {
    vectors: tapers.vectors.map(v => Array::makei(n, i => v[i])),
    ratios: Array::makei(tapers.ratios.length(), i => tapers.ratios[i]),
  }
  let dc_gain = bank.vectors.map(v => {
    let mut sum = 0.0
    let mut low = 0.0
    for h in v {
      let y = h - low
      let next = sum + y
      low = next - sum - y
      sum = next
    }
    sum
  })
  { n, nfft, fs, bank, dc_gain, count: bank.vectors.length(), }
}

///|
/// Distinct plans are comparable by the full tapers and order. Concentration
/// ratios form part of the basis so a jackknife cannot silently mix weights.
pub fn EigenPlan::same_basis(self : EigenPlan, other : EigenPlan) -> Bool {
  self.n == other.n &&
  self.nfft == other.nfft &&
  self.fs == other.fs &&
  self.bank.ratios == other.bank.ratios &&
  self.bank.vectors == other.bank.vectors
}

///|
pub fn EigenPlan::gains(self : EigenPlan) -> Array[Double] {
  Array::makei(self.count, i => self.dc_gain[i])
}

///|
pub fn EigenPlan::ratios(self : EigenPlan) -> Array[Double] {
  Array::makei(self.count, i => self.bank.ratios[i])
}

///|
/// Complex FFT of x*h, unnormalised, ordered like a real FFT. A coefficient
/// in physical units equals the stored value times 2^scale_exponent. Neither
/// DC, Nyquist nor positive-frequency coefficients have been doubled.
pub struct EigenCoefficients {
  plan : EigenPlan
  scale_exponent : Int32
  demeaned : Bool
  priv re : Array[Array[Double]]
  priv im : Array[Array[Double]]
}

///|
pub fn EigenPlan::transform(
  self : EigenPlan,
  samples : Array[Double],
  demean~ : Bool = true,
) -> EigenCoefficients raise MTError {
  guard samples.length() == self.n else {
    raise Invalid("record length differs from prepared taper length")
  }
  let (u, _, scale_exponent) = spec_prepare(samples, demean)
  let b = self.nfft / 2 + 1
  let re = []
  let im = []
  let scratch_r = Array::make(self.nfft, 0.0)
  let scratch_i = Array::make(self.nfft, 0.0)
  for h in self.bank.vectors {
    spec_transform(u, h, scratch_r, scratch_i)
    re.push(Array::makei(b, i => scratch_r[i]))
    im.push(
      Array::makei(b, i => if i == 0 || i == b - 1 { 0.0 } else { scratch_i[i] }),
    )
  }
  { plan: self, scale_exponent, demeaned: demean, re, im, }
}

///|
pub fn eigencoefficients(
  samples : Array[Double],
  fs : Double,
  tapers : Tapers,
  nfft : Int32,
  demean~ : Bool = true,
) -> EigenCoefficients raise MTError {
  EigenPlan::new(tapers, fs, nfft).transform(samples, demean~)
}

///|
/// Copies one frequency bin in taper order so clients may safely modify it.
pub fn EigenCoefficients::bin(
  self : EigenCoefficients,
  b : Int32,
) -> (Array[Double], Array[Double]) raise MTError {
  guard b >= 0 && b <= self.plan.nfft / 2 else {
    raise Invalid("frequency bin outside real FFT grid")
  }
  (
    Array::makei(self.plan.count, i => self.re[i][b]),
    Array::makei(self.plan.count, i => self.im[i][b]),
  )
}

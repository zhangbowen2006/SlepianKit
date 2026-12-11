///|
pub(all) suberror RateError {
  InvalidRate(String)
  RateOverflow(String)
}

///|
pub(all) enum Edge {
  Silence
  Hold
  Reflect
}

///|
pub struct Converter {
  priv up : Int32
  priv down : Int32
  priv coefficients : Array[Double]
  priv phases : Array[Array[Double]]
  priv radius : Int32
}

///|
fn finite(x : Double) -> Bool {
  !x.is_nan() && !x.is_inf()
}

///|
fn gcd(a : Int32, b : Int32) -> Int32 {
  let mut x = a
  let mut y = b
  while y != 0 {
    let r = x % y
    x = y
    y = r
  }
  x
}

///|
fn i0(x : Double) -> Double {
  let mut sum = 1.0
  let mut term = 1.0
  for i in 1..<=120 {
    let v = x / (2.0 * i.to_double())
    term *= v * v
    let next = sum + term
    if next == sum {
      break
    }
    sum = next
  }
  sum
}

///|
/// Prepare a rational polyphase converter for output_rate/input_rate = up/down.
/// The FIR runs conceptually on the high-rate lattice; only taps of the current
/// residue class are evaluated. No upsampled or zero-inserted record is built.
/// Design matches the odd Kaiser windowed-sinc construction in resample_poly.
pub fn design(
  up : Int32,
  down : Int32,
  lobes~ : Int32 = 10,
  beta~ : Double = 5.0,
) -> Converter raise RateError {
  guard up >= 1 &&
    down >= 1 &&
    lobes >= 2 &&
    lobes <= 128 &&
    finite(beta) &&
    beta >= 0.0 &&
    beta <= 60.0 else {
    raise InvalidRate("invalid rational ratio, support or Kaiser beta")
  }
  let div = gcd(up, down)
  let u = up / div
  let d = down / div
  guard u <= 4096 && d <= 4096 && lobes * u.max(d) <= 262144 else {
    raise InvalidRate(
      "reduced interpolation/decimation ratio or filter too large",
    )
  }
  if u == 1 && d == 1 {
    return prototype(1, 1, [1.0])
  }
  let scale = u.max(d)
  let half = lobes * scale
  let wnorm = i0(beta)
  let h = Array::make(2 * half + 1, 0.0)
  let mut sum = 0.0
  for i in 0..<h.length() {
    let j = i - half
    let z = j.to_double() / half.to_double()
    let t = j.to_double() / scale.to_double()
    let sinc = if j == 0 {
      1.0
    } else {
      @math.sin(@math.PI * t) / (@math.PI * t)
    }
    let w = i0(beta * (1.0 - z * z).max(0.0).sqrt()) / wnorm
    h[i] = sinc * w
    sum += h[i]
  }
  for i in 0..<h.length() {
    h[i] = h[i] / sum
  }
  prototype(u, d, h)
}

///|
/// Supply an odd symmetric low-pass prototype at the upsampled clock. The
/// filter's designed gain is preserved; supplied taps are multiplied by the
/// reduced interpolation factor internally to compensate for zero insertion.
pub fn prototype(
  up : Int32,
  down : Int32,
  taps : Array[Double],
) -> Converter raise RateError {
  guard up > 0 && down > 0 && up <= 4096 && down <= 4096 && gcd(up, down) == 1 else {
    raise InvalidRate("prototype requires a reduced positive ratio <=4096")
  }
  guard taps.length() > 0 && taps.length() % 2 == 1 && taps.length() <= 524289 else {
    raise InvalidRate("prototype needs bounded odd length")
  }
  let h = taps.copy()
  let mut norm = 0.0
  for x in h {
    guard finite(x) else { raise InvalidRate("nonfinite FIR coefficient") }
    norm = norm.max(x.abs())
  }
  guard norm > 0.0 else { raise InvalidRate("zero filter") }
  for i in 0..<h.length() {
    guard (h[i] - taps[h.length() - i - 1]).abs() <= norm * 1.0e-12 else {
      raise InvalidRate("centered prototype must be symmetric")
    }
    h[i] *= up.to_double()
    guard finite(h[i]) else { raise RateOverflow("coefficient gain overflow") }
  }
  let phases = Array::makei(up, p => {
    let a = []
    let mut j = p
    while j < h.length() {
      a.push(h[j])
      j += up
    }
    a
  })
  { up, down, coefficients: h, phases, radius: h.length() / 2, }
}

///|
pub fn Converter::ratio(self : Converter) -> (Int32, Int32) {
  (self.up, self.down)
}

///|
pub fn Converter::input_lookahead(self : Converter) -> Int32 {
  (self.radius + self.up - 1) / self.up
}

///|
pub fn Converter::prototype_taps(self : Converter) -> Array[Double] {
  self.coefficients.map(x => x / self.up.to_double())
}

///|
pub fn Converter::output_length(
  self : Converter,
  n : Int32,
) -> Int32 raise RateError {
  guard n >= 0 else { raise InvalidRate("negative input length") }
  let m = (n.to_int64() * self.up.to_int64() + self.down.to_int64() - 1L) /
    self.down.to_int64()
  guard m <= 16777216L else {
    raise InvalidRate("batch output exceeds 16777216 samples; use streaming")
  }
  m.to_int()
}

///|
fn edge_at(x : Array[Double], idx : Int64, edge : Edge) -> Double {
  let n = x.length().to_int64()
  if idx >= 0L && idx < n {
    return x[idx.to_int()]
  }
  match edge {
    Silence => 0.0
    Hold => if idx < 0L { x[0] } else { x[x.length() - 1] }
    Reflect => {
      if n == 1L {
        return x[0]
      }
      let period = 2L * (n - 1L)
      let j = (idx % period + period) % period
      x[(if j < n { j } else { period - j }).to_int()]
    }
  }
}

///|
fn Converter::sample_at(
  self : Converter,
  m : Int64,
  read : (Int64) -> Double,
) -> Double raise RateError {
  let tick = m * self.down.to_int64() + self.radius.to_int64()
  let j = tick / self.up.to_int64()
  let phase = (tick % self.up.to_int64()).to_int()
  let taps = self.phases[phase]
  let mut value = 0.0
  let mut corr = 0.0
  for l in 0..<taps.length() {
    let d = read(j - l.to_int64()) * taps[l] - corr
    let t = value + d
    corr = t - value - d
    value = t
  }
  guard finite(value) else {
    raise RateOverflow("FIR output outside binary64 range")
  }
  value
}

///|
pub fn Converter::apply(
  self : Converter,
  x : Array[Double],
  edge~ : Edge = Silence,
) -> Array[Double] raise RateError {
  let count = self.output_length(x.length())
  for v in x {
    guard finite(v) else { raise InvalidRate("nonfinite input sample") }
  }
  let y = []
  for m in 0..<count {
    y.push(self.sample_at(m.to_int64(), j => edge_at(x, j, edge)))
  }
  y
}

///|
pub(all) struct SampleBatch {
  first_output : Int64
  values : Array[Double]
}

///|
/// Streaming conversion with zero extension, a fixed input ring, and
/// bounded lookahead. flush() emits the same right boundary as apply(Silence).
/// After flush no more input is accepted until reset().
pub struct Stream {
  priv filter : Converter
  priv ring : Array[Double]
  priv mut input_count : Int64
  priv mut output_count : Int64
  priv mut ended : Bool
}

///|
pub fn Converter::stream(self : Converter) -> Stream {
  let keep = (self.coefficients.length() + self.up - 1) / self.up + 2
  {
    filter: self,
    ring: Array::make(keep, 0.0),
    input_count: 0L,
    output_count: 0L,
    ended: false,
  }
}

///|
fn Stream::at(self : Stream, i : Int64) -> Double {
  if i < 0L || i >= self.input_count {
    return 0.0
  }
  self.ring[(i % self.ring.length().to_int64()).to_int()]
}

///|
pub fn Stream::push(
  self : Stream,
  chunk : Array[Double],
) -> SampleBatch raise RateError {
  guard !self.ended else { raise InvalidRate("push after flush") }
  let f = self.filter
  guard chunk.length() <= 16777216 &&
    self.input_count + chunk.length().to_int64() <= 1125899906842624L else {
    raise InvalidRate("stream counters or input block size exceeded")
  }
  guard (chunk.length().to_int64() * f.up.to_int64() + f.down.to_int64() - 1L) /
    f.down.to_int64() <=
    16777216L else {
    raise InvalidRate("output block too large; split input")
  }
  for v in chunk {
    guard finite(v) else { raise InvalidRate("nonfinite input sample") }
  }
  let first_output = self.output_count
  let values = []
  for v in chunk {
    self.ring[(self.input_count % self.ring.length().to_int64()).to_int()] = v
    self.input_count += 1L
    while (self.output_count * f.down.to_int64() + f.radius.to_int64()) /
          f.up.to_int64() <
          self.input_count {
      values.push(f.sample_at(self.output_count, j => self.at(j)))
      self.output_count += 1L
    }
  }
  { first_output, values, }
}

///|
pub fn Stream::flush(self : Stream) -> SampleBatch raise RateError {
  guard !self.ended else { raise InvalidRate("stream already finalized") }
  let first_output = self.output_count
  let f = self.filter
  let total = (self.input_count * f.up.to_int64() + f.down.to_int64() - 1L) /
    f.down.to_int64()
  let values = []
  while self.output_count < total {
    values.push(f.sample_at(self.output_count, j => self.at(j)))
    self.output_count += 1L
  }
  self.ended = true
  { first_output, values, }
}

///|
pub fn Stream::reset(self : Stream) -> Unit {
  self.input_count = 0L
  self.output_count = 0L
  self.ended = false
}

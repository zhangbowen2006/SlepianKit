///|
/// Pointwise weighted online mean of frame spectra on one identical grid.
/// Frame weights are user-supplied (e.g. duration or quality); no statistical
/// independence of overlapping frames is implied.
pub struct MatrixAverage {
  priv mut data : SpectralMatrix?
  priv mut weight : Double
  priv mut count : Int64
}

///|
pub fn matrix_average() -> MatrixAverage {
  { data: None, weight: 0.0, count: 0L, }
}

///|
pub fn MatrixAverage::frames(self : MatrixAverage) -> Int64 {
  self.count
}

///|
pub fn MatrixAverage::sum_weights(self : MatrixAverage) -> Double {
  self.weight
}

///|
fn copy_grid(s : SpectralMatrix) -> SpectralMatrix {
  {
    nchan: s.nchan,
    bins: s.bins,
    nfft: s.nfft,
    fs: s.fs,
    re: s.re.map(a => a.copy()),
    im: s.im.map(a => a.copy()),
  }
}

///|
fn safe_blend(a : Double, b : Double, t : Double) -> Double {
  // Values of the same sign can safely be differenced. Values on opposite
  // sides of zero are blended directly to avoid overflowing b-a.
  if (a >= 0.0) == (b >= 0.0) {
    a + (b - a) * t
  } else {
    (1.0 - t) * a + t * b
  }
}

///|
pub fn MatrixAverage::push(
  self : MatrixAverage,
  s : SpectralMatrix,
  weight~ : Double = 1.0,
) -> Unit raise MatrixError {
  guard finite(weight) && weight > 0.0 else {
    raise Invalid("frame weight must be finite and positive")
  }
  guard self.count < 9223372036854775807L else {
    raise Numerical("frame counter overflow")
  }
  let next = self.weight + weight
  guard finite(next) && next > self.weight else {
    raise Numerical("weight sum is full or new frame weight too small")
  }
  match self.data {
    None => self.data = Some(copy_grid(s))
    Some(d) => {
      guard d.nfft == s.nfft && d.fs == s.fs && d.nchan == s.nchan else {
        raise Invalid("spectral grids or channel counts differ")
      }
      let t = weight / next
      for p in 0..<d.re.length() {
        for b in 0..<d.bins {
          d.re[p][b] = safe_blend(d.re[p][b], s.re[p][b], t)
          d.im[p][b] = safe_blend(d.im[p][b], s.im[p][b], t)
        }
      }
    }
  }
  self.count += 1L
  self.weight = next
}

///|
/// The returned spectrum does not alias arrays in the accumulator.
pub fn MatrixAverage::snapshot(
  self : MatrixAverage,
) -> SpectralMatrix raise MatrixError {
  guard self.data is Some(d) else {
    raise Invalid("no accepted spectral frames")
  }
  copy_grid(d)
}

///|
pub fn MatrixAverage::clear(self : MatrixAverage) -> Unit {
  self.data = None
  self.count = 0L
  self.weight = 0.0
}

///|
pub(all) struct Segmented {
  spectrum : SpectralMatrix
  starts : Array[Int32]
  unused_tail : Int32
}

///|
/// Average full synchronized frames, with an optional common validity mask.
/// Any invalid mark discards the whole frame across all channels, preserving
/// PSD structure. No gaps are interpolated; omitted frame starts stay omitted.
pub fn segmented(
  channels : Array[Array[Double]],
  fs : Double,
  tapers : @mt.Tapers,
  nfft : Int32,
  hop : Int32,
  valid~ : Array[Bool]? = None,
  demean~ : Bool = true,
) -> Segmented raise MatrixError {
  guard !channels.is_empty() && !tapers.vectors.is_empty() else {
    raise Invalid("empty channel list or taper bank")
  }
  let n = tapers.vectors[0].length()
  let total = channels[0].length()
  guard n >= 2 && hop >= 1 && hop <= n && total >= n else {
    raise Invalid("invalid frame or hop length")
  }
  for x in channels {
    guard x.length() == total else {
      raise Invalid("channel sample counts differ")
    }
  }
  if valid is Some(mask) {
    guard mask.length() == total else {
      raise Invalid("mask sample count differs from the recording")
    }
  }
  let out = matrix_average()
  let starts = []
  let mut start = 0
  let mut last_end = 0
  while start <= total - n {
    let mut ok = true
    if valid is Some(mask) {
      for i in start..<(start + n) {
        if !mask[i] {
          ok = false
          break
        }
      }
    }
    if ok {
      let frame = channels.map(xs => Array::makei(n, i => xs[start + i]))
      out.push(estimate(frame, fs, tapers, nfft, demean~))
      starts.push(start)
    }
    last_end = start + n
    if start > total - n - hop {
      break
    }
    start += hop
  }
  { spectrum: out.snapshot(), starts, unused_tail: total - last_end, }
}

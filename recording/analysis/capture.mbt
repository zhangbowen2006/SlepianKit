///|
pub(all) suberror AnalysisError {
  ReadFailed(String)
  InvalidPlan(String)
  AnalysisFailed(String)
}

///|
pub struct CapturePlan {
  priv fs : Double
  priv width : Int32
  priv hop : Int32
  priv nfft : Int32
  priv tapers : @mt.Tapers
  priv weighting : @mt.Weighting
  priv demean : Bool
}

///|
pub fn capture_plan(
  wave : @rec.Wave,
  width : Int32,
  hop : Int32,
  nw : Double,
  k : Int32,
  nfft : Int32,
  weighting : @mt.Weighting,
  demean~ : Bool = true,
) -> CapturePlan raise AnalysisError {
  let fs = wave.format().sample_rate.to_double()
  guard hop >= 1 && hop <= width else {
    raise InvalidPlan("hop must be in 1..width")
  }
  @mt.validate_grid(width, nfft, fs) catch {
    @mt.Invalid(s) | @mt.Numerical(s) => raise InvalidPlan(s)
  }
  let tapers = @mt.dpss(width, nw, k) catch {
    @mt.Invalid(s) | @mt.Numerical(s) => raise InvalidPlan(s)
  }
  { fs, width, hop, nfft, tapers, weighting, demean, }
}

///|
pub(all) struct CaptureSpectrum {
  frequency_hz : Array[Double]
  mean_density : Array[Double]
  min_density : Array[Double]
  max_density : Array[Double]
  complete_windows : Int32
  unconverged_windows : Int32
  first_frame : Int32
  last_window_start : Int32
  discarded_tail_frames : Int32
}

///|
fn wave_message(e : @rec.WaveError) -> String {
  match e {
    @rec.InvalidWave(s)
    | @rec.UnsupportedWave(s)
    | @rec.RangeWave(s)
    | @rec.SourceError(s) => s
  }
}

///|
fn CapturePlan::visit(
  self : CapturePlan,
  wave : @rec.Wave,
  channels : Array[Int32],
  start : Int32,
  count : Int32,
  consume : (@rec.WaveWindow) -> Unit raise AnalysisError,
) -> (Int32, Int32) raise AnalysisError {
  guard wave.format().sample_rate.to_double() == self.fs else {
    raise InvalidPlan("cannot reuse this plan at another sample rate")
  }
  guard count >= self.width else {
    raise InvalidPlan(
      "no complete analysis window in selected recording interval",
    )
  }
  let frames = wave.windows(channels, start, count, self.width, self.hop) catch {
    e => raise ReadFailed(wave_message(e))
  }
  let mut number = 0
  let mut last = start
  while true {
    let next = frames.next() catch { e => raise ReadFailed(wave_message(e)) }
    guard next is Some(window) else { break }
    consume(window)
    number += 1
    last = window.start
  }
  (number, last)
}

///|
fn CapturePlan::estimate(
  self : CapturePlan,
  x : Array[Double],
  weight : @mt.Weighting,
) -> @mt.Spectrum raise AnalysisError {
  @mt.estimate(x, self.fs, self.tapers, self.nfft, weight, demean=self.demean) catch {
    @mt.Invalid(s) | @mt.Numerical(s) => raise AnalysisFailed(s)
  }
}

///|
/// Use the sample rate from the file header and process full frames only.
/// Equal contribution per analysis window, independent of hop. Min and max
/// describe frame-to-frame variation, not a confidence interval. No claim
/// of independent samples is made for overlapping frames.
pub fn CapturePlan::analyze(
  self : CapturePlan,
  wave : @rec.Wave,
  channel : Int32,
  start : Int32,
  count : Int32,
) -> CaptureSpectrum raise AnalysisError {
  let bins = self.nfft / 2 + 1
  let mean = Array::make(bins, 0.0)
  let minimum = Array::make(bins, 0.0)
  let maximum = Array::make(bins, 0.0)
  let freq = Array::makei(bins, i => {
    i.to_double() / self.nfft.to_double() * self.fs
  })
  let mut i = 0
  let mut unconverged = 0
  let (windows, last) = self.visit(wave, [channel], start, count, fn(
    frame,
  ) raise AnalysisError {
    let s = self.estimate(frame.channels[0], self.weighting)
    i += 1
    if !s.converged {
      unconverged += 1
    }
    for j in 0..<bins {
      let value = s.density[j]
      if i == 1 {
        mean[j] = value
        minimum[j] = value
        maximum[j] = value
      } else {
        mean[j] += (value - mean[j]) / i.to_double()
        minimum[j] = minimum[j].min(value)
        maximum[j] = maximum[j].max(value)
      }
    }
  })
  {
    frequency_hz: freq,
    mean_density: mean,
    min_density: minimum,
    max_density: maximum,
    complete_windows: windows,
    unconverged_windows: unconverged,
    first_frame: start,
    last_window_start: last,
    discarded_tail_frames: start + count - last - self.width,
  }
}

///|
pub(all) struct CapturePair {
  frequency_hz : Array[Double]
  auto_x : Array[Double]
  auto_y : Array[Double]
  cross_real : Array[Double]
  cross_imag : Array[Double]
  coherence : Array[Double?]
  complete_windows : Int32
  discarded_tail_frames : Int32
}

///|
/// Signed online mean without constructing v-old when the operands differ
/// in sign; that subtraction can overflow even for a finite average.
fn update_mean(old : Double, value : Double, n : Int32) -> Double {
  if n == 1 {
    return value
  }
  let w = 1.0 / n.to_double()
  if (old < 0.0) == (value < 0.0) {
    old + (value - old) * w
  } else {
    old * (1.0 - w) + value * w
  }
}

///|
/// Coherence is computed from the ensemble auto/cross moments. Averaging
/// per-frame coherence would incorrectly report strong coupling across
/// recordings whose relative phase changes between frames.
pub fn CapturePlan::analyze_pair(
  self : CapturePlan,
  wave : @rec.Wave,
  ch_x : Int32,
  ch_y : Int32,
  start : Int32,
  count : Int32,
) -> CapturePair raise AnalysisError {
  let bins = self.nfft / 2 + 1
  let xx = Array::make(bins, 0.0)
  let yy = Array::make(bins, 0.0)
  let re = Array::make(bins, 0.0)
  let im = Array::make(bins, 0.0)
  let mut number = 0
  let (windows, last) = self.visit(wave, [ch_x, ch_y], start, count, fn(
    frame,
  ) raise AnalysisError {
    let x = frame.channels[0]
    let y = frame.channels[1]
    let a = self.estimate(x, Eigen)
    let b = self.estimate(y, Eigen)
    let c = @mt.cross_spectrum(
      x,
      y,
      self.fs,
      self.tapers,
      self.nfft,
      demean=self.demean,
    ) catch {
      @mt.Invalid(s) | @mt.Numerical(s) => raise AnalysisFailed(s)
    }
    number += 1
    for j in 0..<bins {
      xx[j] = update_mean(xx[j], a.density[j], number)
      yy[j] = update_mean(yy[j], b.density[j], number)
      re[j] = update_mean(re[j], c.real[j], number)
      im[j] = update_mean(im[j], c.imag[j], number)
    }
  })
  let coherence = Array::makei(bins, j => {
    if xx[j] <= 0.0 || yy[j] <= 0.0 {
      None
    } else {
      let xr = re[j] / xx[j].sqrt() / yy[j].sqrt()
      let xi = im[j] / xx[j].sqrt() / yy[j].sqrt()
      Some((xr * xr + xi * xi).min(1.0))
    }
  })
  {
    frequency_hz: Array::makei(bins, i => {
      i.to_double() / self.nfft.to_double() * self.fs
    }),
    auto_x: xx,
    auto_y: yy,
    cross_real: re,
    cross_imag: im,
    coherence,
    complete_windows: windows,
    discarded_tail_frames: start + count - last - self.width,
  }
}

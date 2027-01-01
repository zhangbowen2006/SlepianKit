///|
#external
pub type FileSource

///|
extern "js" fn source_range(f : FileSource, off : UInt64, n : Int32) -> Bytes =
  #|(f, off, n) => f.read(off,n)

///|
fn open(f : FileSource, size : UInt64) -> @rec.Wave raise @rec.WaveError {
  @rec.open_source(size, (off, count) => Some(source_range(f, off, count)))
}

///|
fn error_text(err : @rec.WaveError) -> String {
  match err {
    @rec.InvalidWave(s)
    | @rec.UnsupportedWave(s)
    | @rec.RangeWave(s)
    | @rec.SourceError(s) => s
  }
}

///|
fn inspect_impl(
  f : FileSource,
  size : UInt64,
  start : Int32,
  count : Int32,
  channel : Int32,
) -> Json raise @rec.WaveError {
  let w = open(f, size)
  let fmt = w.format()
  let points = w
    .cues()
    .map(c => {
      Json::object({
        "id": Json(c.id),
        "frame": Json(c.frame),
        "label": nullable(c.label),
        "note": nullable(c.note),
        "length": nullable(c.region_frames),
      })
    })
  let loops = w
    .loops()
    .map(c => {
      Json::object({
        "id": Json(c.id),
        "first": Json(c.first),
        "last": Json(c.last),
      })
    })
  let broadcast : Json = match w.broadcast() {
    Some(b) =>
      {
        "reference": Json(b.reference.to_string()),
        "originator": Json(b.originator),
        "date": Json(b.date),
        "loudness": nullable(b.loudness_value),
      }
    None => Json::null()
  }
  let container = match w.container() {
    Riff => "RIFF"
    Rifx => "RIFX"
    Rf64 => "RF64"
    Bw64 => "BW64"
  }
  let mut rows : Json = Json::null()
  let mut stats : Json = Json::null()
  if count > 0 {
    let s = w.channel_stats(channel, start, count)
    stats = {
      "rms": Json(s.rms),
      "mean": Json(s.mean),
      "minimum": Json(s.minimum),
      "maximum": Json(s.maximum),
      "std": Json(s.std_population),
      "full_scale_samples": Json(s.full_scale_samples),
    }
    rows = Json(w.read_channel(channel, start, count))
  }
  let info = w
    .info_tags()
    .map(t => Json::object({ "key": Json(t.key), "value": Json(t.value) }))
  {
    "pass": true,
    "frames": Json(w.frame_count()),
    "rate": Json(fmt.sample_rate),
    "channels": Json(fmt.channels),
    "bits": Json(fmt.container_bits),
    "valid_bits": Json(fmt.valid_bits),
    "mask": Json(fmt.channel_mask),
    "container": Json(container),
    "samples": rows,
    "stats": stats,
    "cues": Json(points),
    "loops": Json(loops),
    "broadcast": broadcast,
    "info": Json(info),
  }
}

///|
#export_name("inspect_record")
pub fn inspect_record(
  f : FileSource,
  size : UInt64,
  start : Int32,
  count : Int32,
  ch : Int32,
) -> String {
  let json = inspect_impl(f, size, start, count, ch) catch {
    e => Json::object({ "pass": false, "error": Json(error_text(e)) })
  }
  json.stringify()
}

///|
#export_name("extract_record")
pub fn extract_record(
  f : FileSource,
  size : UInt64,
  start : Int32,
  count : Int32,
) -> Bytes {
  let w = open(f, size) catch { _ => return b"" }
  w.slice(start, count) catch {
    _ => b""
  }
}

///|
fn[T : ToJson] nullable(value : T?) -> Json {
  match value {
    Some(v) => Json(v)
    None => Json::null()
  }
}

///|
fn spectral(
  w : @rec.Wave,
  start : Int32,
  count : Int32,
  ch : Int32,
  partner : Int32,
  width : Int32,
  hop : Int32,
  nw : Double,
  k : Int32,
  nfft : Int32,
) -> Json raise @analysis.AnalysisError {
  let plan = @analysis.capture_plan(w, width, hop, nw, k, nfft, Eigen)
  if partner < 0 {
    let s = plan.analyze(w, ch, start, count)
    return {
      "pass": true,
      "windows": Json(s.complete_windows),
      "tail": Json(s.discarded_tail_frames),
      "frequency": Json(s.frequency_hz),
      "density": Json(s.mean_density),
      "minimum": Json(s.min_density),
      "maximum": Json(s.max_density),
    }
  }
  let s = plan.analyze_pair(w, ch, partner, start, count)
  {
    "pass": true,
    "windows": Json(s.complete_windows),
    "tail": Json(s.discarded_tail_frames),
    "frequency": Json(s.frequency_hz),
    "auto_x": Json(s.auto_x),
    "auto_y": Json(s.auto_y),
    "real": Json(s.cross_real),
    "imag": Json(s.cross_imag),
    "coherence": Json(s.coherence.map(v => nullable(v))),
  }
}

///|
#export_name("spectrum_record")
pub fn spectrum_record(
  f : FileSource,
  size : UInt64,
  start : Int32,
  count : Int32,
  ch : Int32,
  partner : Int32,
  width : Int32,
  hop : Int32,
  nw : Double,
  k : Int32,
  nfft : Int32,
) -> String {
  let w = open(f, size) catch {
    e =>
      return Json::object({ "pass": false, "error": Json(error_text(e)) }).stringify()
  }
  let result = spectral(w, start, count, ch, partner, width, hop, nw, k, nfft) catch {
    @analysis.ReadFailed(s)
    | @analysis.InvalidPlan(s)
    | @analysis.AnalysisFailed(s) =>
      Json::object({ "pass": false, "error": Json(s) })
  }
  result.stringify()
}

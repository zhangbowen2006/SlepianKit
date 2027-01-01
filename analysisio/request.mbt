///|
priv suberror RequestError {
  BadRequest(String)
}

///|
fn nullable(v : Double?) -> Json {
  match v {
    None => Json::null()
    Some(x) => Json(x)
  }
}

///|
fn[T : @json.FromJson] decode_field(key : String, v : Json) -> T raise {
  @json.from_json(v) catch {
    e => raise BadRequest(key + ": " + e.to_string())
  }
}

///|
fn[T : @json.FromJson] optional_field(
  obj : Map[String, Json],
  key : String,
) -> T? raise {
  match obj.get(key) {
    None | Some(Null) => None
    Some(v) => Some(decode_field(key, v))
  }
}

///|
fn[T : @json.FromJson] option(
  obj : Map[String, Json],
  key : String,
  fallback : T,
) -> T raise {
  match obj.get(key) {
    None => fallback
    Some(value) => decode_field(key, value)
  }
}

///|
fn[T : @json.FromJson] require(
  obj : Map[String, Json],
  key : String,
) -> T raise {
  guard obj.get(key) is Some(v) else {
    raise BadRequest("missing field: " + key)
  }
  decode_field(key, v)
}

///|
fn weight(s : String) -> @mt.Weighting raise RequestError {
  match s {
    "equal" => Equal
    "eigen" => Eigen
    "adaptive" => Adaptive
    _ => raise BadRequest("unsupported weighting")
  }
}

///|
fn padding(s : String) -> @st.Padding raise RequestError {
  match s {
    "drop" => Drop
    "zeros" => Zeros
    "reflect" => Reflect
    _ => raise BadRequest("unknown frame padding")
  }
}

///|
fn analysis_window(s : String) -> @st.Window raise RequestError {
  match s {
    "hann" => Hann
    "hamming" => Hamming
    "blackman" => Blackman
    "blackman-harris" => BlackmanHarris
    "flattop" => FlatTop
    "rectangular" => Rectangular
    _ => raise BadRequest("unknown spectral window")
  }
}

///|
fn fft_size(n : Int32) -> Int32 {
  let mut m = 2
  while m < n && m < 262144 {
    m *= 2
  }
  m
}

///|
fn parse_job(
  request : String,
  recorded : Bool,
) -> (String, Map[String, Json]) raise {
  guard request.length() <= 33554432 else {
    raise BadRequest("request exceeds 32 Mi characters")
  }
  let doc = @json.parse(request, reject_duplicate_keys=true) catch {
    e => raise BadRequest(e.to_string())
  }
  guard doc is Object(obj) else { raise BadRequest("expected a JSON object") }
  let op : String = require(obj, "operation")
  validate_fields(obj, op, recorded)
  (op, obj)
}

///|
fn execute(request : String) -> Json raise {
  let (op, obj) = parse_job(request, false)
  if op == "clocks" {
    let axes : Array[Array[Double]] = require(obj, "time_axes")
    let alignment = @ir.align_clocks(
      axes,
      require(obj, "epoch"),
      require(obj, "fs"),
      require(obj, "tolerance"),
      require(obj, "max_skew"),
    )
    let ranges = alignment.runs.map(r => {
      Json::object({
        "first_tick": Json(r.first_tick.to_string()),
        "length": Json(r.length),
        "starts": Json(r.starts),
      })
    })
    return {
      "runs": Json::array(ranges),
      "matched": Json(alignment.matched),
      "skew_rejected": Json(alignment.skew_rejected),
      "max_matched_skew": Json(alignment.max_matched_skew),
      "channel_unmatched": Json(alignment.channel_unmatched),
    }
  }
  if op == "conditional" {
    let raw : Array[Array[Double]] = require(obj, "channels")
    let axes : Array[Array[Double]]? = optional_field(obj, "time_axes")
    let channels = match axes {
      None => raw
      Some(t) => {
        guard t.length() == raw.length() else {
          raise BadRequest("channel/time axis count mismatch")
        }
        for i in 0..<t.length() {
          guard t[i].length() == raw[i].length() else {
            raise BadRequest("time axis length differs from data")
          }
        }
        let align = @ir.align_clocks(
          t,
          require(obj, "epoch"),
          require(obj, "fs"),
          require(obj, "tolerance"),
          require(obj, "max_skew"),
        )
        let run : Int32 = require(obj, "run")
        align.extract(raw, run)
      }
    }
    guard channels.length() >= 2 && channels.length() <= 32 else {
      raise BadRequest("conditional analysis needs 2..32 channels")
    }
    let n = channels[0].length()
    let fs : Double = require(obj, "fs")
    let lo : Double = require(obj, "low")
    let hi : Double = require(obj, "high")
    let bank = @mt.dpss(n, option(obj, "nw", 3.5), option(obj, "k", 6))
    let matrix = @mc.estimate(
      channels,
      fs,
      bank,
      option(obj, "nfft", fft_size(n)),
    )
    let h = matrix.band(lo, hi)
    let i = option(obj, "x_channel", 0)
    let j = option(obj, "y_channel", 1)
    let controls : Array[Int32] = require(obj, "controls")
    let plain = h.pair(i, j)
    let part = h.partial(i, j, controls, ridge=option(obj, "ridge", 0.0))
    return {
      "x_power": Json(plain.auto_x),
      "y_power": Json(plain.auto_y),
      "coherence": nullable(plain.coherence),
      "partial_coherence": nullable(part.coherence),
      "pivot_ratio": Json(part.pivot_ratio),
      "integrated_band": Json([lo, hi]),
    }
  }
  let x : Array[Double] = require(obj, "samples")
  guard x.length() > 0 && x.length() <= 1048576 else {
    raise BadRequest("expected 1..1048576 input samples")
  }
  if op == "resample" {
    let c = @rs.design(
      require(obj, "up"),
      require(obj, "down"),
      lobes=option(obj, "lobes", 10),
      beta=option(obj, "beta", 5.0),
    )
    let edge : @rs.Edge = match option(obj, "edge", "silence") {
      "silence" => Silence
      "hold" => Hold
      "reflect" => Reflect
      _ => raise BadRequest("unknown resampling edge")
    }
    guard c.output_length(x.length()) <= 1048576 else {
      raise BadRequest(
        "resample JSON output exceeds 1048576 samples; use the streaming converter",
      )
    }
    let (a, b) = c.ratio()
    let input_rate : Double? = optional_field(obj, "fs")
    let output_rate = match input_rate {
      None => None
      Some(fs) => {
        let rate = fs * (a.to_double() / b.to_double())
        guard rate > 0.0 && !rate.is_inf() else {
          raise BadRequest(
            "fs must give a finite positive output sampling rate",
          )
        }
        Some(rate)
      }
    }
    let y = c.apply(x, edge~)
    return {
      "samples": Json(y),
      "up": Json(a),
      "down": Json(b),
      "input_fs": nullable(input_rate),
      "output_fs": nullable(output_rate),
      "input_lookahead": Json(c.input_lookahead()),
    }
  }
  if op == "irregular" {
    let t : Array[Double] = require(obj, "times")
    let w : Array[Double]? = optional_field(obj, "weights")
    let series = @ir.series(t, x, weights=w)
    let freq : Array[Double] = require(obj, "frequencies")
    let b : @ir.Baseline = match option(obj, "baseline", "offset") {
      "offset" => Offset
      "drift" => Drift
      "zero" => Zero
      _ => raise BadRequest("unknown series baseline")
    }
    let harmonics = option(obj, "harmonics", 1)
    let s = series.scan(freq, harmonics~, baseline=b)
    let fit : Json = match s.best_bin {
      None => Json::null()
      Some(bin) => {
        let f = series.fit(freq[bin], harmonics~, baseline=b)
        {
          "frequency": Json(f.frequency),
          "epoch": Json(f.epoch),
          "intercept": Json(f.intercept),
          "slope": Json(f.slope),
          "cosine": Json(f.cosine),
          "sine": Json(f.sine),
          "rss": Json(f.rss),
          "residual_dof": Json(f.residual_dof),
        }
      }
    }
    return {
      "frequencies": Json(freq),
      "power": Json::array(s.power.map(nullable)),
      "null_rss": Json(s.null_rss),
      "best_fit": fit,
      "sampling_window": Json(series.sampling_window(freq)),
    }
  }
  let fs : Double = require(obj, "fs")
  if op == "welch" || op == "ridge" {
    let n = option(obj, "frame", x.length().min(256))
    let hop = option(obj, "hop", (n / 2).max(1))
    let p = @st.plan(
      analysis_window(option(obj, "window", "hann")),
      n,
      hop,
      option(obj, "nfft", fft_size(n)),
      fs,
    )
    if op == "welch" {
      let avg : @st.Average = match option(obj, "average", "mean") {
        "mean" => Mean
        "median" => Median
        _ => raise BadRequest("expected mean or median")
      }
      let detrend : @st.Detrend = match option(obj, "detrend", "constant") {
        "none" => NoDetrend
        "constant" => Constant
        "linear" => Linear
        _ => raise BadRequest("unknown detrend mode")
      }
      let w = p.welch(x, average=avg, detrend~)
      return {
        "frequencies": Json(w.frequencies),
        "density": Json(w.density),
        "segments": Json(w.segments),
        "discarded_tail": Json(w.discarded_tail),
        "independent_equivalents": Json(w.independent_equivalents),
      }
    }
    let frames = p.analyze(x, padding(option(obj, "padding", "drop")))
    let r = p.ridge(
      frames,
      require(obj, "low"),
      require(obj, "high"),
      option(obj, "max_jump", 3),
      option(obj, "penalty", 0.25),
    )
    let measured = r.observed_hz()
    let bins = Array::makei(r.bins.length(), i => {
      match measured[i] {
        None => Json::null()
        Some(_) => Json(r.bins[i])
      }
    })
    return {
      "starts": Json(r.starts),
      "frequencies": Json::array(measured.map(nullable)),
      "density": Json(r.densities),
      "bins": Json::array(bins),
    }
  }
  guard op == "multitaper" || op == "lines" else {
    raise BadRequest("unknown operation: " + op)
  }
  let n = x.length()
  let nfft = option(obj, "nfft", fft_size(n))
  let bank = @mt.dpss(n, option(obj, "nw", 3.0), option(obj, "k", 5))
  let demean = option(obj, "demean", true)
  if op == "lines" {
    let line = @inf.line_test(@mt.eigencoefficients(x, fs, bank, nfft, demean~))
    let hits = line.select_lines(
      option(obj, "low", 0.0),
      option(obj, "high", fs / 2.0),
      alpha=option(obj, "alpha", 0.05),
      correction=Holm,
    )
    let selected = hits.map(h => {
      Json::object({
        "bin": Json(h.peak.bin),
        "frequency": Json(h.peak.frequency),
        "amplitude": Json(h.peak.peak_amplitude),
        "phase": Json(h.peak.phase),
        "p_adjusted": Json(h.adjusted_p),
        "first_bin": Json(h.first_bin),
        "last_bin": Json(h.last_bin),
      })
    })
    return { "correction": "Holm", "lines": Json::array(selected) }
  }
  let s = @mt.estimate(
    x,
    fs,
    bank,
    nfft,
    weight(option(obj, "weighting", "eigen")),
    demean~,
  )
  let bands = @inf.density_intervals(
    s,
    confidence=option(obj, "confidence", 0.95),
  )
  return {
    "frequencies": Json(s.frequencies),
    "density": Json(s.density),
    "dof": Json(s.dof),
    "lower": Json(bands.map(b => b.lower)),
    "upper": Json(bands.map(b => b.upper)),
    "converged": Json(s.converged),
  }
}

///|
/// A single finite JSON document goes in and one result object comes out.
/// Domain errors never masquerade as a successfully empty spectrum.
#export_name("analyze")
pub fn analyze(request : String) -> String {
  let answer : Json = try {
    let result = execute(request)
    { "ok": true, "result": result }
  } catch {
    e => { "ok": false, "error": Json(error_message(e)) }
  }
  answer.stringify()
}

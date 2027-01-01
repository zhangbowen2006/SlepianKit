///|
// FromJson[Int32] accepts 7.9 as 7. Sample indices and FFT lengths must
// preserve the caller's value exactly, including each entry in controls.
fn exact_integer(key : String, v : Json) -> Unit raise RequestError {
  guard v is Number(n, ..) &&
    n >= -2147483648.0 &&
    n <= 2147483647.0 &&
    n.to_int().to_double() == n else {
    raise BadRequest(key + " must be an integer in the Int32 range")
  }
}

///|
// An ignored option can change the sample clock, the statistical test
// or the data slice. Check the submitted shape before doing any analysis.
fn validate_fields(
  obj : Map[String, Json],
  op : String,
  recorded : Bool,
) -> Unit raise RequestError {
  let allowed : Array[String] = match op {
    "welch" => ["frame", "hop", "nfft", "window", "average", "detrend"]
    "ridge" =>
      [
        "frame", "hop", "nfft", "window", "padding", "low", "high", "max_jump", "penalty",
      ]
    "multitaper" => ["nfft", "nw", "k", "demean", "weighting", "confidence"]
    "lines" => ["nfft", "nw", "k", "demean", "low", "high", "alpha"]
    "resample" => ["up", "down", "edge", "lobes", "beta"]
    "conditional" =>
      [
        "nfft", "nw", "k", "low", "high", "x_channel", "y_channel", "controls", "ridge",
      ]
    "clocks" => ["time_axes", "epoch", "tolerance", "max_skew"]
    "irregular" => ["times", "weights", "frequencies", "baseline", "harmonics"]
    _ => raise BadRequest("unknown operation: " + op)
  }
  if recorded {
    guard op != "irregular" && op != "clocks" else {
      raise BadRequest(op + " requires explicit timestamps, not a WAVE input")
    }
    allowed.push("recording")
  } else {
    if op != "irregular" {
      allowed.push("fs")
    }
    if op == "conditional" {
      allowed.push("channels")
      if obj.get("time_axes") is Some(Array(_)) {
        allowed.append(["time_axes", "epoch", "tolerance", "max_skew", "run"])
      }
    } else if op != "clocks" {
      allowed.push("samples")
    }
  }
  for key, v in obj {
    guard key == "operation" || allowed.contains(key) else {
      raise BadRequest("unexpected field for " + op + ": " + key)
    }
    match key {
      "run"
      | "frame"
      | "hop"
      | "nfft"
      | "max_jump"
      | "k"
      | "up"
      | "down"
      | "lobes"
      | "x_channel"
      | "y_channel"
      | "harmonics" => exact_integer(key, v)
      "controls" =>
        if v is Array(indices) {
          for i in indices {
            exact_integer("controls entry", i)
          }
        }
      _ => ()
    }
  }
}

///|
// The untyped Error implementation only prints the constructor name.
// Preserve actionable diagnostics from the numerical and decoding layers.
fn error_message(e : Error) -> String {
  match e {
    BadRequest(s)
    | @mt.Invalid(s)
    | @mt.Numerical(s)
    | @st.InvalidFrame(s)
    | @st.FrameNumerical(s)
    | @ir.BadSeries(s)
    | @ir.Degenerate(s)
    | @ir.SearchLimit(s)
    | @mc.Invalid(s)
    | @mc.Numerical(s)
    | @mc.Singular(s)
    | @rs.InvalidRate(s)
    | @rs.RateOverflow(s) => s
    _ => e.to_string()
  }
}

///|
/// Check the raw JSON envelope before a file host expands a recording into
/// samples and a rate. Returns an empty string on success or an explanation.
/// The host remains responsible for file access and descriptor value bounds.
#export_name("check_recording_job")
pub fn check_recording_job(request : String) -> String {
  let (_, obj) = parse_job(request, true) catch { e => return error_message(e) }
  guard obj.get("recording") is Some(Object(source)) else {
    return "recording must be an object"
  }
  for key in source.keys() {
    guard ["path", "channels", "start", "count"].contains(key) else {
      return "unexpected recording field: " + key
    }
  }
  ""
}

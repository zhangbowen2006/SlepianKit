///|
#derive(FromJson)
priv struct Config {
  fs : Double
  epoch : Double
  tolerance : Double
  channels : Int32
  frame : Int32
  hop : Int32
  nfft : Int32
  nw : Double
  k : Int32
  block : Int32
}

///|
#derive(FromJson)
priv struct Block {
  times : Array[Double]
  channels : Array[Array[Double]]
  valid : Array[Bool]
}

///|
/// One worker owns one instance. Requiring an explicit finish/cancel keeps
/// a second initialization from silently discarding an in-progress capture.
let active : Ref[(@pipe.Stream, Config)?] = Ref(None)

///|
fn error(msg : String) -> String {
  Json::object({ "error": Json(msg) }).stringify()
}

///|
fn message(err : @pipe.StreamError) -> String {
  match err {
    @pipe.InvalidInput(s) | @pipe.Closed(s) | @pipe.AnalysisError(s) => error(s)
  }
}

///|
#export_name("start_stream")
pub fn start_stream(json : String) -> String {
  guard active.val is None else {
    return error("finish the active stream first")
  }
  let obj = @json.parse(json, reject_duplicate_keys=true) catch {
    _ => return error("invalid configuration JSON")
  }
  guard obj is Object(fields) && fields.length() == 10 else {
    return error("unexpected stream configuration")
  }
  for key in ["channels", "frame", "hop", "nfft", "k", "block"] {
    guard fields.get(key) is Some(Number(v, ..)) &&
      v >= 1.0 &&
      v <= 65536.0 &&
      v.to_int().to_double() == v else {
      return error("expected bounded positive integer: " + key)
    }
  }
  let cfg : Config = @json.from_json(obj) catch {
    _ => return error("invalid stream configuration")
  }
  let p = @pipe.open_stream(
    cfg.channels,
    cfg.fs,
    cfg.frame,
    cfg.hop,
    cfg.nfft,
    cfg.nw,
    cfg.k,
    epoch=cfg.epoch,
    tolerance=cfg.tolerance,
    max_block=cfg.block,
  ) catch {
    e => return message(e)
  }
  active.val = Some((p, cfg))
  "{}"
}

///|
#export_name("push_stream")
pub fn push_stream(json : String) -> String {
  guard active.val is Some((p, _)) else { return error("no active stream") }
  let obj = @json.parse(json, reject_duplicate_keys=true) catch {
    _ => return error("invalid block JSON")
  }
  guard obj is Object(fields) && fields.length() == 3 else {
    return error("unexpected block fields")
  }
  let block : Block = @json.from_json(obj) catch {
    _ => return error("invalid times, channels or validity mask")
  }
  p.push_timed(block.times, block.channels, valid=Some(block.valid)) catch {
    e => return message(e)
  }
  "{}"
}

///|
fn output(
  result : @pipe.ResultSet,
  cfg : Config,
) -> String raise @mc.MatrixError {
  let r = result.report
  let trace = r.trace.map(t => {
    let why = match t.reason {
      Gap => "gap"
      ClockOffset => "clock"
      InvalidSample => "invalid"
    }
    Json::object({
      "first": Json(t.first.to_double()),
      "stop": Json(t.stop.to_double()),
      "reason": Json(why),
    })
  })
  let report = Json::object({
    "channels": Json(cfg.channels),
    "nfft": Json(cfg.nfft),
    "frame": Json(cfg.frame),
    "hop": Json(cfg.hop),
    "epoch": Json(cfg.epoch),
    "fs": Json(cfg.fs),
    "tolerance": Json(cfg.tolerance),
    "nw": Json(cfg.nw),
    "k": Json(cfg.k),
    "rows": Json(r.rows.to_double()),
    "ticks": Json(r.ticks.to_double()),
    "missing_ticks": Json(r.missing_ticks.to_double()),
    "invalid_rows": Json(r.invalid_rows.to_double()),
    "clock_rejected_rows": Json(r.clock_rejected_rows.to_double()),
    "accepted": Json(r.accepted.to_double()),
    "rejected": Json(r.rejected.to_double()),
    "rejected_gap": Json(r.rejected_gap.to_double()),
    "rejected_clock": Json(r.rejected_clock.to_double()),
    "rejected_invalid": Json(r.rejected_invalid.to_double()),
    "accepted_start_mod": Json(r.accepted_start_mod.to_double()),
    "tail": Json(r.tail),
    "peak_buffered": Json(r.peak_buffered),
    "buffer_capacity": Json(r.buffer_capacity),
    "max_block": Json(r.max_block),
    "cancelled": Json(r.cancelled),
    "trace": Json(trace),
    "omitted_issues": Json(r.omitted_issues.to_double()),
  })
  let frequencies : Array[Double] = []
  let pairs : Array[Json] = []
  if result.spectrum is Some(s) {
    for b in 0..<s.bin_count() {
      frequencies.push(s.frequency(b))
    }
    for i in 0..<cfg.channels {
      for j in i..<cfg.channels {
        let re = []
        let im = []
        for b in 0..<s.bin_count() {
          let z = s.value(b, i, j)
          re.push(z.real)
          im.push(z.imag)
        }
        pairs.push(
          Json::object({
            "i": Json(i),
            "j": Json(j),
            "real": Json(re),
            "imag": Json(im),
          }),
        )
      }
    }
  }
  Json::object({
    "report": report,
    "frequencies": Json(frequencies),
    "pairs": Json(pairs),
  }).stringify()
}

///|
#export_name("finish_stream")
pub fn finish_stream(cancel : Bool) -> String {
  guard active.val is Some((p, cfg)) else { return error("no active stream") }
  active.val = None
  let result = p.finish(cancel~) catch { e => return message(e) }
  output(result, cfg) catch {
    _ => error("cannot read aggregated spectral matrix")
  }
}

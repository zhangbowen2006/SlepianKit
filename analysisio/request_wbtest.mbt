///|
fn request_error(request : String) -> String raise {
  guard @json.parse(analyze(request)) is Object(reply) &&
    reply.get("ok") is Some(False) &&
    reply.get("error") is Some(String(message)) else {
    fail("expected a failed analysis job")
  }
  message
}

///|
test "wrong clocks, misspelled options and fractional indices cannot quietly change a job" {
  let timing =
    #|{"operation":"welch","samples":[1,2,3,4],"fs":4,"times":[0,0.3,4,5]}
  let typo =
    #|{"operation":"welch","samples":[1,2,3,4],"fs":4,"nftt":8}
  let fraction =
    #|{"operation":"welch","samples":[1,2,3,4],"fs":4,"nfft":7.9}
  let controls =
    #|{"operation":"conditional","controls":[2.2]}
  let no_clock =
    #|{"operation":"conditional","run":1}
  assert_true(request_error(timing).contains("times"))
  assert_true(request_error(typo).contains("nftt"))
  assert_true(request_error(fraction).contains("integer"))
  assert_true(request_error(controls).contains("controls"))
  assert_true(request_error(no_clock).contains("run"))
}

///|
test "recording preflight inspects the original text and forbids mixed data sources" {
  let both =
    #|{"operation":"welch","recording":{"path":"a.wav","count":8},"samples":null}
  let repeated =
    #|{"operation":"welch","recording":{"path":"a.wav","count":8,"count":9}}
  let extra =
    #|{"operation":"welch","recording":{"path":"a.wav","count":8,"channel":1}}
  let valid =
    #|{"operation":"welch","recording":{"path":"a.wav","count":8,"channels":[1]}}
  assert_true(check_recording_job(both).contains("samples"))
  assert_true(check_recording_job(repeated).contains("count"))
  assert_true(check_recording_job(extra).contains("channel"))
  assert_eq(check_recording_job(valid), "")
}

///|
test "resampling preserves the input clock and checks output size before allocation" {
  let raw =
    #|{"operation":"resample","samples":[1,2,3,4],"fs":48000,"up":147,"down":160}
  guard @json.parse(analyze(raw)) is Object(reply) &&
    reply.get("result") is Some(Object(result)) else {
    fail("resample failed")
  }
  assert_eq(result.get("input_fs"), Some(Json(48000)))
  assert_eq(result.get("output_fs"), Some(Json(44100)))
  let too_large : Json = {
    "operation": Json("resample"),
    "up": Json(2048),
    "down": Json(1),
    "samples": Json(Array::make(513, 1.0)),
  }
  assert_true(request_error(too_large.stringify()).contains("1048576"))
}

///|
test "a silent frame in a ridge track has neither an observed frequency nor a bin" {
  let raw =
    #|{"operation":"ridge","samples":[1,0,-1,0,0,0,0,0],"fs":8,"frame":4,"hop":4,"window":"rectangular","low":0,"high":4}
  guard @json.parse(analyze(raw)) is Object(reply) &&
    reply.get("result") is Some(Object(result)) else {
    fail("ridge failed")
  }
  assert_eq(
    result.get("frequencies"),
    Some(Json::array([Json(2), Json::null()])),
  )
  assert_eq(result.get("bins"), Some(Json::array([Json(1), Json::null()])))
}

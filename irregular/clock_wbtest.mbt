///|
test "over tolerance records and absent ticks split acquisition runs" {
  let r = audit_clock([0.0, 1.01, 2.30, 3.02, 5.01, 6.01], 0.0, 1.0, 0.1)
  assert_true(r.missing_ticks == 1L && r.rejected == 1)
  assert_true(r.runs.length() == 3)
  assert_true(r.runs[0].first_row == 0 && r.runs[0].stop_row == 2)
  assert_true(r.runs[2].first_tick == 5L && r.runs[2].stop_tick == 7L)
  assert_true(
    try {
      ignore(audit_clock([0.0, 0.1], 0.0, 1.0, 0.1))
      false
    } catch {
      _ => true
    },
  )
}

///|
test "cross-channel alignment splits at gaps and at excess measured skew" {
  let axes = [
    [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0],
    [0.01, 1.01, 3.02, 4.15, 5.02, 6.02],
  ]
  let a = align_clocks(axes, 0.0, 1.0, 0.2, 0.05)
  assert_true(a.matched == 5 && a.skew_rejected == 1)
  assert_true(a.channel_unmatched == [2, 1])
  assert_true(a.runs.length() == 3)
  assert_true(a.extract(axes, 2) == [[5.0, 6.0], [5.02, 6.02]])
}

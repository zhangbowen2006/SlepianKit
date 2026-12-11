///|
test "asymmetric chunk boundaries have exactly the compensated batch timestamps" {
  for (a, b) in [(1, 1), (5, 7), (7, 3), (160, 147), (1, 20)] {
    let c = design(a, b)
    let x = Array::makei(137, i => @math.cos(i.to_double() * 0.123))
    let batch = c.apply(x)
    let stream = c.stream()
    let combined = []
    let mut pos = 0
    for n in [1, 7, 0, 33, 96] {
      let part = stream.push(Array::makei(n, i => x[pos + i]))
      assert_true(part.first_output == combined.length().to_int64())
      for y in part.values {
        combined.push(y)
      }
      pos += n
    }
    for y in stream.flush().values {
      combined.push(y)
    }
    assert_true(combined == batch)
    stream.reset()
    assert_true(stream.push([]).first_output == 0L)
  }
}

///|
test "nonfinite chunk rejected without corrupting stream" {
  let c = design(3, 2, lobes=2)
  let s = c.stream()
  let rejected = try {
    ignore(s.push([2.0, 0.0 / 0.0]))
    false
  } catch {
    _ => true
  }
  assert_true(rejected)
  let y = s.push([1.0, 2.0]).values
  for v in s.flush().values {
    y.push(v)
  }
  assert_true(y == c.apply([1.0, 2.0]))
}

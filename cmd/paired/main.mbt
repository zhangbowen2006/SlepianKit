///|
/// Two synthetic, simultaneous vibration channels: a shared 24 Hz component
/// arrives with a phase difference; the 80 Hz component belongs only to x.
/// Independent seeded background signals avoid an exactly zero denominator.
fn main {
  let fs = 256.0
  let n = 512
  let mut seed_x = 7L
  let mut seed_y = 23647L
  let x : Array[Double] = []
  let y : Array[Double] = []
  for i in 0..<n {
    seed_x = seed_x * 48271L % 2147483647L
    seed_y = seed_y * 16807L % 2147483647L
    let angle = 2.0 * @math.PI * i.to_double() / fs
    let nx = seed_x.to_double() / 2147483647.0 - 0.5
    let ny = seed_y.to_double() / 2147483647.0 - 0.5
    x.push(@math.sin(24.0 * angle) + 0.8 * @math.sin(80.0 * angle) + 0.4 * nx)
    y.push(
      0.75 * @math.sin(24.0 * angle - 0.6) +
      0.6 * @math.sin(103.0 * angle) +
      0.5 * ny,
    )
  }
  let h = @mt.dpss(n, 4.0, 7) catch { _ => abort("Unexpected DPSS parameters") }
  let s = @mt.cross_spectrum(x, y, fs, h, n) catch {
    _ => abort("Unexpected spectrum parameters")
  }
  println("Synthetic co-timed sensors. Both carry 24 Hz. Only x carries 80 Hz.")
  for b in [48, 160] {
    let f = s.frequencies[b]
    if s.coherence[b] is Some(c) {
      let phase = @math.atan2(s.imag[b], s.real[b])
      println("frequency_hz=\{f}  coherence=\{c}  phase_rad=\{phase}")
    }
  }
  println("Phase at the weakly coherent 80 Hz bin cannot identify a delay.")
}

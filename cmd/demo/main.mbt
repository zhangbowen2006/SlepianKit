///|
/// Replay a deterministic vibration signal. Frame offsets correspond to the
/// original sampling clock even when adjacent estimates overlap.
fn main {
  let fs = 256.0
  let analyser = @mt.monitor(128, 64, fs, 2.5, 4, 256, Eigen) catch {
    _ => abort("bad demo parameters")
  }
  for i in 0..<320 {
    let t = i.to_double() / fs
    let a = if i < 160 { 0.15 } else { 0.70 }
    let x = @math.sin(2.0 * @math.PI * 24.0 * t) +
      a * @math.sin(2.0 * @math.PI * 80.0 * t)
    let frame = analyser.push(x) catch { _ => abort("estimation failed") }
    if frame is Some(f) {
      let low = f.spectrum.band_power(15.0, 34.0) catch {
        _ => abort("invalid low band")
      }
      let high = f.spectrum.band_power(70.0, 91.0) catch {
        _ => abort("invalid high band")
      }
      println("start=\{f.start}  15-34Hz=\{low}  70-91Hz=\{high}")
    }
  }
}

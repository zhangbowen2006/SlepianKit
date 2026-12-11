// Reproducible synthetic comparison. Uses the MoonBit Wasm engine for DPSS
// and a direct DFT for the two Hann reference methods. No system RNG or data.
import { readFile } from 'node:fs/promises'
import { createHash } from 'node:crypto'
import { loadEngine } from '../web/engine.mjs'

const n = 512, fs = 512, nfft = 2048, f0 = 96, trials = 320
const nw = 3, k = 5, probe = Math.round(f0 * nfft / fs)
const seed = 0x94641251
let state = seed
function rand() {
  // Full-period 32-bit LCG; open interval avoids log(0) in Box-Muller.
  state = (Math.imul(state, 1664525) + 1013904223) >>> 0
  return (state + 0.5) / 4294967296
}
function gaussianRecord() {
  const x = new Float64Array(n)
  for (let j = 0; j < n; j += 2) {
    const r = Math.sqrt(-2 * Math.log(rand())), a = 2 * Math.PI * rand()
    x[j] = r * Math.cos(a)
    x[j + 1] = r * Math.sin(a)
  }
  return x
}
function hannEstimator(segment, hop) {
  const window = Float64Array.from({ length: segment }, (_, i) =>
    0.5 * (1 - Math.cos(2 * Math.PI * i / segment)))
  const energy = window.reduce((acc, w) => acc + w * w, 0)
  const segments = 1 + Math.floor((n - segment) / hop)
  function at(bin) {
    const a = -2 * Math.PI * bin / nfft
    const re = window.map((w, i) => w * Math.cos(i * a))
    const im = window.map((w, i) => w * Math.sin(i * a))
    const factor = (bin === 0 || bin === nfft / 2 ? 1 : 2) / (fs * energy * segments)
    return x => {
      let power = 0
      for (let s = 0; s < segments; s++) {
        let real = 0, imag = 0
        const offset = s * hop
        for (let j = 0; j < segment; j++) {
          real += re[j] * x[offset + j]
          imag += im[j] * x[offset + j]
        }
        power += real * real + imag * imag
      }
      return power * factor
    }
  }
  return { at, segments, segment, hop }
}

const bytes = await readFile(new URL('../web/slepiankit.wasm', import.meta.url))
const engine = await loadEngine(bytes)
const job = engine.configure({ n, fs, nfft, nw, k, weighting: 'eigen', demean: false })
const full = hannEstimator(n, n), welch = hannEstimator(n / 4, n / 8)
const names = ['fullRecordHann', 'welchHann', 'dpssEigen']
const probeEstimators = [full.at(probe), welch.at(probe), x => job.run(x).density[probe]]
const means = [0, 0, 0], m2 = [0, 0, 0]
for (let t = 1; t <= trials; t++) {
  const x = gaussianRecord()
  for (let j = 0; j < names.length; j++) {
    const p = probeEstimators[j](x), delta = p - means[j]
    means[j] += delta / t
    m2[j] += delta * (p - means[j])
  }
}

const line = Float64Array.from({ length: n }, (_, i) => Math.cos(2 * Math.PI * f0 * i / fs))
const hannLine = h => Float64Array.from({ length: nfft / 2 + 1 }, (_, i) => h.at(i)(line))
const spectra = [hannLine(full), hannLine(welch), job.run(line).density]
const whitePsd = 2 / fs
const results = names.map((method, index) => {
  const density = spectra[index], sum = density.reduce((a, b) => a + b, 0)
  let r = 0, inside = density[probe]
  while (inside < 0.9 * sum && r < density.length) {
    r++
    inside += (density[probe - r] ?? 0) + (density[probe + r] ?? 0)
  }
  if (!(means[index] > 0) || !Number.isFinite(sum) || !(sum > 0)) throw new Error('invalid spectrum')
  return { method, meanNoisePsd: means[index], trueNoisePsd: whitePsd,
    relativeBias: means[index] / whitePsd - 1,
    relativeStdDev: Math.sqrt(m2[index] / (trials - 1)) / whitePsd,
    tone90PercentHalfWidthHz: r * fs / nfft, toneIntegratedPower: sum * fs / nfft }
})
console.log(JSON.stringify({ n, fs, nfft, nw, k, trials, seed, probeFrequencyHz: f0,
  wasmSha256: createHash('sha256').update(bytes).digest('hex'),
  distribution: 'independent synthetic zero-mean unit-variance Gaussian records; same record for all methods; no detrending',
  hann: 'periodic Hann', welchSegment: welch.segment, welchHop: welch.hop, welchSegments: welch.segments,
  resolutionMetric: 'Smallest symmetric radius around a bin-centred unit cosine that contains 90% of its discrete one-sided spectral power.',
  interpretation: 'Lower variance can accompany a wider spectral line. Segment length, taper bandwidth and record length fix different spectral windows. The ranking applies only to these settings.', results }, null, 2))

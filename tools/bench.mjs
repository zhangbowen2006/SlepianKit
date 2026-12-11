// Run `node tools/bench.mjs` after building web/slepiankit.wasm.
// Wall-clock timings include the JS/Wasm bridge and output allocations.
import { readFile } from 'node:fs/promises'
import { platform, arch, cpus } from 'node:os'
import { performance } from 'node:perf_hooks'
import { createHash } from 'node:crypto'
import { loadEngine } from '../web/engine.mjs'

const url = new URL('../web/slepiankit.wasm', import.meta.url)
const bytes = await readFile(url)
const engine = await loadEngine(bytes)
const sampleRate = 2048
const median = x => [...x].sort((a, b) => a - b)[Math.floor(x.length / 2)]
const rows = []
let checksum = 0

for (const n of [256, 1024, 4096]) {
  const config = { n, fs: sampleRate, nw: 3, k: 5, nfft: n,
    weighting: 'eigen', demean: true }
  const input = Float64Array.from({ length: n }, (_, i) =>
    Math.sin(2 * Math.PI * 240 * i / sampleRate) +
    0.35 * Math.cos(2 * Math.PI * 721 * i / sampleRate))
  const warm = engine.configure(config)
  for (let i = 0; i < 4; i++) warm.run(input)
  // configure instantiates the already-compiled Wasm module and builds
  // a fresh DPSS bank. The reuse trials keep the last instance and bank.
  const setupTimes = []
  let job
  for (let trial = 0; trial < 5; trial++) {
    const start = performance.now()
    job = engine.configure(config)
    setupTimes.push(performance.now() - start)
  }
  const spectraPerTrial = n === 4096 ? 10 : 30
  for (let i = 0; i < 4; i++) job.run(input)
  const runTimes = []
  for (let trial = 0; trial < 5; trial++) {
    const start = performance.now()
    for (let i = 0; i < spectraPerTrial; i++) {
      const spectrum = job.run(input)
      checksum += spectrum.density[Math.round(240 * n / sampleRate)]
    }
    runTimes.push((performance.now() - start) / spectraPerTrial)
  }
  rows.push({ config, bins: n / 2 + 1, samplesPerRecord: n, setupTrials: 5,
    setupWarmup: 1, spectraPerTrial, spectrumTrials: 5, reusedPlanWarmup: 4,
    setupMsMedian: median(setupTimes), spectrumMsMedian: median(runTimes),
    setupMs: setupTimes, spectrumMsPerRecord: runTimes })
}
if (!(checksum > 0) || !Number.isFinite(checksum)) throw new Error('invalid benchmark output')
console.log(JSON.stringify({ runtime: process.version, v8: process.versions.v8,
  platform: platform(), arch: arch(), cpu: cpus()[0]?.model, wasmBytes: bytes.length,
  wasmSha256: createHash('sha256').update(bytes).digest('hex'),
  signal: 'unit sine at 240 Hz plus cosine at 721 Hz with amplitude 0.35',
  measurement: 'Wall clock, five-trial median. Excludes initial Wasm load. Includes JS bridge and result arrays. Machine-specific, no real-time guarantee.',
  unit: 'milliseconds', checksum, rows }, null, 2))

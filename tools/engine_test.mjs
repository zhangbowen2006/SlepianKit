import assert from 'node:assert/strict';
import { readFile } from 'node:fs/promises';
import { test } from 'node:test';
import { loadEngine } from '../web/engine.mjs';

const engine = await loadEngine(await readFile(new URL('../web/slepiankit.wasm', import.meta.url)));

test('reject duplicate subnormal frequency centers at configuration', () => {
  const common = { n:4, k:2, nw:1, nfft:16 };
  assert.throws(() => engine.configure({...common, fs:10*Number.MIN_VALUE}), RangeError);
  assert.throws(() => engine.configure({...common, nw:Number.MIN_VALUE, fs:10}), RangeError);
  const spec = engine.configure({...common, fs:16*Number.MIN_VALUE}).run([0,0,0,0]);
  assert.deepEqual(spec.frequencies, Array.from({length:9}, (_,i) => i*Number.MIN_VALUE));
});

test('single-channel choice changes PSD but never changes cross weighting', () => {
  const common = {n:32, k:6, nw:2, fs:200, nfft:64};
  const x = Array.from({length:32}, (_,i)=>Math.sin(0.43*i) + 0.1*(i%3));
  const y = Array.from({length:32}, (_,i)=>Math.cos(0.84*i) + 0.3*x[i]);
  const eigen = engine.configure({...common, weighting:'eigen'});
  const expected = eigen.cross(x,y);
  const reference = eigen.run(x).density;
  for(const weighting of ['equal','adaptive']) {
    const job = engine.configure({...common, weighting});
    assert.notDeepEqual(job.run(x).density,reference);
    assert.deepEqual(job.cross(x,y),expected);
  }
});

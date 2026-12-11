import { readFile } from 'node:fs/promises';
import { loadEngine } from '../web/engine.mjs';
try {
  const parts=[]; for await(const chunk of process.stdin) parts.push(chunk);
  const input=JSON.parse(Buffer.concat(parts).toString('utf8'));
  const engine=await loadEngine(await readFile(new URL('../web/slepiankit.wasm',import.meta.url)));
  const job=engine.configure({...input,n:input.samples.length});
  console.log(JSON.stringify({...job.run(input.samples),...job.tapers(),...(input.paired ? {cross:job.cross(input.samples,input.paired)} : {})}));
} catch(e) { console.error(e.message); process.exitCode=1; }

/** Node host for the typed MoonBit spectral analysis API. Reads one UTF-8 JSON job. */
import {createReadStream, openSync, closeSync, fstatSync, readSync} from 'node:fs';
import {pathToFileURL, fileURLToPath} from 'node:url';
import path from 'node:path';
import process from 'node:process';
const root=fileURLToPath(new URL('../',import.meta.url));
// Bound both transports before parsing, including descriptor-only jobs. A
// malformed UTF-8 filename must never resolve to a replacement-character path.
async function readJob(file) {
  const input=file ? createReadStream(file) : process.stdin;
  const chunks=[];
  let size=0;
  for await (const chunk of input) {
    size+=chunk.length;
    if(size>33554432) throw Error('job exceeds 32 MiB');
    chunks.push(chunk);
  }
  return new TextDecoder('utf-8',{fatal:true}).decode(Buffer.concat(chunks,size));
}
// A file job explicitly opts into local filesystem input. Read only the
// requested frame range. JSON jobs supplied to the MoonBit API cannot open files.
async function recordingJob(job, base) {
  const r=job.recording;
  const {start=0,channels=[0]}=r;
  if(typeof r.path!=='string' || !r.path || !Number.isSafeInteger(r.count) ||
     r.count<1 || r.count>1048576 || !Number.isSafeInteger(start) || start<0 ||
     start+r.count>2147483647)
    throw Error('recording requires a path, a valid Int32 frame range and 1..1048576 frames');
  if(!Array.isArray(channels)||!channels.length||channels.length>32 ||
    !channels.every(v=>Number.isSafeInteger(v)&&v>=0&&v<=2147483647) || new Set(channels).size!==channels.length)
    throw Error('recording.channels must identify distinct nonnegative channels');
  if(job.operation==='conditional' ? channels.length<2 : channels.length!==1)
    throw Error('conditional jobs need at least two channels; other file jobs need one');
  if(['conditional','multitaper','lines'].includes(job.operation) && r.count>8192)
    throw Error('DPSS jobs support at most 8192 frames; use a shorter range or Welch');
  const {inspect_record}=await import(pathToFileURL(path.join(root,'_build/js/release/build/tools/recording_host/recording_host.js')));
  const fd=openSync(path.resolve(base,r.path),'r');
  try {
    const size=fstatSync(fd,{bigint:true}).size;
    const source={read(offset,n){const b=new Uint8Array(n);let k=0;while(k<n){const q=readSync(fd,b,k,n-k,offset+BigInt(k));if(!q) break;k+=q}return b.subarray(0,k)}};
    const tracks=[];
    for(const ch of channels) {
      const t=JSON.parse(inspect_record(source,size,start,r.count,ch));
      if(!t.pass)throw Error(t.error);
      tracks.push(t.samples);job.fs=t.rate;
    }
    if(job.operation==='conditional')job.channels=tracks;
    else job.samples=tracks[0];
    delete job.recording;
    return job;
  } finally {closeSync(fd)}
}
try {
  if(process.argv.length>3) throw Error('Usage: node tools/analyze.mjs [job.json]');
  let raw=await readJob(process.argv[2]);
  const {analyze,check_recording_job}=await import(pathToFileURL(path.join(root,'_build/js/release/build/analysisio/analysisio.js')));
  const envelope=JSON.parse(raw);
  if(envelope && Object.hasOwn(envelope,'recording')) {
    // JSON.parse resolves duplicate keys by keeping the last occurrence.
    // Validate the untouched text before any I/O or loss of that evidence.
    const error=check_recording_job(raw);
    if(error)throw Error(error);
    const base=process.argv[2]?path.dirname(path.resolve(process.argv[2])):process.cwd();
    raw=JSON.stringify(await recordingJob(envelope,base));
  }
  const result=JSON.parse(analyze(raw));
  if(!result.ok)throw Error(result.error);
  console.log(JSON.stringify(result.result));
} catch(e) {console.error(e.message);process.exitCode=1}

/** Node host for the typed MoonBit spectral analysis API. Reads one UTF-8 JSON job. */
import {readFile} from 'node:fs/promises';
import {openSync, closeSync, fstatSync, readSync} from 'node:fs';
import {pathToFileURL, fileURLToPath} from 'node:url';
import path from 'node:path';
import process from 'node:process';
const root=fileURLToPath(new URL('../',import.meta.url));
// A file job explicitly opts into local filesystem input. Read only the
// requested frame range. JSON jobs supplied to the MoonBit API cannot open files.
async function recordingJob(job, base) {
  const r=job.recording;
  if(!r || typeof r.path!=='string' || !r.path || !Number.isSafeInteger(r.count) ||
     r.count<1 || r.count>1048576 || !Number.isSafeInteger(r.start??0) || (r.start??0)<0)
    throw Error('recording requires a path, valid start and 1..1048576 frames');
  const channels=r.channels??[0];
  if(!Array.isArray(channels)||!channels.length||channels.length>32 ||
    !channels.every(v=>Number.isSafeInteger(v)&&v>=0) || new Set(channels).size!==channels.length)
    throw Error('recording.channels must identify distinct nonnegative channels');
  if(job.operation!=='conditional' && channels.length!==1) throw Error('single-channel operation requires one channel');
  if(job.samples||job.channels||job.times||job.fs!==undefined) throw Error('file jobs derive samples and fs from the recording');
  if(job.operation==='irregular') throw Error('irregular jobs require explicit sample times');
  const {inspect_record}=await import(pathToFileURL(path.join(root,'_build/js/release/build/tools/recording_host/recording_host.js')));
  const fd=openSync(path.resolve(base,r.path),'r');
  try {
    const size=fstatSync(fd,{bigint:true}).size;
    const source={read(offset,n){const b=new Uint8Array(n);let k=0;while(k<n){const q=readSync(fd,b,k,n-k,offset+BigInt(k));if(!q) break;k+=q}return b.subarray(0,k)}};
    const tracks=[];
    for(const ch of channels) {
      const t=JSON.parse(inspect_record(source,size,r.start??0,r.count,ch));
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
  let raw;
  if(process.argv.length>3) throw Error('Usage: node tools/analyze.mjs [job.json]');
  if(process.argv[2]) raw=await readFile(process.argv[2], 'utf8');
  else { const parts=[];let size=0;for await(const s of process.stdin){size+=s.length;if(size>33554432)throw Error('job exceeds 32 MiB');parts.push(s)}raw=Buffer.concat(parts).toString('utf8') }
  const {analyze}=await import(pathToFileURL(path.join(root,'_build/js/release/build/analysisio/analysisio.js')));
  raw=raw.replace(/^\uFEFF/,'');
  const envelope=JSON.parse(raw);
  if(envelope?.recording) raw=JSON.stringify(await recordingJob(envelope,process.argv[2]?path.dirname(path.resolve(process.argv[2])):process.cwd()));
  const result=JSON.parse(analyze(raw));
  if(!result.ok)throw Error(result.error);
  console.log(JSON.stringify(result.result));
} catch(e) {console.error(e.message);process.exitCode=1}

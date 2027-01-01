/** Bounded UTF-8 CSV source for the compiled MoonBit streaming analyzer.
 * The first column is an absolute time, followed by simultaneous observations.
 * Only empty fields denote invalid samples. Never coerce an empty cell to zero.
 */
import { createReadStream } from 'node:fs';
import { createHash } from 'node:crypto';
import { performance } from 'node:perf_hooks';
import { start_stream, push_stream, finish_stream } from '../_build/js/release/build/tools/stream_host/stream_host.js';

const numeric = /^[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?$/;
function parseNumber(field, label) {
  if (!numeric.test(field) || !Number.isFinite(Number(field))) throw Error('Invalid number for ' + label);
  return Number(field);
}
function argumentsFor(args) {
  const names = ['fs','epoch','frame','hop','nfft','nw','k','block','tolerance','expected-ticks'];
  const opts = {};
  for (let i=0; i<args.length; i+=2) {
    const name = args[i].slice(2);
    if (!args[i].startsWith('--') || !names.includes(name) || Object.hasOwn(opts,name) || i+1===args.length)
      throw Error('Unknown, duplicated or incomplete argument ' + args[i]);
    opts[name] = parseNumber(args[i+1], name);
  }
  for (const key of ['fs','epoch','frame','hop','nfft','nw','k','block']) {
    if (opts[key] === undefined) throw Error('Missing --' + key);
  }
  opts.tolerance ??= 1e-6 / opts.fs;
  return opts;
}

async function* lines(source, hash) {
  const decoder = new TextDecoder('utf-8', {fatal:true});
  let carry = '';
  const limit = 8192;
  for await (const bytes of source) {
    hash.update(bytes);
    carry += decoder.decode(bytes, {stream:true});
    let start = 0;
    for (;;) {
      const end = carry.indexOf('\n',start);
      if (end===-1) break;
      if (end-start>limit) throw Error('CSV line longer than 8192 characters');
      yield carry.slice(start,end).replace(/\r$/,'');
      start = end+1;
    }
    carry=carry.slice(start);
    if (carry.length>limit) throw Error('CSV line longer than 8192 characters');
  }
  carry+=decoder.decode();
  if (carry) yield carry.replace(/\r$/,'');
}
function unpack(raw) {
  const data = JSON.parse(raw);
  if (data.error) throw Error(data.error);
  return data;
}

async function main() {
  const [file, ...options] = process.argv.slice(2);
  if (!file) throw Error('Usage: node tools/stream.mjs FILE --fs RATE --epoch T0 --frame N --hop H --nfft L --nw NW --k K --block ROWS');
  const config = argumentsFor(options);
  const expected = config['expected-ticks'];
  delete config['expected-ticks'];
  if (expected !== undefined && (!Number.isSafeInteger(expected) || expected<0)) throw Error('Invalid expected length');
  const started = performance.now();
  const hash = createHash('sha256');
  let columns, block, lineNo = 0, cancelled=false;
  const reset = () => ({times:[],channels:columns.map(()=>[]),valid:[]});
  const interrupt = () => { cancelled=true; };
  process.on('SIGINT', interrupt);
  const source = createReadStream(file,{highWaterMark:32768});
  try {
    for await (const line of lines(source,hash)) {
      if (cancelled) break;
      lineNo++;
      const cells=line.split(',').map(v=>v.trim());
      if (lineNo===1) {
        columns=cells.slice(1);
        if (cells[0]!=='time' || columns.length<2 || columns.length>32 ||
            new Set(cells).size!==cells.length || columns.some(c=>!c || /["\r]/.test(c))) {
          throw Error('Expected time and 2..32 unique numeric channel names');
        }
        config.channels=columns.length;
        unpack(start_stream(JSON.stringify(config)));
        block=reset();
        continue;
      }
      if (cells.length!==columns.length+1) throw Error('Wrong column count at row '+lineNo);
      block.times.push(parseNumber(cells[0],'time at row '+lineNo));
      let valid=true;
      for (let c=0;c<columns.length;c++) {
        const field=cells[c+1];
        if (field==='') valid=false;
        block.channels[c].push(field==='' ? 0 : parseNumber(field,columns[c]+' at row '+lineNo));
      }
      block.valid.push(valid);
      if (block.times.length===config.block) {
        unpack(push_stream(JSON.stringify(block)));
        block=reset();
      }
    }
    if (!block || (!cancelled && lineNo<2)) throw Error('No measurement rows');
    if (!cancelled && block.times.length) unpack(push_stream(JSON.stringify(block)));
    const result=unpack(finish_stream(cancelled));
    if (!cancelled && expected!==undefined && result.report.ticks!==expected)
      throw Error('Truncated or extra input: expected '+expected+' ticks, got '+result.report.ticks);
    result.columns=columns;
    result.source_sha256=cancelled ? null : hash.digest('hex');
    result.elapsed_ms=performance.now()-started;
    result.peak_rss_bytes=process.resourceUsage().maxRSS*1024;
    console.log(JSON.stringify(result));
    if (cancelled) process.exitCode=130;
  } finally {
    source.destroy();
    process.off('SIGINT',interrupt);
  }
}
main().catch(err=>{console.error(err.message);process.exitCode=1});

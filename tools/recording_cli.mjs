/** Read interleaved capture ranges with the MoonBit recording package.
 * Build once: moon build --release --target js tools/recording_host
 * Usage: node tools/recording_cli.mjs input.wav [start count channel [output.wav]]
 */
import fs from 'node:fs'
import path from 'node:path'
import { fileURLToPath, pathToFileURL } from 'node:url'

const root=path.resolve(path.dirname(fileURLToPath(import.meta.url)),'..')
function integer(s) {
  if(!/^(0|[1-9][0-9]*)$/.test(s)) throw Error('Expected a nonnegative frame/channel number')
  const n=Number(s)
  if(n>2147483647) throw Error('Frame/channel exceeds Int32')
  return n
}
async function main(){
  const args=process.argv.slice(2)
  const spectrum=args[0]==='--spectrum'
  if(spectrum)args.shift()
  if(spectrum ? ![9,10].includes(args.length) : ![1,4,5].includes(args.length))
    throw Error('Usage: input.wav [start count channel [new-output.wav]] or --spectrum input.wav start count channel width hop NW K nFFT [partnerChannel]')
  const mod=await import(pathToFileURL(path.join(root,'_build/js/release/build/tools/recording_host/recording_host.js')))
  const [start,count,ch]=args.length>1?args.slice(1,4).map(integer):[0,0,0]
  const fd=fs.openSync(args[0],'r')
  try{
    const length=fs.fstatSync(fd,{bigint:true}).size
    const source={read(offset,n){
      const b=new Uint8Array(n)
      let got=0
      while(got<n){
        const step=fs.readSync(fd,b,got,n-got,offset+BigInt(got))
        if(step===0) return b.subarray(0,got)
        got+=step
      }
      return b
    }}
    if(spectrum){
      const [width,hop]=args.slice(4,6).map(integer)
      const nw=Number(args[6]), k=integer(args[7]), nfft=integer(args[8])
      const partner=args.length===10?integer(args[9]):-1
      if(!Number.isFinite(nw)||nw<=0)throw Error('Invalid time-bandwidth product')
      const result=JSON.parse(mod.spectrum_record(source,length,start,count,ch,partner,width,hop,nw,k,nfft))
      if(!result.pass)throw Error(result.error)
      console.log(JSON.stringify(result));return
    }
    const result=JSON.parse(mod.inspect_record(source,length,start,count,ch))
    if(!result.pass) throw Error(result.error)
    if(args.length===5){
      const bytes=mod.extract_record(source,length,start,count)
      if(!bytes.length) throw Error('Slice refused; check frame bounds, metadata, midnight and size limits')
      fs.writeFileSync(args[4],bytes,{flag:'wx'})
    }
    console.log(JSON.stringify(result))
  }finally{fs.closeSync(fd)}
}
main().catch(e=>{console.error(e.message);process.exitCode=1})

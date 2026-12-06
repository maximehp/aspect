// CPU-only packet screen. Run through assets.py in its disposable directory.
import fs from 'node:fs'
import {brotliCompressSync as pack, brotliDecompressSync as unpack, constants} from 'node:zlib'
import {MeshoptEncoder as enc} from './encoder.mjs'
import {MeshoptDecoder as dec} from './decoder.mjs'
await Promise.all([enc.ready, dec.ready])
const compress=x=>pack(x,{params:{[constants.BROTLI_PARAM_QUALITY]:9}})
const read=f=>new Uint8Array(fs.readFileSync(f))
const compressed=f=>compress(read(f)).length
const parts=JSON.parse(fs.readFileSync('parts'))
for (const [key,n] of Object.entries(parts)){
    let files=[], raw=0, vcount=0, ntri=0, worst=[0,0,0]
    for(let j=0;j<n;j++){
        let path=key+j
        const src=new Float32Array(read(path+'v').buffer), ix=new Uint32Array(read(path+'i').buffer)
        const [remap,m]=enc.reorderMesh(ix,true,true)
        const v=new Float32Array(m*8)
        for(let i=0;i<remap.length;i++)if(remap[i]<m)v.set(src.subarray(i*8,i*8+8),8*remap[i])
        const q16=key.endsWith('q'), stride=q16?16:32
        let header=new Float32Array(q16?16:0), data=v
        if(q16){
            header.fill(Infinity,0,8);header.fill(-Infinity,8)
            for(let i=0;i<v.length;i++){
                const k=i%8
                header[k]=Math.min(header[k],v[i]);header[k+8]=Math.max(header[k+8],v[i])
            }
            data=new Uint16Array(v.length)
            const restored=v.map((x,i)=>{
                const k=i%8, lo=header[k], span=header[k+8]-lo
                data[i]=span?Math.round((x-lo)*65535/span):0
                return lo+span*data[i]/65535
            })
            for(let i=0;i<v.length;i+=8){
                const delta=Array.from(v.subarray(i,i+8),(x,j)=>x-restored[i+j])
                worst[0]=Math.max(worst[0],Math.hypot(...delta.slice(0,3)))
                worst[1]=Math.max(worst[1],Math.hypot(...delta.slice(3,6)))
                worst[2]=Math.max(worst[2],...delta.slice(6).map(Math.abs))
            }
        }
        const indexSize=m<=65535?2:4
        const vb=enc.encodeVertexBufferLevel(new Uint8Array(data.buffer),m,stride,3,1)
        const ib=enc.encodeIndexBuffer(new Uint8Array(ix.buffer),ix.length,4)
        const h=new Uint32Array([m,ix.length,stride,indexSize,vb.length])
        files.push({buf:compress(Buffer.concat([new Uint8Array(h.buffer),new Uint8Array(header.buffer),vb,ib])),ix,data})
        raw+=data.byteLength+ix.length*indexSize; vcount+=m;ntri+=ix.length/3
    }
    let durations=[]
    for(let k=0;k<9;k++){
        const started=performance.now()
        for(const {buf,ix,data} of files){
            const b=unpack(buf)
            const [m,l,s,w,p]=new Uint32Array(b.buffer,b.byteOffset,5)
            const o=20+(s===16?64:0)
            const v=new Uint8Array(m*s),i=new Uint8Array(l*w)
            dec.decodeVertexBuffer(v,m,s,b.subarray(o,o+p))
            dec.decodeIndexBuffer(i,l,w,b.subarray(o+p))
            if(!k){
                if(!Buffer.from(v).equals(Buffer.from(data.buffer)))throw Error('vertex decode mismatch')
                const a=w===2?new Uint16Array(i.buffer):new Uint32Array(i.buffer)
                for(let j=0;j<l;j+=3){
                    if(![0,1,2].some(r=>[0,1,2].every(h=>a[j+h]===ix[j+(r+h)%3])))throw Error('index decode')
                }
            }
        }
        if(k>1)durations.push(performance.now()-started)
    }
    console.log(JSON.stringify({key,n,vcount,ntri,raw,bytes:files.reduce((a,f)=>a+f.buf.length+4,0),
        decode_ms:durations.sort((a,b)=>a-b)[3],worst}))
}
for(const file of ['placements','recipe','rest','townmeta'])console.log(file,'raw',read(file).length,'brotli',compressed(file))
console.log('node',process.version, 'brotli',process.versions.brotli)

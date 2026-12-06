import {packet,playerScene} from './packet.mjs'
import {writeFileSync} from 'node:fs'
import {createHash} from 'node:crypto'
const save=(name,obj)=>{
  const bytes=JSON.stringify(obj)+'\n'
  writeFileSync(new URL(name+'.json',import.meta.url),bytes)
  return createHash('sha256').update(bytes).digest('hex')+'  '+name+'.json\n'
}
const unit=v=>v.map(x=>x/Math.hypot(...v))
const cross=([x,y,z],[a,b,c])=>[y*c-z*b,z*a-x*c,x*b-y*a]
function frames(p){
  let seed=0x1894
  const rand=()=>2*((seed=(Math.imul(seed,1664525)+1013904223)>>>0)/4294967296)-1
  return Array.from({length:64},(_,i)=>{
    const kind=i<32?'mixed':i<48?'jump':'disocclusion'
    const [cam,...edit]=Array.from({length:6},(_,k)=>i<32?
      .83*Math.sin(i*(.053+.012*k)+k*1.41):i<48?.97*rand():
      k===0||k===2?(i%2?1:-1)*(1-(i-48)*.018):.88*Math.cos(i*(.17+.031*k)))
    const eye=p.pose.position.map((x,k)=>x+cam*[.49,.064,-.12][k])
    const F=unit(p.pose.target.map((v,k)=>v-eye[k])),R=unit(cross(F,[0,1,0])),U=cross(R,F)
    const s=Math.tan(p.pose.verticalDegrees*Math.PI/360)
    return {basis:[...eye,3840,...F,2160,...R.map(x=>x*s*16/9),0,...U.map(x=>x*s),0],edit,kind,packet:0}
  })
}
let hashes=''
const packets=[],scripts=[]
for(const name of (process.argv.includes('--training')?['rose','lockhouse']:['rose','lockhouse','held1','held2'])){
  const p=packet(name,3840),f=frames(p)
  packets.push(p);scripts.push(f)
  hashes+=save(name,{...p,frames:f,replacements:[]})
  console.log(name,p.rows.length,p.normalization.count)
}
if(packets.length===4){
  hashes+=save('replacement',{...packets[0],replacements:packets.slice(1),frames:scripts[0].map((_,i)=>({...scripts[i%4][i],kind:'replacement',packet:i%4}))})
  writeFileSync(new URL('SHA256SUMS',import.meta.url),hashes)
}

// Re-author every frame, including both sides of each replacement.
import {readFileSync} from 'node:fs'
import {createHash} from 'node:crypto'
import {strict as assert} from 'node:assert'
import {packet,playerScene} from './packet.mjs'
import {prepare} from './geometry.mjs'
const read=name=>readFileSync(new URL(name,import.meta.url))
for(const line of String(read('SHA256SUMS')).trim().split('\n')){
  const [hash,name]=line.split('  '),bytes=read(name)
  assert.equal(createHash('sha256').update(bytes).digest('hex'),hash)
  const {frames,replacements,...base}=JSON.parse(bytes),packets=[base,...replacements]
  for(const p of packets)assert.deepEqual(p,JSON.parse(JSON.stringify(packet(p.scene,3840))))
  assert.equal(frames.length,64)
  let worst=0
  for(const [i,f] of frames.entries()){
    const p=packets[f.packet],edit=Object.fromEntries(p.controls.map((k,j)=>[k,f.edit[j]]))
    const [s,g]=playerScene(p.scene,3840,edit),w=prepare(s,g,false,true)
    const stone=new Set([s.materials.stone,s.materials.cream,s.materials.sand])
    const expected=[[...s.ball.center,s.ball.radius,...s.ball.F,0],...s.panels.map(l=>[...l.p,l.size[0]/2,...l.L,l.size[1]/2]),
      ...p.normalization.retainedOriginalIds.map(j=>{const r=w.rects[j];return [r.k,r.u,r.v,r.h,r.a,r.d,r.b,r.e,...r.rgb,r.mirror?-1:+stone.has(r.rgb)]})]
    assert.equal(w.rects.length,p.normalization.originalSheets)
    for(const [j,row] of p.rows.entries())for(const [k,x] of row.entries()){
      const actual=p.delta.reduce((v,d,t)=>v+d[j][k]*f.edit[t],x)
      worst=Math.max(worst,Math.abs(actual-expected[j][k]))
    }
    assert.equal(f.basis[3],3840);assert.equal(f.basis[7],2160)
    assert(f.basis.every(Number.isFinite)&&f.edit.every(x=>Math.abs(x)<=1))
    if(i){assert(f.edit.every((x,k)=>x!==frames[i-1].edit[k]));assert.notEqual(f.basis[0],frames[i-1].basis[0])}
  }
  assert(worst<1e-11)
  console.log(name,frames.length,'max absolute authored operand difference',worst)
}

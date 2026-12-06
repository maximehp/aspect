// Inspect pre-union geometry and named owners for any canonical frame.
import {readFileSync} from 'node:fs'
import {createHash} from 'node:crypto'
import {playerScene} from './packet.mjs'
const [path,index]=process.argv.slice(2),bytes=readFileSync(path),doc=JSON.parse(bytes)
const frame=doc.frames[Number(index)],p=[doc,...doc.replacements][frame.packet]
const edit=Object.fromEntries(p.controls.map((k,j)=>[k,frame.edit[j]]))
const [s,f]=playerScene(p.scene,p.width,edit)
const rectangles=s.rectangles.map(({plane,at,box:[a,b,d,e],mat,move},owner)=>{
  const dx=f[move]??0
  return {owner,plane,at,box:[a+dx,b+dx,d,e],mat,...(move?{move,dx}:{})}
})
console.log(JSON.stringify({input:createHash('sha256').update(bytes).digest('hex'),frame:Number(index),
  scene:p.scene,width:p.width,height:p.height,basis:frame.basis,edit,materials:{...s.materials,...f.materials},
  jointFinish:['stone','cream','sand'].filter(k=>k in s.materials),mirrorMaterials:s.mirrorMaterials,
  ball:s.ball,panels:s.panels,rectangles},null,2))

import {prepare} from './geometry.mjs'
import {atrium,lockhouse} from './training.mjs'
import {gallery} from './unseen.mjs'
export function playerScene(name,width,{power=0,...edit}={}){
  const pair=({rose:atrium,lockhouse,held1:gallery(false),held2:gallery(true)})[name](width,edit)
  const key=pair[0].panels[0]
  key.L=key.L.map(v=>v*(1+power))
  return pair
}
const controls=['lamp','slats','orb','coating','power']
function author(scene,width,edit){
  const [s,f]=playerScene(scene,width,edit),w=prepare(s,f,false,true)
  const stone=new Set([s.materials.stone,s.materials.cream,s.materials.sand])
  const rows=[[...s.ball.center,s.ball.radius,...s.ball.F,0],
    ...s.panels.map(l=>[...l.p,l.size[0]/2,...l.L,l.size[1]/2]),
    ...w.rects.map(r=>{
      if(r.s!==0||r.c!==1)throw Error('axis sheets only')
      return [r.k,r.u,r.v,r.h,r.a,r.d,r.b,r.e,...r.rgb,r.mirror?-1:+stone.has(r.rgb)]
    })]
  if(!rows.flat().every(Number.isFinite))throw Error('physical operands')
  // Never use union simplification to excuse an unrepresentable authored face.
  for(const {box:[a,b,d,e],move} of s.rectangles){
    const shift=f[move]??0
    if(!(Math.fround(a+shift)<Math.fround(b+shift)&&Math.fround(d)<Math.fround(e)))
      throw Error('collapsed authored sheet')
  }
  return {s,f,w,rows}
}

function adjacent(a,b){
  if(!(a<b&&Number.isFinite(a)&&Number.isFinite(b)))return false
  const bits=new DataView(new ArrayBuffer(8))
  bits.setFloat64(0,a===0?0:a)
  bits.setBigUint64(0,bits.getBigUint64(0)+(a<0?-1n:1n))
  return bits.getFloat64(0)===b
}

// Require a union fragment cut from a wider stationary authored face and
// an actual second authored boundary at the cut. Never infer a disposable
// face from its area alone. The earlier float winner is checked separately.
function seamOwners(s,f,w,id,j,cut){
  const r=w.rects[id],box=[r.a,r.b,r.d,r.e],a=j===4?0:2,b=2-a
  if(r.mirror)return null
  const mats={...s.materials,...f.materials}
  const same=q=>q.plane==='xyz'[r.k]&&q.at===r.h&&!q.move&&!q.angle&&
    !s.mirrorMaterials.includes(q.mat)&&mats[q.mat]===r.rgb
  const spanning=s.rectangles.findIndex(q=>same(q)&&q.box[a]<=box[a]&&q.box[a+1]>=box[a+1]&&
    q.box[a]<cut&&cut<q.box[a+1]&&q.box[b]<=box[b]&&q.box[b+1]>=box[b+1])
  const boundary=s.rectangles.findIndex(q=>same(q)&&(q.box[a]===cut||q.box[a+1]===cut)&&
    q.box[b]<=box[b+1]&&q.box[b+1]>=box[b])
  return spanning>=0&&boundary>=0?{spanning,boundary}:null
}

// An affine width has its minimum at a box corner. On moving axes reserve
// more than both endpoint conversion errors and binary64 binding roundoff.
// Static thin intervals are judged by their actual float endpoints.
function representable(row,delta,i,j){
  const a=row[j],b=row[j+2]
  let min=b-a,magnitude=Math.max(Math.abs(a),Math.abs(b)),moving=false
  for(const d of delta){
    const x=d[i][j],y=d[i][j+2]
    moving||=x!==0||y!==0
    min-=Math.abs(y-x)
    magnitude+=Math.max(Math.abs(x),Math.abs(y))
  }
  return Number.isFinite(magnitude)&&Math.fround(a)<Math.fround(b)&&
    (!moving||min>4*Math.max(2**-126,magnitude)*2**-23)
}

export function normalize({s,f,w,rows},delta){
  const first=1+s.panels.length,keep=[],removed=[]
  const fixed=i=>delta.every(d=>d[i].every(x=>x===0))
  for(let i=first;i<rows.length;i++){
    const r=rows[i],id=i-first
    if(representable(r,delta,i,4)&&representable(r,delta,i,5)){keep.push(i);continue}
    const axis=representable(r,delta,i,4)?5:4,other=9-axis
    // Require an earlier retained, identically coated coplanar closed edge.
    // The legacy float intersection tie already selects that sheet. All
    // coefficients of both sheets must vanish over the full control box.
    const cover=keep.find(j=>{
      const q=rows[j]
      return fixed(j)&&[0,1,2,3,8,9,10,11].every(k=>q[k]===r[k])&&
        (q[axis+2]===r[axis]||q[axis]===r[axis+2])&&
        q[other]<=r[other]&&q[other+2]>=r[other+2]
    })
    const cut=cover===undefined?null:rows[cover][axis+2]===r[axis]?r[axis]:r[axis+2]
    const owners=cut===null?null:seamOwners(s,f,w,id,axis,cut)
    if(!owners||!fixed(i)||!adjacent(r[axis],r[axis+2])||
       Math.fround(r[axis])!==Math.fround(r[axis+2])||!representable(r,delta,i,other))
      throw Error('unrepresentable sheet across edits '+id+' '+JSON.stringify(r))
    const area=(r[6]-r[4])*(r[7]-r[5])
    removed.push({sheet:id,coveredBy:cover-first,owners,axis:axis===4?'u':'v',row:r,area})
  }
  const select=a=>a.slice(0,first).concat(keep.map(i=>a[i]))
  return {rows:select(rows),delta:delta.map(select),normalization:{
    rule:'static-covered-adjacent-seam-v1',originalSheets:rows.length-first,
    retainedOriginalIds:keep.map(i=>i-first),removed,count:removed.length,
    removedAreaM2:removed.reduce((a,r)=>a+r.area,0),
    uncertainty:'One-sided binary64 support removed. No radiance, tie or motion error bound.'}}
}

export function packet(scene,width,fresh=false){
  if(!['rose','lockhouse','held1','held2'].includes(scene)||
     !Number.isInteger(width)||width<16||width>3840||width%16)throw Error('arguments')
  const base=author(scene,width,{}),{s,w,rows}=base,height=s.height
  const delta=controls.map(key=>{
    const other=author(scene,width,{[key]:1}).rows
    if(other.length!==rows.length)throw Error('changing topology')
    return rows.map((r,i)=>r.map((x,j)=>other[i][j]-x))
  })
  // Check the original union before removing anything. Require exact
  // recurrence for the removed and covering rows at every witness.
  const normalized=normalize(base,delta)
  const fixed=new Set(normalized.normalization.removed.flatMap(r=>[r.sheet,r.coveredBy]))
  for(const values of [...controls.map((_,i)=>controls.map((_,j)=>i===j?-1:0)),
      [-.71,.37,-.24,.58,.42],[1,-1,1,-1,-1],...controls.map((_,i)=>controls.map((_,j)=>+(i===j)))]){
    const other=author(scene,width,Object.fromEntries(controls.map((k,i)=>[k,values[i]]))).rows
    if(other.length!==rows.length||rows.some((r,i)=>r.length!==other[i].length||
      r.some((v,j)=>Math.abs(other[i][j]-delta.reduce((x,d,k)=>x+d[i][j]*values[k],v))>
        (fixed.has(i-1-s.panels.length)?0:1e-11))))
      throw Error('unsupported authored change')
  }
  const basis=[...w.eye,width,...w.F,height,...w.R.map(x=>x*w.scale*w.aspect),0,...w.U.map(x=>x*w.scale),0]
  const pose={position:w.eye,target:s.target,verticalDegrees:s.verticalDegrees}
  return {scene,width,height,basis,pose,fresh,prepVersion:1,panels:s.panels.length,controls,...normalized}
}


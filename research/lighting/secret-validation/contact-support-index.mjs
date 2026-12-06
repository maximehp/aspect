// Compile exact world-plane predicates over binary64 positions into the existing ordered rectangle index.
import {exact,roundedNumber,subQ} from '../../../src/authored-scalar.js';
import {dot,sub} from '../../../src/cpu-geometry.js';
import {orderedRectangleTable,bindOrderedRectangles,after} from './sheet-chart-index.mjs';
import {geometrySignature} from './finite-receiver-register.mjs';
function threshold(row,sg=1n,strict=false){
 const v=row.map(x=>BigInt(x)*sg),active=[0,1,2].filter(k=>v[k]!==0n);
 if(active.length!==1)return null;
 const k=active[0],q=exact({n:-v[3],d:v[k]}),near=roundedNumber(q),low=subQ(exact(near),q).n;
 // Upper limits are exclusive. This preserves a strict physical trace even if
 // the exact rational root lies strictly between two representable world positions.
 const ceil=low<0n?after(near):near,above=low<=0n?after(near):near;
 return [k,v[k]>0n?0:1,v[k]>0n?(strict?above:ceil):(strict?ceil:above)];
}
function rectangle(rows,axes){
 const a=[-Infinity,Infinity,-Infinity,Infinity];
 for(const r of rows){if(!r)return null;const [k,s,v]=r,i=axes.indexOf(k);if(i<0)return null;
  const j=2*i+s;a[j]=s?Math.min(a[j],v):Math.max(a[j],v);
 }
 return a.every(Number.isFinite)?a:null;
}
const valid=r=>r[0]<r[1]&&r[2]<r[3];
const intersect=(a,b)=>[Math.max(a[0],b[0]),Math.min(a[1],b[1]),Math.max(a[2],b[2]),Math.min(a[3],b[3])];
function subtract(a,b){
 const q=intersect(a,b);if(!valid(q))return [a];
 return [[a[0],q[0],a[2],a[3]],[q[1],a[1],a[2],a[3]],[q[0],q[1],a[2],q[2]],[q[0],q[1],q[3],a[3]]].filter(valid);
}
function worldSide(s){
 const forms=s.features.map(r=>threshold(r));if(forms.includes(null))return null;
 const axes=[...new Set(forms.map(r=>r[0]))];if(axes.length!==2)return null;
 const cuts=s.apertures?.map(a=>rectangle(a.map(r=>threshold(r,1n,s.exclude_interior)),axes));
 if(cuts?.includes(null))return null;
 const rects=[];
 for(const [i,c] of s.cells.entries()){
  if(c.dead)continue;
  const a=rectangle(c.lines.map((j,k)=>threshold(s.features[j],k%2?-1n:1n)),axes);
  if(!a)return null;
  let pieces=[a];
  if(c.apertures){
   if(s.exclude_interior){for(const j of c.apertures)pieces=pieces.flatMap(r=>subtract(r,cuts[j]));}
   else pieces=c.apertures.map(j=>intersect(a,cuts[j]));
  }
  for(const r of pieces.filter(valid))rects.push([...r,i]);
 }
 return {id:s.id,sign:s.sign,axes,table:orderedRectangleTable(rects)};
}
export function compactSupport(raw){
 const sides=[],fallback=[];
 for(const side of raw.program){const compact=worldSide(side);if(compact)sides.push(compact);else fallback.push(side);}
 return {geometry:raw.geometry,live:raw.live,sides,fallback};
}
export function bindSupportIndex(program,P,F){
 if(program.geometry!==geometrySignature(P.room)||String(program.live)!==String(P.live))throw Error('Different contact geometry');
 const sides=new Map();
 for(const s of program.sides){
  const cells=P.charts.filter(c=>c.owner===s.id&&c.sign===s.sign);
  // The outer field authenticates the full chart packet with its original SHA-256.
  if(s.table.rows.some(r=>r.ids.some(i=>i < -1||i>=cells.length||(i>=0&&cells[i].dead))))throw Error('Missing live material chart');
  sides.set(2*s.id+Number(s.sign<0),{read:bindOrderedRectangles(s.table,cells),axes:s.axes});
 }
 return (i,p,n)=>{
  const f=F.w.faces[i],s=f&&sides.get(2*i+Number(dot(n,f.normal)<=0));
  if(!s)return F.locate(i,p,n);
  const c=s.read(p[s.axes[0]],p[s.axes[1]]);if(!c)return null;
  const [a,b,d,e]=c.bounds,v=sub(p,f.center),clip=x=>Math.max(-1,Math.min(1,x));
  const h=[c,clip((2*dot(f.dualU,v)-a-b)/(b-a)),clip((2*dot(f.dualV,v)-d-e)/(e-d))];h.surface=[p,n];return h;
 };
}

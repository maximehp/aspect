// Closed rectangular-aperture basis in the receiver's material coordinates.
// The angular integral was eliminated before the frozen field is published.
import {coverageScale} from './angular-coverage.mjs';
import {dot,sub} from '../../../../src/cpu-geometry.js';
const pi=Math.PI;
const ph=(x,y)=>(x/Math.hypot(1,x)*Math.atan(y/Math.hypot(1,x))+y/Math.hypot(1,y)*Math.atan(x/Math.hypot(1,y)))/(2*pi);
export function apertureShape(pair,x,y){
 const a=pair.rows[0],b=pair.rows[1],u=a[0]+a[1]*x+a[2]*y,v=b[0]+b[1]*x+b[2]*y,wu=a[3],wv=b[3];
 return ph(u+wu,v+wv)-ph(u-wu,v+wv)-ph(u+wu,v-wv)+ph(u-wu,v-wv);
}
export function aperturePairs(w,P){
 const sides=new Map();
 for(const d of P.overlapPatches??[]){
  const key=2*d.owner+Number(d.sign<0);if(sides.has(key))continue;
  const f=w.faces[d.owner],pairs=[];
  for(const [id,g] of w.faces.entries()){
   if(id===d.owner||Math.abs(dot(f.normal,g.normal))<1-1e-11)continue;
   const U=Math.hypot(...g.axisU),V=Math.hypot(...g.axisV);
   if(Math.abs(dot(g.axisU,g.axisV))>1e-10*U*V)continue;
   const off=sub(g.center,f.center),h=dot(off,f.normal)*d.sign;
   if(h<1e-7||h>.3*Math.min(U,V,Math.hypot(...f.axisU),Math.hypot(...f.axisV)))continue;
   if([f.dualU,f.dualV].some(a=>Math.abs(dot(a,off))>1+Math.abs(dot(a,g.axisU))+Math.abs(dot(a,g.axisV))))continue;
   const rows=[g.axisU,g.axisV].map((t,j)=>{const len=j?V:U,n=t.map(x=>x/len/h);return [dot(off,n),-dot(f.axisU,n),-dot(f.axisV,n),len/h];});
   pairs.push({owner:d.owner,sign:d.sign,donor:id,h,rows});
  }
  sides.set(key,pairs.sort((a,b)=>a.h-b.h)[0]);
 }
 return sides;
}
function cheb(x){return [1,x,2*x*x-1,x*(4*x*x-3)];}
export function evalShape(terms,u,v){const a=cheb(u),b=cheb(v);let z=0,j=0;for(const x of a)for(const y of b)z+=x*y*terms[j++];return z;}
export function bindShapes(P){
 if(!P.apertureShapes)return null;
 const {patches,pairs}=P.apertureShapes,map=new Map(patches.map(p=>[p.id,p]));
 return function added(c,u,v,stencil){
  if(c.overlapId==null)return [0,0,0];
  const [l,r,b,t]=c.bounds,x=(l+r+(r-l)*u)/2,y=(b+t+(t-b)*v)/2,acc=[0,0,0],m=new Map();
  const add=(g,w)=>{
   const s=map.get(g.overlapId);if(!s)return;
   const [a,b,d,e]=P.overlapPatches[g.overlapId].bounds;
   if(!m.has(s.pair))m.set(s.pair,apertureShape(pairs[s.pair],x,y));
   const z=w*(m.get(s.pair)-evalShape(s.poly,(2*x-a-b)/(b-a),(2*y-d-e)/(e-d)));
   for(let k=0;k<3;k++)acc[k]+=z*s.amp[k]*(s.coverage?coverageScale(s,m.get(s.pair),k):1);
  };
  if(stencil)for(const [g,,,w] of stencil)add(g,w);else add(c,1);
  return acc;
 };
}

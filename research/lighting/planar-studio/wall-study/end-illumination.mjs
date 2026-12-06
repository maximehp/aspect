// Constant and linear directional radiances integrate to the finite donor
// mass and its cosine-weighted direction. The complement supplies the rest.
import {dot,sub} from '../../../../src/cpu-geometry.js';
import {roundedCone} from './finite-rounded-angle.mjs';import {closePrisms} from './prism-field.mjs';import {fiberComponents} from './fiber-material.mjs';
const smooth=x=>x<=0?0:x>=1?1:x**3*(10-15*x+6*x*x),clamp=x=>Math.max(0,Math.min(1,x));
export function endPairs(w){
 return closePrisms(w).flatMap(q=>[-1,1].map(sg=>({id:q.id,other:q.other,axis:q.ax,sg})));
}
export function endGeometry(w,q,p,n,blockedByFiber=0){
 const f=w.shapes[q.id],g=w.shapes[q.other],R=f.radius,axis=f.axes[q.axis],u=(q.axis+1)%3,v=(q.axis+2)%3,d=sub(p,f.center),z=q.sg*dot(d,axis)-(f.halfSize[q.axis]-R),end=smooth((z+3*R)/(3*R));
 if(end<=0||blockedByFiber>=1-1e-12)return null;
 const eg=sub(p,g.center),dg=Math.hypot(...g.axes.map((a,k)=>Math.max(0,Math.abs(dot(eg,a))-g.halfSize[k]+g.radius)))-g.radius,dist=smooth(1-Math.max(0,dg)/(3.5*(R+g.radius)));
 if(!dist||dg< -1e-8)return null;
 const cone=roundedCone(g,p,n,true),M=clamp(cone.mass),chance=smooth((M-.035)/.4),gate=end*dist*chance*(1-blockedByFiber);
 if(gate<1e-12)return null;
 const x=clamp((1+dot(d,f.axes[u])/f.halfSize[u])/2),y=clamp((1+dot(d,f.axes[v])/f.halfSize[v])/2),meridian=clamp(q.sg*dot(n,axis)),op=[];
 const bn=a=>[(1-a)**2,2*a*(1-a),a*a];
 for(const i of bn(x))for(const j of bn(y))for(const k of [1-meridian,meridian])op.push(i*j*k);
 const orient=[axis,f.axes[u],f.axes[v]],D=orient.map(a=>dot(a,cone.first)),N=orient.map(a=>2*dot(a,n)/3);
 const sectors=[[M,D],[1-M,N.map((v,k)=>v-D[k])]].map(([m,first])=>[m,...first]);
 return {q,op,sectors,gate,M,dg,z};
}
export function endValue(a,coeff,sector){
 const sum=[0,0,0];for(let s=sector??0;s<=(sector??1);s++)for(let i=0;i<a.op.length;i++)for(let k=0;k<4;k++){
  const c=coeff[s][i*4+k],w=a.op[i]*a.sectors[s][k];for(let j=0;j<3;j++)sum[j]+=w*c[j];
 }return sum;
}
export function endSupport(P,w,position){
 const by=new Map(),fiber=P.fiberFields?.length?fiberComponents(P.fiberFields,w):null;
 for(const [j,q]of (P.endFields??[]).entries()){if(!by.has(q.id))by.set(q.id,[]);by.get(q.id).push([j,q]);}
 return (c,u,v)=>{
  const list=by.get(c.owner);if(!list)return null;const [p,n]=position(w,c,u,v),protect=fiber?.(c.owner,p,n)?.gate??0;let best=null;
  for(const [j,q]of list){const a=endGeometry(w,q,p,n,protect);if(a&&(!best||a.gate>best.gate))best={...a,index:j};}return best;
 };
}
export function sectorChanges(a,base){
 return [0,1].map(s=>{const sum=endValue(a,a.q.coeff,s),m=a.sectors[s][0];return sum.map((v,k)=>a.q.gain*a.gate*(v-m*base[k]));});
}
export function bindEndFields(P,w,position){
 if(!P.endFields?.length)return null;const pick=endSupport(P,w,position);
 return (c,u,v,base)=>{
  const a=pick(c,u,v);if(!a)return base;
  if(a.q.sectorGains){const g=a.q.sectorGains,d=sectorChanges(a,base);return base.map((v,k)=>v+g[0][k]*d[0][k]+g[1][k]*d[1][k]);}
  const value=endValue(a,a.q.coeff);return base.map((x,k)=>x+a.gate*a.q.gain*(value[k]-x));
 };
}

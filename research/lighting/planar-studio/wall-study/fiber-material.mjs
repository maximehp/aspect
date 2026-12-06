// Surface-of-section arclength on an offset rectangular core. Optical support
// is aware of both the physical intersection and the finite rounded ends.
import {roundedCone} from './finite-rounded-angle.mjs';
import {sub,dot,unit} from '../../../../src/cpu-geometry.js';
const half=Math.PI/2,mod=(x,L)=>(x%L+L)%L;
export function sectionCoordinate(f,p){
 const d=sub(p,f.center),x=dot(d,f.U),y=dot(d,f.V),z=dot(d,f.axis);
 const da=Math.max(0,Math.abs(z)-f.extent);
 if(da>=f.R)return null;
 const r=Math.sqrt((f.R-da)*(f.R+da)),a=f.a,b=f.b,L=4*(a+b)+4*half*r;
 const dx=Math.max(0,Math.abs(x)-a),dy=Math.max(0,Math.abs(y)-b);
 let length;
 if(dx>1e-13&&dy>1e-13){
  const angle=Math.atan2(dy,dx);
  if(x>=0&&y<0)length=2*a+r*(half-angle);
  if(x>=0&&y>=0)length=2*a+2*b+r*(half+angle);
  if(x<0&&y>=0)length=4*a+2*b+r*(3*half-angle);
  if(x<0&&y<0)length=4*a+4*b+r*(3*half+angle);
 }else if(dy>=dx)length=y<0?x+a:3*a+2*b+2*half*r-x;
 else length=x>0?2*a+half*r+b+y:4*a+3*b+3*half*r-y;
 return {u:length/L,L,z};
}
const smooth=x=>x<=0?0:x>=1?1:x*x*x*(10+x*(-15+6*x));
function span(list,t){let a=0,b=list.length-1;while(a<b){const m=(a+b)>>1;if(t>list[m].r)a=m+1;else b=m;}return list[a];}
function linear(a,b,q){return a+(b-a)*q;}
export const fiberTerms=12;
export function fiberDimension(mode){return mode==='angular'?41:mode?33:12;}
export function fiberComponents(edges,w){
 const by=new Map();for(const [j,e]of edges.entries())for(const [k,id]of e.ids.entries()){
  if(!by.has(id))by.set(id,[]);by.get(id).push({e,j,k});
 }
 return (id,p,n)=>{
  const found=by.get(id);if(!found)return null;
  let best=null;
  for(const {e,j,k}of found){
   const t=dot(sub(p,e.origin),e.axis);
   if(t<=e.l||t>=e.r)continue;
   const f=e.frames[k],sec=sectionCoordinate(f,p);if(!sec)continue;
   const g=span(e.geometry,t),u=(t-g.l)/(g.r-g.l),a=g.left[k],b=g.right[k];
   const origin=linear(a[0],b[0],u),normalScale=linear(a[1],b[1],u),width=linear(a[2],b[2],u);
   let rel=(sec.u-origin)*e.dir[k];rel-=Math.floor(rel+1e-9);
   const s=Math.max(0,rel)*sec.L,h=s*normalScale,z=s/width;if(z>=1||h<0)continue;
   const end=Math.min(t-e.l,e.r-t),gate=(1-smooth(z))*end*end/(end*end+4*h*h);
   if(best&&best.gate>=gate)continue;
   const v=span(e.traces,t),w=(t-v.l)/(v.r-v.l),trace=v.left[k].map((a,c)=>linear(a,v.right[k][c],w));
   // Smooth genuine boundary jumps across their projected angular width.
   for(const jump of e.jumps){
    const X=t-jump.t,angle=.5+Math.atan2(X,Math.max(h*jump.scale,1e-18))/Math.PI,delta=angle-(X>=0?1:0);
    for(let c=0;c<3;c++)trace[c]+=delta*jump.value[k][c];
   }
   const ax=2*(t-e.l)/(e.r-e.l)-1,vz=Math.sqrt(Math.max(0,z)),terms=[];
   for(const x of [1,ax,2*ax*ax-1,4*ax**3-3*ax])for(const y of [vz,z,z*vz])terms.push(gate*x*y);
   best={block:2*j+k,trace,terms,gate,h,z,e,g,u,k,ax,vz};
  }
  if(best?.e.angular){
   const {e,g,u,k,ax,vz,z,gate,terms}=best,normal=s=>unit(g.left[s].slice(3).map((v,i)=>linear(v,g.right[s][3+i],u))),nr=normal(k),no=normal(1-k);
   const dn=sub(n,nr),F=e.frames[k],axes=[F.axis,F.U,F.V],meridian=dot(nr,e.axis)+dot(no,e.axis);
   // Angular rotation and escape enter separately. At the limiting wedge,
   // the vector area of the opposing tangent domain is pi*(nr-no)/2.
   const derivatives=axes.map(v=>dot(dn,v)),cap=Math.abs(meridian),raw=[...derivatives,cap*vz,meridian*vz,cap*z,meridian*z];
   for(const v of [1,ax,vz])for(const x of raw)terms.push(gate*v*x);
   if(e.angular==='angular'){
    const omega=roundedCone(w.shapes[e.ids[1-k]],p,n),atZero=sub(nr,no).map(x=>x/2),du=sub(omega.area.map(v=>v/Math.PI),atZero);
    const projected=omega.mass-(1-dot(nr,no))/2;
    for(const v of [1,ax])for(const x of [projected,...axes.map(a=>dot(du,a))])terms.push(gate*v*x);
   }
  }
  return best;
 };
}
export function bindFiberFields(P,w,position){
 const edges=P.fiberFields;if(!edges?.length)return null;
 const evaluate=fiberComponents(edges,w),owners=new Set(edges.flatMap(e=>e.ids));
 return (c,u,v,base)=>{
  if(!owners.has(c.owner))return base;
  const a=evaluate(c.owner,...position(w,c,u,v));if(!a)return base;
  const e=edges[a.block>>1],C=e.coeff[a.block%2];
  return base.map((x,k)=>{let y=x+a.gate*(a.trace[k]-x);for(let j=0;j<a.terms.length;j++)y+=a.terms[j]*C[j][k];return y;});
 };
}

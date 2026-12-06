// Exact polar coordinates on the planar side of a sphere/sheet intersection.
// A chart ends on the physical circle or on an existing straight geometric edge.
import {dot,sub} from '../../../../src/cpu-geometry.js';
import {sectorScale,angularMap} from './tangent-angle.mjs';
import {terminators} from './longitude.mjs';
import {contacts} from '../normal-study/circles.mjs';
const tau=2*Math.PI,eps=2e-12;
const angle=(x,y)=>(Math.atan2(y,x)+tau)%tau;
const dot2=(a,b)=>a[0]*b[0]+a[1]*b[1];
const cross=(a,b)=>a[0]*b[1]-a[1]*b[0];
const linear=(a,b,t)=>a+(b-a)*t;
export function radial(edge,t){
 if(typeof edge==='number')return edge;
 const den=edge[1]*Math.cos(t)+edge[2]*Math.sin(t);
 return edge[0]/den;
}
// The apparent limb angle of a sphere varies as the square root of the
// distance from tangency. Only cells sharing the actual circle use this map.
export function ramp(t,side,inverse=false){
 const d=side<0?t:1-t;
 const v=inverse?Math.sqrt(Math.max(0,d)):d*d;
 return side<0?v:1-v;
}
export function latitudeRamp(c,v,inverse=false){
 if(!c.warpBase)return v;
 const [a,b,side]=c.warpBase;
 if(v<a||v>b)return v;
 return a+(b-a)*ramp((v-a)/(b-a),side,inverse);
}
export function wedgeLongitude(z,u,q,inverse=false){
 if(!z.angular)return u;
 const t=(z.a+z.b)/2,gap=q*Math.max(0,radial(z.hi,t)-radial(z.lo,t)),b=sectorScale(z.angular,gap),x=(u+1)/2;
 return 2*(z.angular.end<0?angularMap(x,b,inverse):1-angularMap(1-x,b,inverse))-1;
}
export function polarAt(c,u,v){
 const z=c.polarSheet,local=c.polarLocal??[-1,1,-1,1];
 const U=linear(local[0],local[1],.5*(1+u)),V=linear(local[2],local[3],.5*(1+v)),frac=.5*(1+V),q=z.radialWarp?ramp(frac,z.radialWarp):frac,t=linear(z.a,z.b,.5*(1+wedgeLongitude(z,U,q)));
 const r=linear(radial(z.lo,t),radial(z.hi,t),q),x=r*Math.cos(t),y=r*Math.sin(t);
 return z.origin.map((v,k)=>v+z.B[k][0]*x+z.B[k][1]*y);
}
export function polarPoint(z,u,v){
 const a=u-z.origin[0],b=v-z.origin[1],x=z.inv[0][0]*a+z.inv[0][1]*b,y=z.inv[1][0]*a+z.inv[1][1]*b;
 return [angle(x,y),Math.hypot(x,y)];
}
export function polarCoords(c,point){
 const z=c.polarSheet,[phi,r]=point;
 let t=phi;
 if(r<eps)t=(z.a+z.b)/2;
 if(t<z.a-eps)t+=tau;
 if(t<z.a-eps||t>z.b+eps)return;
 t=Math.min(z.b,Math.max(z.a,t));
 const lo=radial(z.lo,t),hi=radial(z.hi,t);
 const rimTolerance=16*Number.EPSILON*Math.max(1,r,Math.abs(lo),Math.abs(hi));
 if(r<lo-rimTolerance||r>hi+rimTolerance||!Number.isFinite(lo+hi))return;
 const q=hi-lo>eps?(r-lo)/(hi-lo):.5,u=wedgeLongitude(z,2*(t-z.a)/(z.b-z.a)-1,q,true),v=2*(z.radialWarp?ramp(q,z.radialWarp,true):q)-1;
 const [a,b,d,e]=c.polarLocal??[-1,1,-1,1];
 if(u<a-1e-9||u>b+1e-9||v<d-1e-9||v>e+1e-9)return;
 return [2*(u-a)/(b-a)-1,2*(v-d)/(e-d)-1];
}
function sectors(c,geom){
 const {origin,B,inv,radius}=geom,[l,r,b,t]=c.bounds,quad=c.uvQuad??[[l,b],[r,b],[r,t],[l,t]];
 const p=quad.map(q=>inv.map(row=>row[0]*(q[0]-origin[0])+row[1]*(q[1]-origin[1])));
 if(p.reduce((v,a,k)=>v+cross(a,p[(k+1)%4]),0)<0)p.reverse();
 const edges=[],knots=[0,tau,Math.PI/2,Math.PI,1.5*Math.PI,...(geom.terminators??[])];let mind=Infinity,centerInside=true;
 for(let i=0;i<4;i++){
  const a=p[i],b=p[(i+1)%4],e=b.map((v,k)=>v-a[k]),e2=dot2(e,e);
  if(e2<1e-26)continue;
  const t=Math.max(0,Math.min(1,-dot2(a,e)/e2));
  mind=Math.min(mind,Math.hypot(a[0]+t*e[0],a[1]+t*e[1]));
  const n=[-e[1],e[0]],s=dot2(n,a);
  edges.push([s,...n]);if(s>eps)centerInside=false;
  if(Math.hypot(...a)>eps)knots.push(angle(...a));
  const d=dot2(a,e),disc=d*d-e2*(dot2(a,a)-radius**2);
  if(disc<0)continue;
  for(const q of [(-d-Math.sqrt(disc))/e2,(-d+Math.sqrt(disc))/e2])if(q>0&&q<1)knots.push(angle(a[0]+q*e[0],a[1]+q*e[1]));
 }
 if((centerInside?0:mind)>radius-eps||Math.max(...p.map(a=>Math.hypot(...a)))<radius+eps)return [c];
 knots.sort((a,b)=>a-b);const out=[];
 for(let j=1;j<knots.length;j++){
  const a=knots[j-1],b=knots[j];if(b-a<1e-10)continue;
  const mid=(a+b)/2;let lo=0,hi=Infinity,L=0,H,valid=true;
  for(const edge of edges){
   const k=edge[1]*Math.cos(mid)+edge[2]*Math.sin(mid),s=edge[0];
   if(Math.abs(k)<1e-14){if(s>eps)valid=false;continue;}
   if(Math.abs(s)<1e-14){if(k<0)valid=false;continue;}
   const r=s/k;
   if(k>0&&r>lo){lo=r;L=edge;}
   if(k<0&&r<hi){hi=r;H=edge;}
  }
  if(!valid||hi<=lo+eps||!H)continue;
  const bounds=lo+eps<radius&&radius<hi-eps?[L,radius,H]:[L,H];
  for(let j=1;j<bounds.length;j++)out.push({...c,polarSheet:{...geom,a,b,lo:bounds[j-1],hi:bounds[j]}});
 }
 if(!out.length)throw Error('Empty circle partition');
 return out;
}
export function circleSpace(w,P,withTerminator=false){
 const byFace=new Map(),curved=new Set();
 for(let id=w.faces.length;id<w.shapes.length;id++)for(const circle of contacts(w,id)){
  const {face,frame,mu}=circle,sphere=w.shapes[id],f=w.faces[face],d=sub(sphere.center,f.center);
  const origin=[f.dualU,f.dualV].map(n=>dot(n,d)),B=[f.dualU,f.dualV].map(n=>frame.slice(0,2).map(e=>dot(n,e)));
  const det=cross(B[0],B[1]),inv=[[B[1][1]/det,-B[0][1]/det],[-B[1][0]/det,B[0][0]/det]];
  const list=byFace.get(face)??[];list.push({id,origin,B,inv,...(withTerminator?{terminators:terminators(w,id,circle)}:{}),radius:sphere.radius*Math.sqrt(1-mu*mu)});byFace.set(face,list);
 }
 const replacements=new Set(),coeff=[],charts=[];
 for(const c of P.charts){
  const g=byFace.get(c.owner);let children=[c];
  if(!c.dead&&g?.length===1){children=sectors(c,g[0]);if(children[0]!==c){replacements.add(c.owner);curved.add(g[0].id);}}
  for(const k of children)charts.push({...k,old:c.off});
 }
 for(const c of charts){
  c.off=coeff.length/3;const count=c.dead?0:3*(c.degree+1)**2;
  if(replacements.has(c.owner))coeff.push(...new Array(count).fill(0));else coeff.push(...P.coeff.slice(3*c.old,3*c.old+count));
  delete c.old;
 }
 return {field:{...P,charts,coeff},replacements,curved};
}

export function tangentSpace(w,P,parents){
 const cs=new Map();
 for(const id of parents)cs.set(id,contacts(w,id)[0]);
 const coeff=P.coeff.slice(),charts=P.charts.map(parent=>{
  const c={...parent},s=c.polarSheet,k=cs.get(c.owner);
  if(s&&s.lo===s.radius)c.polarSheet={...s,radialWarp:-1};
  if(k&&c.normalFrame&&c.signs[2]===Math.sign(k.mu)){
   const [l,r,a,b]=c.localBounds,mid=(l+r)/2,phi=(mid+1)*Math.PI/4;
   const signed=angle(c.signs[0]*Math.cos(phi),c.signs[1]*Math.sin(phi));
   const h=4/Math.PI*Math.asin(Math.abs(k.mu))-1;
   if(k.arcs.some(([a,b])=>signed>a-1e-10&&signed<b+1e-10)){
    if(Math.abs(h-a)<1e-9)c.warpBase=[a,b,-1];
    if(Math.abs(h-b)<1e-9)c.warpBase=[a,b,1];
   }
  }
  if(k&&!c.dead)coeff.fill(0,3*c.off,3*(c.off+(c.degree+1)**2));
  return c;
 });
 return {...P,charts,coeff};
}

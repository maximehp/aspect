// Second-order separation of the projected point-source limb from its contact circle.
// At a tangent longitude, radial separation = K * deltaPhi^2 + O(deltaPhi^3).
import {dot,sub} from '../../../../src/cpu-geometry.js';
import {contacts} from '../normal-study/circles.mjs';import {terminators} from './longitude.mjs';
const tau=2*Math.PI,clamp=t=>Math.min(1,Math.max(0,t));
function circular(a,b){return Math.abs(Math.atan2(Math.sin(a-b),Math.cos(a-b)));}
// u = (t + t(1+b)/(t+b))/2. Inversion is a quadratic with one nonnegative root.
export function angularMap(x,b,physicalToBasis){
 const t=clamp(x);
 if(t===0||t===1)return t;
 if(physicalToBasis)return .5*(t+t*(1+b)/(t+b));
 const a=1+2*b-2*t,d=Math.sqrt(a*a+8*t*b);
 return a>0?4*t*b/(a+d):.5*(d-a);
}
export function sectorScale(c,gap){return Math.max(1e-10,Math.sqrt(Math.max(0,gap)/c.K)/c.width);}
export function angleAt(c,u,v,inverse=false){
 const z=c.angularBase;if(!z)return u;
 const frac=(u-z.l)/(z.r-z.l);if(frac<0||frac>1)return u;
 const h=z.radius*Math.abs(c.signs[2]*Math.sin((v+1)*Math.PI/4)-z.mu),b=sectorScale(z,h);
 const s=z.end<0?angularMap(frac,b,inverse):1-angularMap(1-frac,b,inverse);
 return z.l+(z.r-z.l)*s;
}
export function attachTangencies(w,P){
 const data=new Map();for(let id=w.faces.length;id<w.shapes.length;id++){
  const c=contacts(w,id)[0];if(!c)continue;const r=w.shapes[id].radius,rr=r*Math.sqrt(1-c.mu*c.mu),D=sub(w.shapes[id].center,w.room.lightPosition);
  const cuts=terminators(w,id,c).map(phi=>{
   const e=c.frame[0].map((v,k)=>-v*Math.sin(phi)+c.frame[1][k]*Math.cos(phi)),X=sub(c.point(phi),w.room.lightPosition);
   return {phi,K:rr*dot(e,D)**2/(2*dot(X,X))};
  }).filter(t=>t.K>r*1e-10);data.set(id,{c,cuts,r});
 }
 const charts=P.charts.map(x=>{
  if(x.dead)return x;const z=x.polarSheet,rec=data.get(z?.id??x.owner);if(!rec)return x;
  let l,r,phis,width;
  if(z?.radialWarp){l=z.a;r=z.b;phis=[l,r];width=r-l;}
  else if(x.warpBase){[l,r]=x.localBounds;phis=[l,r].map(t=>{const p=(t+1)*Math.PI/4;return (Math.atan2(x.signs[1]*Math.sin(p),x.signs[0]*Math.cos(p))+tau)%tau;});width=(r-l)*Math.PI/4;}
  else return x;
  for(let j=0;j<2;j++){const t=rec.cuts.find(v=>circular(v.phi,phis[j])<2e-9);if(!t)continue;
   const shape={l,r,width,end:j?1:-1,K:t.K,radius:rec.r,mu:rec.c.mu};
   return z?{...x,polarSheet:{...z,angular:shape}}:{...x,angularBase:shape};
  }
  return x;
 });
 return {...P,charts};
}

import {dot,sub} from '../../../../src/cpu-geometry.js';
import {restrictPacket} from '../transport-study/restrict.mjs';
import {contacts} from '../normal-study/circles.mjs';
const tau=Math.PI*2;
export function terminators(w,sphere,c){
 if(!w.room.lampRGB.some(v=>v!==0))return [];
 const s=w.shapes[sphere],d=sub(w.room.lightPosition,s.center),[x,y,n]=c.frame,rad=Math.sqrt(1-c.mu**2);
 const A=rad*dot(x,d),B=rad*dot(y,d),rhs=s.radius-c.mu*dot(n,d),m=Math.hypot(A,B);
 if(!m||Math.abs(rhs)>=m)return [];
 const phi=Math.atan2(B,A),q=Math.acos(rhs/m);
 return [phi-q,phi+q].map(t=>(t%tau+tau)%tau).filter(t=>c.arcs.some(([a,b])=>t>=a&&t<=b));
}
export function cutLongitudes(P,w){
 const cuts=new Map();
 for(let id=w.faces.length;id<w.shapes.length;id++){
  const c=contacts(w,id)[0];if(c)cuts.set(id,terminators(w,id,c));
 }
 return restrictPacket(P,c=>{
  if(!c.warpBase)return;
  const l=c.localBounds[0],r=c.localBounds[1],knots=[];
  for(const phi of cuts.get(c.owner)??[]){
   if(Math.sign(Math.cos(phi))!==c.signs[0]||Math.sign(Math.sin(phi))!==c.signs[1])continue;
   const u=4/Math.PI*Math.atan2(Math.abs(Math.sin(phi)),Math.abs(Math.cos(phi)))-1;
   if(u>l+1e-9&&u<r-1e-9)knots.push((2*u-l-r)/(r-l));
  }
  if(knots.length)return {axis:0,knots:knots.sort((a,b)=>a-b)};
 });
}

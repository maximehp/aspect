// Projected cosine mass of a convex rounded cross-section extruded along a line.
// A finite axial end can remove directions from this angular cone.
import {dot,cross,sub,unit} from '../../../../src/cpu-geometry.js';
const pi=Math.PI,tau=2*pi;
function triangle(a,b,c,n){
 let m=0;
 for(const [p,q]of [[a,b],[b,c],[c,a]]){const r=cross(p,q),len=Math.hypot(...r);if(len)m+=dot(n,r)*Math.atan2(len,dot(p,q))/len;}
 return Math.abs(m)/tau;
}
export function prismAngle(s,ax,p,n){
 const A=s.axes[ax],i=(ax+1)%3,j=(ax+2)%3,B=s.axes[i],C=s.axes[j],d=sub(s.center,p),x=dot(d,B),y=dot(d,C),along=dot(d,A),R=s.radius,an=Math.atan2(y,x),h=s.halfSize.map(v=>v-R);
 const dx=Math.max(0,Math.abs(x)-h[i]),dy=Math.max(0,Math.abs(y)-h[j]),gap=Math.hypot(dx,dy)-R,end=h[ax]-Math.abs(along);
 if(gap<0||Math.hypot(x,y)<1e-14)return {mass:1,gap,end,inside:true};
 let lo=Infinity,hi=-Infinity;
 for(const u of [-1,1])for(const v of [-1,1]){
  const a=x+u*h[i],b=y+v*h[j],phi=Math.atan2(b,a)-an,q=an+Math.atan2(Math.sin(phi),Math.cos(phi)),da=Math.asin(Math.min(1,R/Math.hypot(a,b)));
  lo=Math.min(lo,q-da);hi=Math.max(hi,q+da);
 }
 const ar=dot(n,A),br=dot(n,B),cr=dot(n,C);let mass=0;
 if(Math.abs(ar)<1e-8){
  const center=Math.atan2(cr,br),q=Math.round(((lo+hi)/2-center)/tau);
  for(let z=q-1;z<=q+1;z++){
   const zero=center+z*tau,a=Math.max(lo,zero-pi/2),b=Math.min(hi,zero+pi/2);
   if(b>a)mass+=(Math.sin(b-zero)-Math.sin(a-zero))*Math.hypot(br,cr)/2;
  }
 }else{
  const pole=A.map(v=>v*Math.sign(ar)),limb=t=>{
   const d=B.map((v,k)=>v*Math.cos(t)+C[k]*Math.sin(t)),q=dot(n,d);
   return unit(d.map((v,k)=>Math.abs(ar)*v-pole[k]*q));
  };mass=triangle(pole,limb(lo),limb(hi),n);
 }
 return {mass,gap,end,inside:false,lo,hi};
}
export function prismPartners(w,reach=7){
 const pairs=new Map();
 for(const [i,s]of w.shapes.entries())if(s.axes)for(const [j,q]of w.shapes.entries())if(q.axes&&i!==j){
  const a=s.halfSize.indexOf(Math.max(...s.halfSize)),b=q.halfSize.indexOf(Math.max(...q.halfSize));
  if(s.halfSize[a]<3*Math.max(...s.halfSize.filter((_,k)=>k!==a))||q.halfSize[b]<3*Math.max(...q.halfSize.filter((_,k)=>k!==b))||Math.abs(dot(s.axes[a],q.axes[b]))<1-1e-9)continue;
  const d=sub(q.center,s.center),x=dot(d,s.axes[a]),h=Math.hypot(...d.map((v,k)=>v-x*s.axes[a][k])),other=(u,k)=>Math.hypot(...u.halfSize.filter((_,j)=>j!==k));
  if(Math.abs(x)>=s.halfSize[a]+q.halfSize[b]||h>other(s,a)+other(q,b)+reach*Math.max(s.radius,q.radius))continue;
  if(!pairs.has(i))pairs.set(i,[]);pairs.get(i).push({id:j,axis:b,ax:a});
 }return pairs;
}

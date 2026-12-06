// Exact projected mass of each visible flat or circular feature of a rounded
// cross-section. The axial support is the same physical line as prismAngle.
import {dot,cross,sub,unit} from '../../../../src/cpu-geometry.js';
const tau=2*Math.PI;
function mass(lo,hi,an,bn,cn){
 const mid=(lo+hi)/2;
 if(Math.abs(an)<1e-8){
  const phi=Math.atan2(cn,bn),q=Math.round((mid-phi)/tau);let m=0;
  for(let j=q-1;j<=q+1;j++){const n=phi+j*tau,a=Math.max(lo,n-Math.PI/2),b=Math.min(hi,n+Math.PI/2);if(a<b)m+=(Math.sin(b-n)-Math.sin(a-n))*Math.hypot(bn,cn)/2;}
  return m;
 }
 const sign=Math.sign(an),A=[sign,0,0],limb=t=>unit([-sign*(bn*Math.cos(t)+cn*Math.sin(t)),Math.abs(an)*Math.cos(t),Math.abs(an)*Math.sin(t)]),B=limb(lo),C=limb(hi),n=[an,bn,cn];let m=0;
 for(const [p,q]of [[A,B],[B,C],[C,A]]){const e=cross(p,q),l=Math.hypot(...e);if(l)m+=dot(n,e)*Math.atan2(l,dot(p,q))/l;}
 return Math.abs(m)/tau;
}
export function featureMass(s,ax,p,n){
 const i=(ax+1)%3,j=(ax+2)%3,d=sub(p,s.center),B=s.axes[i],C=s.axes[j],x=dot(d,B),y=dot(d,C),a=s.halfSize[i]-s.radius,b=s.halfSize[j]-s.radius,R=s.radius,an=dot(n,s.axes[ax]),bn=dot(n,B),cn=dot(n,C),M=new Float64Array(8);
 if(Math.hypot(Math.max(0,Math.abs(x)-a),Math.max(0,Math.abs(y)-b))<R)return M;
 function interval(u,v,z,w){
  const lo=Math.atan2(v-y,u-x),next=Math.atan2(w-y,z-x),r=Math.atan2(Math.sin(next-lo),Math.cos(next-lo));
  return mass(Math.min(lo,lo+r),Math.max(lo,lo+r),an,bn,cn);
 }
 for(let k=0;k<2;k++){const sign=k?1:-1;
  if(sign*x>a+R)M[k]=interval(sign*(a+R),-b,sign*(a+R),b);
  if(sign*y>b+R)M[k+2]=interval(-a,sign*(b+R),a,sign*(b+R));
 }
 for(let k=0;k<4;k++){const sx=k&1?1:-1,sy=k&2?1:-1,X=sx*a,Y=sy*b,l=sx*(x-X),v=sy*(y-Y),phi=Math.atan2(v,l),alpha=Math.acos(Math.min(1,R/Math.hypot(l,v))),from=Math.max(0,phi-alpha),to=Math.min(Math.PI/2,phi+alpha);
  if(to>from)M[4+k]=interval(X+sx*R*Math.cos(from),Y+sy*R*Math.sin(from),X+sx*R*Math.cos(to),Y+sy*R*Math.sin(to));
 }
 return M;
}

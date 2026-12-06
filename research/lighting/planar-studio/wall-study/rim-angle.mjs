// The apparent side of a joined sheet rotates with atan2(signed offset,
// clearance). On a circular shoulder the clearance is quadratic in tilt.
import {dot,sub} from '../../../../src/cpu-geometry.js';
import {threeHemisphere} from './limb-mass.mjs';
export function rimMass(s,p,n){
 const d=dot(sub(p,s.fcenter),s.n),h=Math.max(0,s.gap-dot(sub(p,s.o),s.e)),r=Math.hypot(d,h);
 if(r<1e-13)return [0,0,.5,.5];
 const sign=d>=0?1:-1,B=s.n.map(v=>sign*v),exit=.5*(1+d/r);
 // A visible ray points into the donor plane and crosses that plane beyond
 // its edge. The intersection of these hemispheres is a spherical lune.
 const step=s.e.map((v,k)=>(Math.abs(d)*v+h*B[k])/r);
 const m=Math.max(0,Math.min(1,threeHemisphere(n,B.map(v=>-v),step)));
 return [sign>0?m:0,sign<0?m:0,(1-m)*exit,(1-m)*(1-exit)];
}
function bernstein(t,n){return n===1?[1-t,t]:n===2?[(1-t)**2,2*t*(1-t),t*t]:[(1-t)**3,3*t*(1-t)**2,3*t*t*(1-t),t**3];}
export function rimDesign(u,v,m,degree){
 const a=bernstein((1+u)/2,degree),b=bernstein((1+v)/2,degree);
 return a.flatMap(x=>b.flatMap(y=>m.map(z=>x*y*z)));
}
function cheb(t,p){const a=[1];if(p)a.push(t);for(let j=2;j<=p;j++)a.push(2*t*a[j-1]-a[j-2]);return a;}
export function bindRimAngles(P,w,position){
 if(!P.rimAngleFields?.length)return null;const fields=new Map(P.rimAngleFields.map(s=>[s.id,s]));
 return (c,u,v)=>{
  const s=fields.get(c.rimAngleId);if(!s)return null;
  const [p,n]=position(w,c,u,v),[l,r,b,t]=c.localBounds??[-1,1,-1,1],[L,R,B,T]=s.bounds;
  const U=(l+r+(r-l)*u-L-R)/(R-L),V=(b+t+(t-b)*v-B-T)/(T-B),M=rimMass(s.pair,p,n);
  const basis=rimDesign(U,V,M,s.degree),out=[0,0,0];let j=0;
  for(const a of basis)for(let k=0;k<3;k++)out[k]+=a*s.coeff[j++];
  if(s.square)for(let k=0;k<3;k++)out[k]=out[k]**2;
  j=0;for(const a of cheb(U,s.oldDegree))for(const b of cheb(V,s.oldDegree))for(let k=0;k<3;k++)out[k]-=a*b*s.old[j++];
  return out;
 };
}

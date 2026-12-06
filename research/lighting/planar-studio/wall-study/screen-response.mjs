import {quadraticLobes} from './angular-quadratic.mjs';
// Conditional radiance on three disjoint angular domains of a moving receiver.
// The six weights (mass +/- angular first moment)/6 represent a positive
// affine-in-direction response and sum to the domain's Lambertian mass.
import {screenFrame,partitionMass} from './screened-donor.mjs';
function bern(x,d){const t=.5*(1+x);return d===0?[1]:d===1?[1-t,t]:[(1-t)**2,2*t*(1-t),t*t];}
const key=c=>[c.owner,...c.axes,...c.signs].join('/');
function positiveBernstein(t,n){
 let b=[1];for(let j=0;j<n;j++){const v=Array(j+2).fill(0);for(let i=0;i<b.length;i++){v[i]+=(1-t)*b[i];v[i+1]+=t*b[i];}b=v;}return b;
}
function sectorContribution(f,U,V,M,sector){
 const m=M[sector],lobe=f.angular===2?quadraticLobes(m):f.angular?m.slice(1,4).flatMap(v=>[(m[0]+v)/6,(m[0]-v)/6]):[m[0]];
 const eta=f.h?Math.log1p(Math.max(0,M[1][0])/f.h)/Math.log1p(1/f.h):0;
 const A=positiveBernstein(.5*(1+U),f.du),B=positiveBernstein(.5*(1+V),f.dv),E=positiveBernstein(eta,f.de);
 const col=[0,0,0];let j=0;
 for(const a of A)for(const b of B)for(const e of E)for(const l of lobe)for(let k=0;k<3;k++)col[k]+=a*b*e*l*f.coeff[j++];
 return col;
}
export function angularContributions(s,U,V,M){
 if(s.sectors)return s.sectors.map((f,i)=>sectorContribution(f,U,V,M,i));
 const A=bern(U,s.degree),B=bern(V,s.degree);let i=0;
 return M.map(m=>{const angular=s.angular===2?quadraticLobes(m):s.angular?m.slice(1,4).flatMap(t=>[(m[0]+t)/6,(m[0]-t)/6]):[m[0]],J=[0,0,0];
  for(const a of A)for(const b of B)for(const weight of angular)for(let k=0;k<3;k++)J[k]+=a*b*weight*s.coeff[i++];
  return J;
 });
}
export function bindScreenResponse(P,w,position){
 if(!P.screenResponses?.length)return null;
 const frames=w.faces.map(screenFrame),groups=new Map(),lookup=new WeakMap();
 for(const s of P.screenResponses){const k=key(s);if(!groups.has(k))groups.set(k,[]);groups.get(k).push(s);}
 return (c,u,v,old)=>{
  if(!c.axes)return old??1;
  const b=c.localBounds??[-1,1,-1,1];let s=lookup.get(c);
  if(s===undefined){s=groups.get(key(c))?.find(q=>b.every((x,k)=>k%2?x<=q.bounds[k]+1e-12:x>=q.bounds[k]-1e-12))??null;lookup.set(c,s);}
  if(!s)return old??1;if(!old)return 0;
  const z=s.bounds,U=(b[0]+b[1]+u*(b[1]-b[0])-z[0]-z[1])/(z[1]-z[0]),V=(b[2]+b[3]+v*(b[3]-b[2])-z[2]-z[3])/(z[3]-z[2]);
  const [p,n]=position(w,c,u,v),M=partitionMass(frames[s.screen],frames[s.donor],p,n,s.angular);
  return angularContributions(s,U,V,M).reduce((a,b)=>a.map((v,k)=>v+b[k]),[0,0,0]);

 };
}

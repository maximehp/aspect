import {bindOverlaps} from './overlap.mjs';import {bindMeans} from '../normal-study/box-mean.mjs';
// A shared material-coordinate expansion for the smooth response of an entire sheet.
// The contact limit is supplied by the already settled one-sided boundary field.
import {shapeExtent} from './escape.mjs';
const clamp=x=>Math.max(-1,Math.min(1,x));
function basis(x,d){const a=[1,x];while(a.length<=d)a.push(2*x*a.at(-1)-a.at(-2));return a;}
export function spectralGate(u,v,s,m){
 const du=Math.max(0,1-Math.abs(u))*s.U,dv=Math.max(0,1-Math.abs(v))*s.V,dist=du*dv/Math.max(1e-30,Math.hypot(du,dv)),x=dist/(s.length+dist);
 return x*x*(3-2*x)*(s.clear?1-m*m:1)*s.gain;
}
export function regularPolynomial(P){
 const over=bindOverlaps(P),mean=bindMeans(P);
 return (c,u,v)=>{
  const parts=over?.(c,u,v)??mean(c,u,v)??[[c,basis(u,c.degree).slice(0,c.degree+1),basis(v,c.degree).slice(0,c.degree+1),1]],out=[0,0,0];
  for(const [g,A,B,z]of parts){let j=3*g.off;for(const a of A)for(const b of B){const w=a*b*z;for(let k=0;k<3;k++)out[k]+=w*P.coeff[j++];}}
  return out;
 };
}
export function bindSurfaceSpectrum(P,w,position){
 const list=P.surfaceSpectra;if(!list?.length)return null;const by=new Map(list.map(s=>[2*s.owner+Number(s.sign<0),s]));
 const regular=list.some(s=>s.regular)?regularPolynomial(P):null;
 return (c,u,v,old,exempt,modified)=>{
  if(c.axes)return old;const s=by.get(2*c.owner+Number(c.sign<0));if(!s)return old;
  const [l,r,b,t]=c.bounds,x=(l+r+(r-l)*u)/2,y=(b+t+(t-b)*v)/2,m=s.ray?shapeExtent(s.ray,position(w,c,u,v)[0]).M:0,gate=spectralGate(x,y,s,m);
  if(!gate)return old;
  const A=basis(s.stretched?2*Math.asin(clamp(x))/Math.PI:x,s.degree),B=basis(s.stretched?2*Math.asin(clamp(y))/Math.PI:y,s.degree),sum=[0,0,0];let j=0;
  for(let degree=0;degree<=s.degree;degree++)for(let a=0;a<=degree;a++){
   const v=A[a]*B[degree-a],q=s.coeff[j++];for(let k=0;k<3;k++)sum[k]+=v*q[k];
  }
  if(s.ray)for(let d=0;d<=3;d++)for(let a=0;a<=d;a++){
   const v=m*A[a]*B[d-a],q=s.coeff[j++];for(let k=0;k<3;k++)sum[k]+=v*q[k];
  }
  const updated=s.regular?(modified??regular(c,u,v)):old;
  return old.map((z,k)=>z+gate*(sum[k]-updated[k]+(s.regular?(exempt?.[k]??0):0)));
 };
}

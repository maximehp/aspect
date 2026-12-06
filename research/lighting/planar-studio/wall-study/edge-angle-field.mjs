// Functions on the whole receiving face, shared across every chart. Each
// projected edge supplies the sine and cosine of its elevation at the receiver.
import {dot,sub} from '../../../../src/cpu-geometry.js';
const N=52;
function angular(t,lo,hi){
 const a=Math.hypot(1,lo),b=Math.hypot(1,hi);
 return [1,t,2*t*t-1,lo/a,1/a,hi/b,1/b];
}
export function edgeAngleDesign(s,p,out=new Float64Array(N)){
 const d=sub(p,s.center),x=dot(d,s.U),y=dot(d,s.V),u=(x-s.cx)/s.wu,v=(y-s.cy)/s.wv;
 const X=angular(u,(x+s.a)/s.h,(x-s.a)/s.h),Y=angular(v,(y+s.b)/s.h,(y-s.b)/s.h);
 let j=0;for(const a of X)for(const b of Y)out[j++]=a*b;
 // Mixed finite-corner response is not separable into two half-plane steps.
 const corner=(a,b)=>{const A=Math.hypot(1,a),B=Math.hypot(1,b);return (a/A*Math.atan(b/A)+b/B*Math.atan(a/B))/(2*Math.PI);};
 const l=(x-s.a)/s.h,r=(x+s.a)/s.h,b=(y-s.b)/s.h,t=(y+s.b)/s.h;
 const mass=corner(r,t)-corner(l,t)-corner(r,b)+corner(l,b);
 const mix=mass-.25*(X[3]-X[5])*(Y[3]-Y[5]);out[49]=mix;out[50]=u*mix;out[51]=v*mix;return out;
}
export function bindEdgeAngles(P,w,position){
 if(!P.edgeAngleFields?.length)return null;
 const map=new Map(P.edgeAngleFields.map(s=>[2*s.owner+Number(s.sign<0),s]));
 return (c,u,v)=>{const s=map.get(2*c.owner+Number(c.sign<0));if(!s)return null;
  const X=edgeAngleDesign(s,position(w,c,u,v)[0]),val=[0,0,0];let j=0;
  for(const z of X)for(let k=0;k<3;k++)val[k]+=z*s.coeff[j++];return val;
 };
}

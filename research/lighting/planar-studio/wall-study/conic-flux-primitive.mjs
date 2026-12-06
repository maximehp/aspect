// Closed geodesic/circular primitives and a bounded finite polynomial
// primitive of a general projected conic. Coefficients are integrated
// algebraically; the computation never samples light or an arc integrand.
import {dot,cross,unit,sub} from '../../../../src/cpu-geometry.js';
import {curvePoint,polynomialRoots} from './projected-shadow.mjs';
const scale=(a,s)=>a.map(x=>s*x),add=(a,b)=>a.map((v,k)=>v+b[k]),absSum=a=>a.reduce((v,x)=>v+Math.abs(x),0);
function coefficients(P){
 const [a,b,c]=P;return [dot(a,a),2*dot(a,b),dot(b,b)+2*dot(a,c),2*dot(b,c),dot(c,c)];
}
function product(a,b){
 const c=new Float64Array(a.length+b.length-1);
 for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++){const v=.5*a[i]*b[j];c[i+j]+=v;c[Math.abs(i-j)]+=v;}
 return c;
}
function primitive(P,l,r,n){
 const h=(r-l)/2,m=(r+l)/2,A=curvePoint(P,m),B=scale(add(P[1],scale(P[2],2*m)),h),C=scale(P[2],h*h),D=coefficients([A,B,C]);
 const dc=D[0]+.5*D[2]+.375*D[4],Q=[0,-(D[1]+.75*D[3])/dc,-(.5*D[2]+.5*D[4])/dc,-.25*D[3]/dc,-.125*D[4]/dc],eta=absSum(Q);
 if(!(eta<1))throw RangeError('Insufficient conic denominator range bound '+eta);
 const N2=dot(n,cross(B,C)),N=[dot(n,cross(A,B))+.5*N2,2*dot(n,cross(A,C)),.5*N2],order=eta?Math.max(0,Math.ceil(Math.log(2e-15*(1-eta))/Math.log(eta))-1):0;
 let S=[1];for(let k=0;k<order;k++){S=product(Q,S);S[0]++;}
 const R=product(N,S);let val=0;for(let k=0;k<R.length;k+=2)val+=2*R[k]/(1-k*k);
 return [val/dc,2*absSum(N)/dc*eta**(order+1)/(1-eta),1];
}
export function conicFlux(P,l,r,n){
 if(!(r>l))return [0,0,0];
 const [A,B,C]=P,det=dot(A,cross(B,C)),norm=Math.hypot(...A)*Math.hypot(...B)*Math.hypot(...C);
 if(det===0||Math.abs(det)<=8*Number.EPSILON*norm){
  const a=unit(curvePoint(P,l)),b=unit(curvePoint(P,r)),v=cross(a,b),s=Math.hypot(...v);
  return [s?Math.atan2(s,dot(a,b))*dot(n,v)/s:0,0,1];
 }
 const D=coefficients(P),a=Math.sqrt(D[0]),b=Math.sqrt(D[4]),err=Math.abs(D[1])+Math.abs(D[3])+Math.abs(D[2]-2*a*b);
 if(b>1e-8*a&&err<8*Number.EPSILON*D[0]){
  const u=dot(n,cross(A,B))/a,v=dot(n,cross(B,C))/b,d=r-l,X=(a+b*l*l)*(a+b*r*r);
  const I=d*(a-b*l*r)/X,J=Math.atan2(d*Math.sqrt(a*b),a+b*l*r)/Math.sqrt(a*b);
  const value=.5*((u-v)*I+(u+v)*J)+dot(n,cross(A,C))*(r+l)*d/X;
  return [value,err*Math.abs(value)/(D[0]-err),1];
 }
 const critical=[l,...polynomialRoots(D.slice(1).map((x,i)=>(i+1)*x),l,r),r].sort((x,y)=>x-y),cuts=[l];
 const value=t=>{const q=curvePoint(P,t);return dot(q,q);};
 for(let k=1;k<critical.length;k++){
  const lo=critical[k-1],hi=critical[k],a=value(lo),b=value(hi),num=Math.max(1,Math.ceil(Math.abs(Math.log(b/a))/Math.log(1.5)));
  for(let j=1;j<num;j++){
   const target=a*(b/a)**(j/num);let L=lo,R=hi;
   for(let it=0;it<46;it++){const t=(L+R)/2;if((value(t)<target)===(b>a))L=t;else R=t;}cuts.push((L+R)/2);
  }cuts.push(hi);
 }
 const out=[0,0,0];for(let j=1;j<cuts.length;j++)if(cuts[j]>cuts[j-1]){
  const q=primitive(P,cuts[j-1],cuts[j],n);for(let k=0;k<3;k++)out[k]+=q[k];
 }return out;
}

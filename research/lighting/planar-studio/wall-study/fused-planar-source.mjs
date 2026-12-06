// A positive separated expansion for the product of two squared ranges with
// powers 2 and 3/2. Each member integrates over a finite planar window by a
// solid angle and elementary edge primitives. No surface samples enter it.
import {dot,cross,sub} from '../../../../src/cpu-geometry.js';
const pi=Math.PI,scale=(a,v)=>a.map(z=>z*v),add=(a,b)=>a.map((z,i)=>z+b[i]);
export function poleLaw(ratioLow,ratioHigh,step=.8,tail=14){
 if(!(ratioLow>0&&ratioHigh>=ratioLow&&step>0&&tail>0))throw RangeError('Positive distance ratios and spacing required');
 const lo=Math.floor((-tail-Math.log(ratioHigh))/step),hi=Math.ceil((tail-Math.log(ratioLow))/step),poles=[];
 for(let j=lo;j<=hi;j++){
  const s=j*step,E=Math.exp(-Math.abs(s)),u=s>=0?1/(1+E):E/(1+E),v=s>=0?E/(1+E):1/(1+E);
  poles.push({u,v,w:3.75*step*u*u*v**1.5});
 }
 const w=2*pi/step,mag=w=>Math.sqrt(16*pi*w*(1+w*w)*(.25+w*w)/(1-Math.exp(-4*pi*w)))*Math.exp(-pi*w);
 // Fourier magnitudes at integer harmonics obey a successive ratio bounded
 // by (1+1/k)^(5/2) exp(-pi*w); the hyperbolic denominator only decreases it.
 const q=2**2.5*Math.exp(-pi*w),alias=q<1?2*mag(w)/(1-q):Infinity;
 const trunc=3.75*step*(Math.exp(2*(lo*step+Math.log(ratioHigh)))/Math.expm1(2*step)+Math.exp(-1.5*(hi*step+Math.log(ratioLow)))/Math.expm1(1.5*step));
 return {poles,alias,trunc,relativeBound:alias+trunc,lo,hi,step};
}
function orient(P,n){
 const a=P[0];let A=0;for(let i=1;i+1<P.length;i++)A+=dot(cross(sub(P[i],a),sub(P[i+1],a)),n);
 return A>=0?P:P.slice().reverse();
}
export function fusedMoment(P,m,n,C,H2,centerCosine){
 const H=Math.sqrt(H2),X=P.map(p=>sub(p,C)),r=X.map(x=>Math.sqrt(H2+dot(x,x))),a=X[0];let angle=0,e3=0,e5=0,affine=0;
 for(let j=1;j+1<X.length;j++){
  const b=X[j],c=X[j+1],num=H*dot(m,cross(sub(b,a),sub(c,a))),den=r[0]*r[j]*r[j+1]+(H2+dot(a,b))*r[j+1]+(H2+dot(b,c))*r[0]+(H2+dot(c,a))*r[j];
  angle+=2*Math.atan2(num,den);
 }
 for(let i=0;i<X.length;i++){
  const j=(i+1)%X.length,A=X[i],E=sub(X[j],A),l=Math.hypot(...E);if(!l)continue;
  const T=scale(E,1/l),out=cross(T,m),d=dot(A,out),b=H2+d*d,t=dot(A,T),v=t+l,z=t/r[i],w=v/r[j];
  const diff=t*v>0?l*b*(t+v)/(r[i]*r[j]*(v*r[i]+t*r[j])):w-z;
  const I3=diff/b,I5=diff*(1-(w*w+w*z+z*z)/3)/(b*b);
  e3+=d*I3;e5+=d*I5;affine+=dot(out,n)*I5;
 }
 const s5=(e3+angle/H)/(3*H2),s7=(e5+3*s5)/(5*H2);
 return centerCosine*s7-affine/5;
}
export function fusedSupply(P,f,p,n,L,law){
 if(P.length<3)return 0;const m=f.normal,h=dot(sub(f.center,p),m),b=dot(sub(f.center,L),m);
 if(h*b<=0)return 0;
 const origin=add(p,scale(m,h)),offset=sub(add(L,scale(m,b)),origin),d2=dot(offset,offset),Q=orient(P,m);
 let result=0;for(const {u,v,w}of law.poles){
  const C=add(origin,scale(offset,v)),H2=u*h*h+v*b*b+u*v*d2;
  result+=w*fusedMoment(Q,m,n,C,H2,dot(sub(C,p),n));
 }
 return Math.abs(h*b)*result/pi;
}

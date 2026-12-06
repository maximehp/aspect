// Finite-operation local first return from the directly illuminated plane at a
// true sphere/plane intersection. The cast rim fixes the position and normal
// of the local shadow half-plane; both signs have a distinct illumination.
import {dot,sub} from '../../../../src/cpu-geometry.js';import {shadowRim,litMass} from './limb-mass.mjs';import {obstructed} from '../../../../src/optical-incidence.js';
const plus=(a,e,h)=>a.map((v,k)=>v+h*e[k]);
export function contactFlux(w,q,z,lamp){
 const sphere=w.shapes[q.sphere],f=w.faces[q.sheet],sign=z.side%2?1:-1,R=sphere.radius,mu=q.mu,b=Math.sqrt(1-mu*mu),r=R*b,B=q.frame[2].map(x=>sign*x);
 const e=q.frame[0].map((v,k)=>v*Math.cos(z.az)+q.frame[1][k]*Math.sin(z.az)),O=plus(sphere.center,q.frame[2],R*mu),Q=plus(O,e,r),N=q.frame[2].map((v,k)=>v*mu+b*e[k]),h=z.height;
 const Z=mu+sign*h;if(Math.abs(Z)>=1)return null;
 const n=plus(q.frame[2].map(v=>v*Z),e,Math.sqrt(1-Z*Z)),pos=plus(sphere.center,n,R);
 const L=sub(w.room.lightPosition,Q),m=(1-dot(n,B))/2,otherM=(1-dot(N,B))/2;
 let mass=m,target=Q,normal=N;
 if(dot(N,L)<0){
  const rim=shadowRim(sphere,w.room.lightPosition,O,e,q.frame[2],r);if(!rim)return {field:[[0,0,0],[0,0,0]],mass:0,m,otherM};
  mass=litMass(pos,n,B,rim);target=rim.boundary;normal=rim.v;
 }
 const dl=sub(w.room.lightPosition,target),bias=plus(plus(target,normal,R*2e-8),B,R*1e-8);
 const seen=!obstructed(lamp,bias,q.sheet),sr=seen?Math.max(0,dot(B,dl))/Math.hypot(...dl)**3:0;
 const ds=sub(w.room.lightPosition,pos),supply=dot(n,ds)>0&&!obstructed(lamp,pos,q.sphere)?dot(n,ds)/Math.hypot(...ds)**3:0;
 const field=[[],[]];
 for(let k=0;k<3;k++){
  const a=sphere.color[k],d=f.color[k],lampRGB=w.room.lampRGB[k],primary=a*d*lampRGB*sr*mass,reverse=d*a*lampRGB*supply*otherM;
  const den=1-a*d*m*otherM;
  field[0][k]=(primary+a*m*reverse)/den;field[1][k]=(reverse+d*otherM*primary)/den;
 }
 return {field,mass,m,otherM,sr};
}

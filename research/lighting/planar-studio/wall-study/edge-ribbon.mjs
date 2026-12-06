// Finite Poisson integral of linear edge data. Its Cauchy width on a
// perpendicular Lambertian return is exactly the distance to the joint.
import {wedgeInterval} from './wedge-moments.mjs';
import {dot,sub} from '../../../../src/cpu-geometry.js';
const pi=Math.PI,radial=[0,.05,.33,1],clamp=x=>Math.min(1,Math.max(0,x));
export function sideWeight(t,h,c){
 if(h<0||h>=c.H||t<=0||t>=c.length)return 0;const x=clamp(h/c.H),end=Math.min(t,c.length-t);
 return (1-x)**3*(1+3*x+6*x*x)*end*end/(end*end+4*h*h);
}
export function ribbonValue(c,side,t,h){
 const gate=sideWeight(t,h,c);if(!gate)return null;
 const x=h/c.H,coeff=c.exponents.map(lambda=>{
  const z=x**lambda,knots=radial.map(r=>r**lambda);
  return knots.map((a,i)=>knots.reduce((v,b,j)=>j===i?v:v*(z-b)/(a-b),1));
 }),v=[0,0,0];
 for(const s of c.spans){const lo=s.l-t,hi=s.r-t,len=s.r-s.l;let mass,moment;
  if(h<=1e-13*c.H){if(lo>0||hi<=0)continue;mass=1;moment=-lo;}
  else if(Math.abs(c.cosine??0)>1e-10){const [m,z]=wedgeInterval(c.cosine,h,lo,hi),norm=(1+c.cosine)/2;mass=m/norm;moment=(z-lo*m)/norm;}
  else {mass=Math.atan2(len*h,h*h+lo*hi)/pi;moment=-lo*mass+.5*h/pi*Math.log((h*h+hi*hi)/(h*h+lo*lo));}
  for(let j=0;j<4;j++)for(let k=0;k<3;k++){
    const a=s.start[side][j][k],b=s.end[side][j][k];v[k]+=coeff[k][j]*(a*mass+(b-a)*moment/len);
  }
 }
 return v.map(z=>gate*z);
}
export function ribbonComponents(P,w,position){
 if(!P.edgeRibbons?.length)return null;const by=new Map();
 for(const [j,c]of P.edgeRibbons.entries())for(let s=0;s<2;s++){
  const id=2*c.ids[s]+Number(c.signs[s]<0);if(!by.has(id))by.set(id,[]);by.get(id).push([c,s,j]);
 }
 return (ch,u,v)=>{
  const list=by.get(2*ch.owner+Number(ch.sign<0));if(!list||ch.axes)return null;
  const p=position(w,ch,u,v)[0],pieces=[];let total=0,complement=1;
  for(const [c,s,j]of list){
   const d=sub(p,c.origin),h=Math.max(0,dot(d,c.tangent?.[s]??c.normals[1-s])),t=dot(d,c.axis),weight=sideWeight(t,h,c);if(!weight)continue;
   const a=ribbonValue(c,s,t,h);pieces.push([j,a]);total+=weight;complement*=1-weight;
  }
  if(pieces.length>1){const factor=(1-complement)/total;for(const [,a]of pieces)for(let k=0;k<3;k++)a[k]*=factor;}
  return pieces.length?pieces:null;
 };
}
export function bindRibbons(P,w,position){
 const evaluate=ribbonComponents(P,w,position);if(!evaluate)return null;
 return (c,u,v)=>{
  const q=evaluate(c,u,v);if(!q)return null;const sum=[0,0,0];
  for(const [j,a]of q)for(let k=0;k<3;k++)sum[k]+=(P.edgeRibbons[j].amplitude?.[k]??1)*a[k];
  return sum;
 };
}

// Compose the two all-order tangent responses with a bounded remote return.
// The independent variables are material longitude and physical distance from
// the contact. Both participants see the same step on the donating sheet.
import {dot,sub} from '../../../../src/cpu-geometry.js';
import {indexCharts} from '../charts.mjs';
import {compileIncidence,bindIncidence,obstructed} from '../../../../src/optical-incidence.js';
import {shadowResponse} from './wedge-shadow.mjs';
import {capMass} from './silhouette-return.mjs';
import {shadowRim} from './limb-mass.mjs';
const tau=2*Math.PI,scale=(v,a)=>v.map(x=>x*a),axpy=(v,w,a)=>v.map((x,k)=>x+a*w[k]);
const cutoff=t=>t>=1?0:t<=0?1:(1-t)**3*(1+3*t+6*t*t);
function series(a,z){let b=0,c=0;for(let i=a.length-1;i>0;i--){const x=2*z*b-c+a[i];c=b;b=x;}return z*b-c+a[0];}
function oldValue(hit,coeff){
 const [c,u,v]=hit,p=c.degree,out=[];for(let k=0;k<3;k++){
  const f=[];for(let a=0;a<=p;a++){const g=[];for(let b=0;b<=p;b++)g.push(coeff[3*(c.off+a*(p+1)+b)+k]);f.push(series(g,v));}
  out.push(series(f,u));
 }return out;
}
export function bindCurvedWedges(P,w,position,components=false){
 const desc=P.curvedWedges;if(!desc?.pairs.length)return null;
 const locate=indexCharts(w,{...P,charts:desc.charts}),incidence=bindIncidence(compileIncidence(w.shapes),w.room.lightPosition);
 const by=new Map();for(const q of desc.pairs)for(const i of [q.id,q.face]){if(!by.has(i))by.set(i,[]);by.get(i).push(q);}
 return (c,u,v)=>{
  const pairs=by.get(c.owner);if(!pairs)return null;
  const [p,n]=position(w,c,u,v);
  for(const s of pairs){
   const sp=w.shapes[s.id],face=w.faces[s.face],on=c.owner===s.id,d=sub(p,sp.center),B0=face.normal,R=sp.radius,m=s.mu,a=Math.sqrt(1-m*m);
   const xx=dot(d,s.frame[0]),yy=dot(d,s.frame[1]),rad=Math.hypot(xx,yy),height=dot(d,B0)-m*R,x=on?Math.abs(height)/a:rad-R*a;
   if(x< -1e-11||x>=s.band)continue;
   const sign=on?(height>=0?1:-1):c.sign,side=Number(sign>0),B=scale(B0,sign),phi=(Math.atan2(yy,xx)+tau)%tau,span=s.spans.find(q=>phi>=q.l&&phi<=q.r);
   if(!span||!span.active[side])continue;
   const e=s.frame[0].map((q,k)=>(xx*q+yy*s.frame[1][k])/rad),N=axpy(scale(B0,m),e,a),Q=axpy(sp.center,N,R),O=axpy(Q,e,-a*R);
   const dk=s.cuts.reduce((v,t)=>Math.min(v,t.K*(Math.atan2(Math.sin(phi-t.phi),Math.cos(phi-t.phi)))**2),Infinity);
   const bd=[face.dualU,face.dualV].map(f=>(1-Math.abs(dot(sub(Q,face.center),f)))/Math.hypot(...f)),edge=Math.max(0,Math.min(...bd));
   const gate=cutoff(Math.max(0,x)/s.band)/(1+(dk/(s.band+4*Math.max(0,x)))**2)*(edge*edge/(edge*edge+9*x*x+1e-30));
   if(gate<1e-12)continue;
   const L=sub(w.room.lightPosition,Q),r=Math.hypot(...L),gl=Math.max(0,dot(L,B))/r**3,mass=(1-sign*m)/2,z=(2*phi-span.r-span.l)/(span.r-span.l);
   const remote=span.remote[side].map(a=>series(a,z)),lit=dot(N,L)>0;
   const law=s.laws[side],rim=lit?null:shadowRim(sp,w.room.lightPosition,O,e,B0,R*a);
   const delta=rim?Math.max(0,rim.r-R*a):Infinity;
   // Source visibility uses the same compiled incidence predicate as direct supply.
   const nearby=rim?axpy(axpy(rim.boundary,rim.v,1e-8*R),B,R*1e-9):axpy(axpy(Q,N,1e-8*R),B,1e-8*R);
   const clear=!obstructed(incidence,nearby,s.face),rho=sp.color,eta=face.color;
   const old=oldValue(locate(c.owner,p,n),desc.coeff);
   let curvature=null;
   if(s.rootMoment&&span.escape?.[side]?.length){
    const t=Math.max(0,x),radius=Math.sqrt(R*R+2*R*a*t+t*t),loss=capMass(R/radius,-sign*m*R/radius)-mass;
    curvature={loss,q:s.rootMoment[side],environment:span.escape[side].map(poly=>series(poly,z))};
   }
   const diff=old.map((value,k)=>{
    const ab=rho[k]*eta[k],den=1-ab*mass*mass,point=clear&&lit?rho[k]*w.room.lampRGB[k]*Math.max(0,dot(N,L))/r**3:0;
    const base=(remote[k]+rho[k]*mass*(remote[3+k]+eta[k]*mass*point))/den;
    const baseline=on?base:remote[3+k]+eta[k]*mass*(point+base);
    const order=on?0:1,H=lit?law.channels[k][order].high:delta===Infinity?0:delta<1e-15?law.channels[k][order].high:shadowResponse(law,Math.max(0,x),delta,k,order);
    const source=clear?eta[k]*w.room.lampRGB[k]*gl:0;
    let lift=0;
    if(curvature){
      const q=curvature.q,d=1-ab*q*q,trace=point+base+(lit?source*rho[k]*law.channels[k][0].high:0);
      if(d>.05)lift=curvature.loss*eta[k]*(trace-curvature.environment[k])*(on?rho[k]*q:1)/d;
    }
    return gate*(baseline+source*(on?rho[k]:ab)*H+lift-value);
   });
   if(!s.strength&&!components)return diff;
   const t=Math.max(0,x)/sp.radius,far=t/(t+.003);
   const signed=(lit?1:-1)*Math.sqrt(dk/Math.max(x,1e-16)),phase=.5+.5*signed/Math.hypot(1,signed);
   const angular=[(1-phase)*(1-far),phase*(1-far),(1-phase)*far,phase*far];
   const offset=s.index*8+(on?0:4);
   if(components)return {diff,angular,offset};
   return diff.map((v,k)=>v*angular.reduce((a,b,j)=>a+b*s.strength[(on?0:4)+j][k],0));
  }return null;
 };
}

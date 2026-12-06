// Analytic cosine measure of a lit half-plane as seen from a curved receiver.
// The three hemisphere normals define a spherical triangle or lune.
import{dot,sub,unit,cross}from'../../../../src/cpu-geometry.js';
const tau=2*Math.PI,add=(a,b,t)=>a.map((x,k)=>x+t*b[k]);
export function threeHemisphere(a,b,c){
 const normals=[a,b,c].map(unit),[n0,n1,n2]=normals,det=Math.abs(dot(n0,cross(n1,n2)));
 const ab=dot(n0,n1),bc=dot(n1,n2),ac=dot(n0,n2);
 if(bc>1-2e-15)return (1+ab)/2;if(bc< -1+2e-15)return 0;
 if(ac>1-2e-15)return (1+ab)/2;if(ac< -1+2e-15)return 0;
 if(ab>1-2e-15)return (1+ac)/2;if(ab< -1+2e-15)return 0;
 return (Math.atan2(det,ab*ac-bc)+ab*Math.atan2(det,ab*bc-ac)+ac*Math.atan2(det,ac*bc-ab))/tau;
}
export function shadowRim(s,light,O,e,normal,R){
 const d=sub(s.center,light),X=sub(O,light),S=dot(d,d)-s.radius*s.radius,dx=dot(d,X),de=dot(d,e);
 const a=de*de-S,b=2*(dx*de-S*dot(X,e)),c=dx*dx-S*dot(X,X),disc=b*b-4*a*c;
 if(disc<0||S<=0)return null;
 const q=-.5*(b+(b<0?-1:1)*Math.sqrt(disc)),roots=q&&a?[q/a,c/q]:(b?[-c/b]:[]);
 const candidates=[];
 for(const r of roots){
  if(r<0)continue;const boundary=add(O,e,r),V=sub(boundary,light),D=dot(d,V),lambda=D/dot(V,V);
  if(lambda<=0||lambda>=1+2e-12)continue;
  const N=add(V,d,-D/S),inside=add(N,normal,-dot(N,normal));
  if(Math.hypot(...inside)<1e-15)continue;
  candidates.push({r,boundary,v:unit(inside),lambda});
 }
 return candidates.sort((a,b)=>Math.abs(a.r-R)-Math.abs(b.r-R))[0]??null;
}
export function litMass(p,n,B,rim){
 const d=sub(p,rim.boundary),h=dot(d,B),s=dot(d,rim.v);
 if(h<=0)return 0;return threeHemisphere(n,B.map(x=>-x),rim.v.map((x,k)=>h*x-s*B[k]));
}
export function limbGeometry(w,id,c,phi,sign,p,n){
 const sphere=w.shapes[id],light=w.room.lightPosition,Q=c.point(phi),N=c.normal(phi),B=c.frame[2].map(x=>sign*x),L=sub(light,Q),rho=w.shapes[c.face].color;
 const e=c.frame[0].map((x,k)=>Math.cos(phi)*x+Math.sin(phi)*c.frame[1][k]),R=sphere.radius*Math.sqrt(1-c.mu*c.mu),O=add(Q,e,-R);
 const rim=shadowRim(sphere,light,O,e,c.frame[2],R),m=(1-dot(N,B))/2,source=Math.max(0,dot(B,L))/Math.hypot(...L)**3;
 if(!rim||!source)return {mass:0,limitingMass:0,rim:null,light:[0,0,0],m};
 const dq=sub(light,rim.boundary),r0=rim.boundary.map((x,k)=>x+rim.v[k]*sphere.radius*1e-8+B[k]*sphere.radius*1e-9);
 // Lamp visibility from immediately outside the cast rim includes other
 // physical blockers. This native ray is used only for the offline witness.
 const lit=!w.trace(r0,sub(light,r0),c.face,true),q=dot(N,L)>0?m:0;
 return {mass:litMass(p,n,B,rim),limitingMass:q,rim:rim.r-R,light:rho.map((v,k)=>v*w.room.lampRGB[k]*source*Number(lit)),m,h:dot(sub(p,Q),B),phi};
}

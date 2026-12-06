// One C2 function in physical sheet coordinates, constrained by nearby flux
// differences. Each evaluation touches sixteen tensor-product cubic functions.
import {shapeExtent} from './escape.mjs';
export function responseGate(x,y,m,s){
 const a=Math.max(0,1-Math.abs(x))*s.U,b=Math.max(0,1-Math.abs(y))*s.V;
 const d=a*b/Math.max(1e-30,Math.hypot(a,b)),z=d/(d+s.length);
 return s.gain*z*z*(3-2*z)*(1-m)**2;
}
function cubic(x,spans){
 const u=Math.max(0,Math.min(1,(x+1)/2))*spans,i=Math.min(spans-1,Math.floor(u)),t=u-i;
 return [i,[(1-t)**3/6,(4-6*t*t+3*t**3)/6,(1+3*t+3*t*t-3*t**3)/6,t**3/6]];
}
export function reconnectedCoordinates(c,u,v,s,w,position){
 const [l,r,b,t]=c.bounds,x=(l+r+(r-l)*u)/2,y=(b+t+(t-b)*v)/2,m=s.ray?shapeExtent(s.ray,position(w,c,u,v)[0]).M:0;
 let gain=responseGate(x,y,m,s);
 if(s.confidence){
  const {n,coeff}=s.confidence,[i,A]=cubic(x,n),[j,B]=cubic(y,n);let v=0;
  for(let a=0;a<4;a++)for(let b=0;b<4;b++)v+=A[a]*B[b]*coeff[(i+a)*(n+3)+j+b];
  gain*=v;
 }
 return [x,y,gain];
}
export function bindReconnected(P,w,position){
 if(!P.reconnectedSheets?.length)return null;
 const sides=new Map(P.reconnectedSheets.map(s=>[2*s.owner+Number(s.sign<0),s]));
 return (c,u,v,old)=>{
  if(c.axes)return old;const s=sides.get(2*c.owner+Number(c.sign<0));if(!s)return old;
  const [x,y,g]=reconnectedCoordinates(c,u,v,s,w,position);if(!g)return old;
  const [i,A]=cubic(x,s.nu),[j,B]=cubic(y,s.nv),sum=[0,0,0];
  for(let a=0;a<4;a++)for(let b=0;b<4;b++){const co=s.coeff[(i+a)*(s.nv+3)+j+b],w=A[a]*B[b];for(let k=0;k<3;k++)sum[k]+=w*co[k];}
  return old.map((v,k)=>v+g*(sum[k]-(s.residual?0:v)));
 };
}

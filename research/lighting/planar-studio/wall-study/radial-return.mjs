// A normalized parallel Lambertian kernel in physical receiver coordinates.
// Each term is a continuous function over an entire oriented surface.
import {shapeExtent} from './escape.mjs';
export function lobe(x,y,t){const a=(x-t.x)/t.radius,b=(y-t.y)/t.radius;return 1/(1+a*a+b*b)**2;}
export function bindRadialReturns(P){
 if(!P.radialReturns?.length)return null;
 const sides=new Map(P.radialReturns.map(s=>[2*s.owner+Number(s.sign<0),s]));
 return (c,u,v)=>{
  const s=sides.get(2*c.owner+Number(c.sign<0));if(!s)return null;
  const [l,r,b,t]=c.bounds,x=(l+r+(r-l)*u)*s.U/2,y=(b+t+(t-b)*v)*s.V/2,rgb=[0,0,0];
  const g=s.coverage,m=g?shapeExtent(g.ray,g.center.map((v,k)=>v+x*g.du[k]+y*g.dv[k])).M:0;
  for(const term of s.terms){const wt=lobe(x,y,term)*(term.domain===1?m:term.domain===-1?1-m:1);for(let k=0;k<3;k++)rgb[k]+=wt*term.amp[k];}
  return rgb;
 };
}

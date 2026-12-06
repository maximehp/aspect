// Conditional mean outgoing radiance on the two parts of a projected rectangle.
// The mass and both fitted functions are evaluated at the same material point.
import {apertureShape} from './aperture-shape.mjs';
import {tensorValue} from './tensor.mjs';
export function bindConditional(P){
 if(!P.conditional?.length)return null;
 const by=new Map(P.conditional.map(s=>[2*s.owner+Number(s.sign<0),s]));
 return (c,u,v)=>{
  const s=by.get(2*c.owner+Number(c.sign<0));if(!s)return null;
  const [l,r,b,t]=c.bounds,x=(l+r+u*(r-l))/2,y=(b+t+v*(t-b))/2;
  const M=Math.min(1,Math.max(0,apertureShape(s,x,y))),v0=tensorValue(s,x,y,6);
  return [0,1,2].map(k=>M*v0[k]+(1-M)*v0[k+3]);
 };
}

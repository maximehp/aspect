// First spatial moments of the Lambertian kernel on a finite parallel rectangle.
// The derivative of (1+x^2+y^2)^-1 removes the donor coordinate analytically.
import {apertureShape} from './aperture-shape.mjs';
import {poly} from './cap-field.mjs';
export function apertureMoments(pair,x,y){
 const [a,b]=pair.rows,u=a[0]+a[1]*x+a[2]*y,v=b[0]+b[1]*x+b[2]*y,X=[u-a[3],u+a[3]],Y=[v-b[3],v+b[3]];
 const slice=(a,b,q)=>{const h=Math.hypot(1,q);return (Math.atan(b/h)-Math.atan(a/h))/h;};
 return [apertureShape(pair,x,y),(slice(...Y,X[0])-slice(...Y,X[1]))/(2*Math.PI),(slice(...X,Y[0])-slice(...X,Y[1]))/(2*Math.PI)];
}
export function bindApertureMoments(P){
 if(!P.apertureMoments?.patches.length)return null;
 const {pairs,patches}=P.apertureMoments,by=new Map(patches.map(p=>[p.id,p]));
 return (c,u,v,parts)=>{
  if(c.overlapId==null)return null;
  const [l,r,b,t]=c.bounds,x=(l+r+u*(r-l))/2,y=(b+t+v*(t-b))/2,cache=new Map(),z=[0,0,0];
  function add(g,w){
   const q=by.get(g.overlapId);if(!q)return;const [l,r,b,t]=P.overlapPatches[g.overlapId].bounds,U=poly((2*x-l-r)/(r-l),3),V=poly((2*y-b-t)/(t-b),3);
   let m=cache.get(q.pair);if(!m){m=apertureMoments(pairs[q.pair],x,y);cache.set(q.pair,m);}
   let off=0;for(const a of U)for(const b of V)for(let k=0;k<3;k++)z[k]+=w*a*b*q.coeff[off++];
   for(const a of m)for(let k=0;k<3;k++)z[k]+=w*a*q.coeff[off++];
  }
  if(parts)for(const [g,,,w]of parts)add(g,w);else add(c,1);return z;
 };
}

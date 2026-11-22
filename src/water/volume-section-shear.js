// Further decrease of the same frozen objective in transverse cubic
// variations. Shifted Legendre degrees two and three have zero affine
// moments on a prism. Their normal trace vanishes on parallel contacts.
import { cross, dot, length, plus, scale, sub } from './geometry.js';
import { pushShear } from './volume-shear.js';
import { gauss } from './ball-sections.js';

function prismInterval(o,n) {
  const shape=o.shapes[0],vertices=shape.vertices,eps=shape.tolerance;
  const d=vertices.map(p=>dot(n,sub(p,o.center))),lo=Math.min(...d),hi=Math.max(...d);
  const lower=vertices.filter((_,i)=>d[i]-lo<=eps),upper=vertices.filter((_,i)=>hi-d[i]<=eps);
  if(hi-lo<=2*eps || lower.length<3 || lower.length!==upper.length || lower.length+upper.length!==vertices.length) return null;
  const mean=v=>v.reduce((s,p)=>plus(s,sub(p,o.center),1/v.length),[0,0,0]);
  const shift=sub(mean(upper),mean(lower));
  if(lower.some(p=>!upper.some(q=>length(sub(sub(q,p),shift))<=4*eps))) return null;
  return {width:hi-lo,origin:plus(o.center,n,lo)};
}

export function recoverSectionShear(o,contacts,force,drift,amount,tolerance) {
  const n=o.profileNormal;
  if(contacts.some(c=>(c.left===o.id || c.right===o.id) && length(cross(c.normal,n))>64*Number.EPSILON)) return null;
  const span=prismInterval(o,n);
  if(!span) return null;
  const {origin,width}=span;
  function moments(order) {
    let a=[0,0,0],b=[0,0,0];
    for(const [t,w] of gauss(order)) {
      const q=force(plus(origin,n,t*width));
      if(q.status!=='integrated') return null;
      const tangent=plus(q.force,n,-dot(n,q.force)),x=2*t-1;
      const massWeight=w*amount*width/o.mass;
      a=plus(a,tangent,5*massWeight*(3*x*x-1)/2);
      b=plus(b,tangent,7*massWeight*x*(5*x*x-3)/2);
    }
    return [a,b];
  }
  const coarse=moments(6),fine=coarse && moments(12);
  if(!fine) return null;
  const [a,b]=fine,speed=length(a)+length(b);
  const difference=length(sub(a,coarse[0]))+length(sub(b,coarse[1]));
  if(speed<=tolerance || difference>Math.max(tolerance/16,256*Number.EPSILON*speed)) return null;
  // The drift used the affine velocity. Push the kick forward afterwards.
  // F maps tangent vectors, and F^-T maps the material coordinate.
  return pushShear(o,{origin,coordinate:scale(n,1/width),
    velocity:[sub(a,b),plus(scale(a,-1),b,3),plus(scale(a,-1),b,-3),plus(a,b)]},drift);
}

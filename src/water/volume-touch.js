// Zero-area contact contributes normal inequalities to the velocity solve.
// It carries no volume measure and supplies no visible path for pair exchange.
import { cross, dot, edgePlanes, length, plus, scale, signedDistance, sub } from './geometry.js';

function onFace(a,b,eps) {
  for(const face of a.hull) {
    const d=b.vertices.map(p=>signedDistance(face,p));
    if(d.some(x=>x< -eps)) continue;
    const support=b.vertices.filter((_,i)=>d[i]<=eps);
    if(!support.length) continue;
    const sides=edgePlanes(face);
    if(support.length===1) {
      if(sides.every(f=>signedDistance(f,support[0])< -eps)) return {points:support,normal:face.normal};
      continue;
    }
    // An extremal edge can cross the face while both its tips lie outside.
    const farthest=p=>support.reduce((a,b)=>length(sub(b,p))>length(sub(a,p)) ? b : a,p);
    const p=farthest(support[0]),q=farthest(p),v=sub(q,p);
    if(support.some(x=>length(cross(v,sub(x,p)))>eps*length(v))) continue;
    let lo=0,hi=1;
    for(const side of sides) {
      const a=signedDistance(side,p),b=signedDistance(side,q);
      if(a>eps && b>eps) { hi=-1; break; }
      if(a>0 && b<=0) lo=Math.max(lo,a/(a-b));
      if(b>0 && a<=0) hi=Math.min(hi,a/(a-b));
    }
    if(lo>=hi || sides.some(f=>signedDistance(f,plus(p,v,(lo+hi)/2))>=-eps)) continue;
    return {points:[plus(p,v,lo),plus(p,v,hi)],normal:face.normal};
  }
  return null;
}

const cachedEdges=new WeakMap();
export function volumeEdges(shape) {
  if(cachedEdges.has(shape)) return cachedEdges.get(shape);
  const seen=new Set(),out=[];
  for(const face of shape.mesh.faces) for(let k=0;k<face.length;k++) {
    const i=face[k],j=face[(k+1)%face.length],a=Math.min(i,j),b=Math.max(i,j),key=a+','+b;
    if(seen.has(key)) continue;
    seen.add(key);
    out.push([shape.vertices[a],sub(shape.vertices[b],shape.vertices[a])]);
  }
  cachedEdges.set(shape,out);
  return out;
}

export function touchingFeature(left,right) {
  const a=left.shape,b=right.shape,eps=a.tolerance+b.tolerance;
  for(const [p,q] of [[a,b],[b,a]]) if(p.hull.some(f=>q.vertices.every(x=>signedDistance(f,x)>eps))) return null;
  for(const [p,q] of [[left,right],[right,left]]) {
    const contact=onFace(p.shape,q.shape,eps);
    if(contact) return {...contact,left:p,right:q};
  }
  const ae=volumeEdges(a),be=volumeEdges(b);
  for(const [p,u] of ae) for(const [q,v] of be) {
    const n=cross(u,v),m=length(n);
    if(m<=32*Number.EPSILON*length(u)*length(v)) continue;
    const axis=scale(n,1/m),d=sub(q,p);
    if(Math.abs(dot(d,axis))>eps) continue;
    const s=dot(cross(d,v),axis)/m,t=dot(cross(d,u),axis)/m;
    if(Math.min(s,1-s)*length(u)<=eps || Math.min(t,1-t)*length(v)<=eps) continue;
    const x=plus(p,u,s),y=plus(q,v,t);
    if(length(sub(x,y))>eps) continue;
    const normal=dot(axis,sub(b.middle,a.middle))>=0 ? axis : scale(axis,-1);
    if(a.vertices.some(z=>dot(normal,sub(z,x))>eps) || b.vertices.some(z=>dot(normal,sub(z,x))< -eps)) continue;
    return {left,right,points:[plus(x,sub(y,x),.5)],normal};
  }
  return null;
}

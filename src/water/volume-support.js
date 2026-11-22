// A union can use one convex support if its exposed faces are all supporting
// planes. A nonsupporting wall must be covered by opposite material faces.
// This second condition excludes cavities, missing corners and gaps.
import { boundary, clipHull, cross, dot, edgePlanes, length, normalise, partition, place, scale, signedDistance, sub, submerged } from './geometry.js';

const compare=(a,b)=>a[0]-b[0] || a[1]-b[1] || a[2]-b[2];

function perimeter(points,normal,eps) {
  const n=normal.map(Math.abs), k=n.indexOf(Math.max(...n)), x=(k+1)%3,y=(k+2)%3;
  const sorted=points.slice().sort((a,b)=>a[x]-b[x] || a[y]-b[y] || a[k]-b[k]);
  function chain(line) {
    const stack=[];
    for(const p of line) {
      while(stack.length>=2) {
        const a=stack.at(-2),b=stack.at(-1);
        const area=(b[x]-a[x])*(p[y]-a[y])-(b[y]-a[y])*(p[x]-a[x]);
        if(area>eps*(length(sub(b,a))+length(sub(p,a)))) break;
        stack.pop();
      }
      stack.push(p);
    }
    stack.pop(); return stack;
  }
  const ring=[...chain(sorted),...chain(sorted.reverse())];
  if(ring.length<3) return ring;
  if(normal[k]<0) ring.reverse();
  const first=ring.indexOf(ring.reduce((a,b)=>compare(a,b)<0 ? a : b));
  return [...ring.slice(first),...ring.slice(0,first)];
}

function volume(shape) {
  return submerged(shape.hull.map(f=>f.points),shape.max[1],shape.middle).volume;
}

export function isExposed(face,faces,eps) {
  let uncovered=[face.points];
  for(const other of faces) {
    if(dot(face.normal,other.normal)>=0 || other.points.some(p=>Math.abs(signedDistance(face,p))>eps)) continue;
    uncovered=uncovered.flatMap(loop=>partition(loop,edgePlanes(other),eps).outside);
    if(!uncovered.length) return false;
  }
  return true;
}

export function convexSupport(shapes) {
  const all=shapes.flatMap(s=>s.hull), eps=Math.max(...shapes.map(s=>s.tolerance));
  const vertices=[];
  for(const p of shapes.flatMap(s=>s.vertices).sort(compare))
    if(!vertices.some(q=>length(sub(q,p))<=eps)) vertices.push(p);
  const sides=new Map();
  for(const f of all) {
    const distances=vertices.map(p=>signedDistance(f,p));
    if(distances.some(d=>d>eps)) {
      if(isExposed(f,all,eps)) return null;
      continue;
    }
    const ids=distances.flatMap((v,i)=>v>=-eps ? [i] : []), key=ids.join(',');
    if(!sides.has(key)) sides.set(key,perimeter(ids.map(i=>vertices[i]),f.normal,eps));
  }
  const rings=[...sides.values()];
  if(rings.length<4 || rings.some(r=>r.length<3)) return null;
  const extreme=[...new Set(rings.flat())].sort(compare), index=new Map(extreme.map((p,i)=>[p,i]));
  const faces=rings.map(r=>r.map(p=>index.get(p))).sort((a,b)=>{
    for(let i=0;i<Math.min(a.length,b.length);i++) if(a[i]!==b[i]) return a[i]-b[i];
    return a.length-b.length;
  });
  let joined;
  try { joined=place(boundary({vertices:extreme,faces})); }
  catch(error) { if(error instanceof RangeError) return null; throw error; }
  if(joined.sheet || joined.pocket) return null;
  const amount=shapes.reduce((v,s)=>v+volume(s),0);
  if(Math.abs(volume(joined)-amount)>1024*Number.EPSILON*amount) return null;
  return withSources(joined,shapes.flatMap(s=>s.sources ?? [s]));
}

export function withSources(shape,sources) {
  if(!sources.length) throw RangeError('An occupied support lost all of its source geometry.');
  shape.sources=sources;
  shape.material=sources.every(s=>s.material===sources[0].material) ? sources[0].material : undefined;
  return shape;
}

export function materialAt(shape,point) {
  if(shape.material!==undefined || !shape.sources) return shape.material;
  // A swept supporting plane can supply a multiplier just outside the
  // current patch. Attribute it to the nearest source in face coordinates.
  let best=Infinity,id;
  for(const s of shape.sources) {
    const d=Math.max(...s.hull.map(f=>signedDistance(f,point)));
    if(d<best) { best=d; id=s.material; }
  }
  return id;
}

// Re-index the clipped boundary. Opposite traversals of an edge can compute
// its intersection one ulp apart. Use the same tolerance as the hull clip.
function clippedShape(shape,plane) {
  const loops=clipHull(shape.hull.map(f=>f.points),plane,shape.tolerance);
  const vertices=[], faces=[];
  for(const loop of loops) {
    const face=[];
    for(const p of loop) {
      let k=vertices.findIndex(q=>length(sub(p,q))<=shape.tolerance);
      if(k<0) { k=vertices.length; vertices.push(p); }
      if(!face.includes(k)) face.push(k);
    }
    if(face.length>=3) faces.push(face);
  }
  const clipped=place(boundary({vertices,faces}));
  clipped.material=shape.material;
  return clipped;
}

function divide(shape,plane) {
  const ds=shape.vertices.map(p=>signedDistance(plane,p));
  if(Math.max(...ds)<=shape.tolerance) return [shape,null];
  if(Math.min(...ds)>=-shape.tolerance) return [null,shape];
  const a=clippedShape(shape,plane),b=clippedShape(shape,{points:plane.points,normal:scale(plane.normal,-1)});
  if(shape.sources) {
    const pieces=cutParts(shape.sources,plane);
    withSources(a,pieces[0]); withSources(b,pieces[1]);
  } else {
    a.parent=b.parent=shape; a.sibling=b; b.sibling=a;
  }
  return [a,b];
}

function cutParts(shapes,plane) {
  const halves=[[],[]];
  for(const s of shapes) divide(s,plane).forEach((p,i)=>{ if(p) halves[i].push(p); });
  return halves;
}

export function cutGroup(shapes,plane) {
  return cutParts(shapes,plane).filter(h=>h.length);
}

// Reunite both children only when they really belong to this one motion.
// This avoids serializing a new source seam every time a support is rebuilt.
export function wholeSources(parts) {
  const present=new Set(parts);
  for(const p of present) if(p.sibling && present.has(p.sibling)) {
    present.delete(p); present.delete(p.sibling); present.add(p.parent);
  }
  return [...present];
}

function reflexPlanes(shapes) {
  const faces=shapes.flatMap(s=>s.hull), points=shapes.flatMap(s=>s.vertices).sort(compare);
  const eps=Math.max(...shapes.map(s=>s.tolerance)), planes=[];
  for(const face of faces) {
    if(!points.some(p=>signedDistance(face,p)>eps)) continue;
    if(planes.some(f=>face.points.every(p=>Math.abs(signedDistance(f,p))<=eps))) continue;
    if(!isExposed(face,faces,eps)) continue;
    const coplanar=points.filter(p=>Math.abs(signedDistance(face,p))<=eps);
    const a=coplanar[0], farthest=list=>list.reduce((best,x)=>x.d>best.d ? x : best).p;
    const b=farthest(coplanar.map(p=>({p,d:length(sub(p,a))}))), d=sub(b,a);
    const c=farthest(coplanar.map(p=>({p,d:length(cross(d,sub(p,a)))})));
    const raw=cross(d,sub(c,a));
    if(!length(raw)) continue;
    const n=normalise(raw), magnitudes=n.map(Math.abs), major=magnitudes.indexOf(Math.max(...magnitudes));
    planes.push({points:[a],normal:n[major]<0 ? scale(n,-1) : n});
  }
  return planes.sort((a,b)=>compare(a.normal,b.normal) || compare(a.points[0],b.points[0]));
}

export function canonicalSupports(shapes) {
  const whole=convexSupport(shapes);
  if(whole) return [whole];
  // Only planes of exposed boundaries passing through occupied space can
  // be reflex cuts. Interior authoring faces cannot select a partition.
  const planes=reflexPlanes(shapes), result=[];
  function visit(group,first) {
    for(let i=first;i<planes.length;i++) {
      const halves=cutGroup(group,planes[i]);
      if(halves.length<2) continue;
      for(const half of halves) {
        const body=convexSupport(half);
        if(body) result.push(body);
        else visit(half,i+1);
      }
      return;
    }
    // A numerical ambiguity keeps the original occupied geometry.
    for(const s of group) {
      const piece=convexSupport([s]) ?? s;
      piece.unresolvedPartition=group; result.push(piece);
    }
  }
  visit(shapes,0);
  return result;
}

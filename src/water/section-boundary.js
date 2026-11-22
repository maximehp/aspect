// Convex occupied polygons in an invariant cross-section. Geometry clipping
// is performed only when the support changes. Shared material seams disappear
// before flux or pressure unknowns are assigned.
import { edgePlanes, partition } from './geometry.js';

export const plus2 = (a,b,s=1) => [a[0]+s*b[0],a[1]+s*b[1]];
export const sub2 = (a,b) => [a[0]-b[0],a[1]-b[1]];
export const dot2 = (a,b) => a[0]*b[0]+a[1]*b[1];
export const cross2 = (a,b) => a[0]*b[1]-a[1]*b[0];
const len = a => Math.hypot(a[0],a[1]);
const edges = p => p.map((a,i) => [a,p[(i+1)%p.length]]);
const area = points => edges(points).reduce((v,[a,b]) => v+cross2(sub2(a,points[0]),sub2(b,points[0]))/2,0);
const finitePoint = p => Array.isArray(p) && p.length===2 && p.every(Number.isFinite);

function polygon(points) {
  if (!Array.isArray(points) || points.length<3 || !points.every(finitePoint)) throw RangeError('Expected finite section polygon.');
  const signed = area(points);
  if (!signed) throw RangeError('Zero area section polygon.');
  const loop = (signed<0 ? points.slice().reverse() : points).map(p => [...p,0]);
  const planes = edgePlanes({points:loop,normal:[0,0,1]});
  if (planes.length!==loop.length) throw RangeError('Repeated section corner.');
  const eps = 64*Number.EPSILON*Math.max(...loop.flat().map(Math.abs));
  if (planes.some(f => loop.some(p => dot2(sub2(p,f.points[0]),f.normal)>eps)))
    throw RangeError('Supply convex pieces for a nonconvex domain.');
  return { loop, planes };
}

export function sectionBoundary(water,solids,panelLength) {
  if (!(Number.isFinite(panelLength) && panelLength>0)) throw RangeError('Expected positive panel length.');
  const walls = [], masks = [];
  for (const body of solids) {
    for (const shape of body.polygons ?? []) {
      const poly = polygon(shape);
      masks.push(poly.planes);
      walls.push(...edges(poly.loop).map(([a,b]) => ({a,b,body})));
    }
    for (const [a,b] of body.segments ?? []) {
      if (!finitePoint(a) || !finitePoint(b) || !len(sub2(b,a))) throw RangeError('Invalid finite wall.');
      walls.push({a,b,body});
    }
  }
  // The initial amount is the union of the supplied wet envelopes less
  // the solids. Rebuilding here for a changed pose is not an advection step.
  const pieces = [], drifts = [], wetMasks = [];
  const sameMotion = (a,b) => a[0]===b[0] && a[1]===b[1];
  for (const input of water) {
    const poly = polygon(input.polygon ?? input);
    const drift = input.velocity ?? [0,0];
    if (!finitePoint(drift)) throw RangeError('Expected a finite material velocity.');
    let parts = [poly.loop];
    for (const mask of masks) parts = parts.flatMap(p => partition(p,mask,0).outside);
    for (const prior of wetMasks) {
      parts = parts.flatMap(p => {
        const cut = partition(p,prior.planes,0);
        if (cut.inside.length>=3 && area(cut.inside)>0 && !sameMotion(drift,prior.drift))
          throw RangeError('Positive-volume overlap between distinct incoming water velocities.');
        return cut.outside;
      });
    }
    for (const p of parts) if (area(p)>0) { pieces.push(p); drifts.push([...drift]); }
    wetMasks.push({planes:poly.planes,drift});
  }
  if (!pieces.length) throw RangeError('Empty occupied section.');
  const scale = Math.max(...pieces.flat(2).map(Math.abs)), eps = 128*Number.EPSILON*scale;
  const vertices = [];
  function vertex(point) {
    let i = vertices.findIndex(p => len(sub2(p,point))<=eps);
    if (i<0) { i=vertices.length; vertices.push(point.slice(0,2)); }
    return i;
  }
  const points = [...pieces.flat(),...walls.flatMap(w => [w.a,w.b])];
  const indices = [...new Set(points.map(vertex))];
  function liesOn(p,a,b) {
    const d=sub2(b,a), r=sub2(p,a), l=len(d);
    return Math.abs(cross2(d,r))<=eps*l && dot2(r,d)>=-eps*l && dot2(sub2(p,b),d)<=eps*l;
  }

  const parent = pieces.map((_,i) => i);
  function root(i) { while(parent[i]!==i) { parent[i]=parent[parent[i]]; i=parent[i]; } return i; }
  const segments = new Map();
  pieces.forEach((poly,part) => {
    for(const [a,b] of edges(poly)) {
      const direction=sub2(b,a);
      const cuts=indices.filter(i => liesOn(vertices[i],a,b))
        .sort((i,j) => dot2(sub2(vertices[i],vertices[j]),direction));
      for(let k=1;k<cuts.length;k++) {
        const i=cuts[k-1],j=cuts[k];
        const key=Math.min(i,j)+','+Math.max(i,j);
        const sides=segments.get(key) ?? [];
        sides.push({i,j,part});
        segments.set(key,sides);
      }
    }
  });
  const boundary = [];
  for(const sides of segments.values()) {
    if(sides.length>2) throw RangeError('Ambiguous shared section edge.');
    const a=vertices[sides[0].i], b=vertices[sides[0].j];
    const matches=walls.filter(w => liesOn(a,w.a,w.b) && liesOn(b,w.a,w.b));
    if(new Set(matches.map(w=>w.body)).size>1) throw RangeError('Overlapping wall owners.');
    const owner=matches[0]?.body ?? null;
    if(sides.length===2) {
      if(sides[0].i!==sides[1].j) throw RangeError('Unresolved section orientation.');
      if (!owner && sameMotion(drifts[sides[0].part],drifts[sides[1].part])) {
        parent[root(sides[0].part)]=root(sides[1].part);
      } else {
        boundary.push(...sides.map((side,i)=>({...side,owner,neighbor:owner ? undefined : sides[1-i].part})));
      }
    } else boundary.push({...sides[0],owner});
  }
  // A wall crossing a patch interior must never silently become transparent.
  for(const wall of walls) {
    if (!(wall.body.segments?.length)) continue;
    for(const poly of pieces) {
      let from=0,to=1;
      for(const f of edgePlanes({points:poly,normal:[0,0,1]})) {
        const a=dot2(sub2(wall.a,f.points[0]),f.normal)+eps;
        const b=dot2(sub2(wall.b,f.points[0]),f.normal)+eps;
        if(a>=0 && b>=0) { to=0; break; }
        if(a>=0) from=Math.max(from,a/(a-b));
        if(b>=0) to=Math.min(to,a/(a-b));
      }
      if(to>from) throw RangeError('An immersed zero-thickness wall requires a two-sided pressure trace.');
    }
  }
  const groups = new Map();
  for(const e of boundary) {
    const id=root(e.part);
    if(e.neighbor!==undefined) e.neighbor=root(e.neighbor);
    if(!groups.has(id)) groups.set(id,[]);
    groups.get(id).push(e);
  }
  const components = [], shared = new Map();
  for(const [id,sides] of groups) {
    const outgoing=new Map(sides.map(e=>[e.i,e]));
    if(outgoing.size!==sides.length) throw RangeError('Nonmanifold wet boundary.');
    const panels=[], outline=[], seen=new Set();
    for(const start of sides) {
      if(seen.has(start)) continue;
      const loop=[];
      for(let edge=start;!seen.has(edge);edge=outgoing.get(edge.j)) {
        if(!edge) throw RangeError('Open wet boundary.');
        loop.push(edge); seen.add(edge);
      }
      const straight=(a,b) => {
        const u=sub2(vertices[a.j],vertices[a.i]), v=sub2(vertices[b.j],vertices[b.i]);
        return a.owner===b.owner && a.neighbor===b.neighbor && dot2(u,v)>0 && Math.abs(cross2(u,v))<=eps*(len(u)+len(v));
      };
      const corner=loop.findIndex((s,i)=>!straight(loop[(i+loop.length-1)%loop.length],s));
      if(corner<0) throw RangeError('Degenerate section loop.');
      const ordered=[...loop.slice(corner),...loop.slice(0,corner)];
      for(let i=0;i<ordered.length;) {
        const first=ordered[i]; let last=first;
        while(++i<ordered.length && straight(last,ordered[i])) last=ordered[i];
        const a=vertices[first.i], d=sub2(vertices[last.j],a), l=len(d), count=Math.ceil(l/panelLength);
        const tangent=d.map(x=>x/l), normal=[tangent[1],-tangent[0]];
        outline.push({a,b:vertices[last.j],normal,body:first.owner,neighbor:first.neighbor});
        for(let j=0;j<count;j++) {
          const panel={center:plus2(a,d,(j+.5)/count),length:l/count,tangent,normal,body:first.owner,drift:drifts[id]};
          if(first.neighbor!==undefined) {
            const forward=first.i<last.j;
            const key=[Math.min(first.i,last.j),Math.max(first.i,last.j),count,forward ? j : count-1-j].join(',');
            const twin=shared.get(key);
            if(twin) { panel.twin=twin; twin.twin=panel; shared.delete(key); }
            else shared.set(key,panel);
          }
          panels.push(panel);
        }
      }
    }
    components.push({id,drift:drifts[id],panels,outline,patches:pieces.filter((_,i)=>root(i)===id)});
  }
  if(shared.size) throw RangeError('Unpaired material interface.');
  return { components,area:pieces.reduce((s,p)=>s+area(p),0),tolerance:eps };
}

export function sectionContains(component,p,tolerance) {
  return component.patches.some(poly => edges(poly).every(([a,b]) =>
    cross2(sub2(b,a),sub2(p,a))>=-tolerance*len(sub2(b,a))));
}

// Intersect the whole chord with the union of convex wet patches. Endpoints
// in the same connected component can still have a solid or a void between.
export function wetChord(component,a,b,tolerance) {
  const spans=[];
  for(const poly of component.patches) {
    let lo=0,hi=1;
    for(const [p,q] of edges(poly)) {
      const edge=sub2(q,p), eps=tolerance*len(edge);
      const da=cross2(edge,sub2(a,p))+eps, db=cross2(edge,sub2(b,p))+eps;
      if(da<0 && db<0) { hi=-1; break; }
      if(da<0) lo=Math.max(lo,da/(da-db));
      if(db<0) hi=Math.min(hi,da/(da-db));
    }
    if(hi>=lo) spans.push([lo,hi]);
  }
  spans.sort((a,b)=>a[0]-b[0]);
  let reached=0;
  for(const [lo,hi] of spans) {
    if(lo>reached) return false;
    reached=Math.max(reached,hi);
    if(reached>=1) return true;
  }
  return false;
}

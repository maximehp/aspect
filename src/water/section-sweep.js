// A constant velocity plus uniform acceleration moves a whole occupied
// section by one translation until a real boundary changes its admissibility.
import { roots } from './crossing.js';
import { cross2, dot2, plus2, sub2 } from './section-boundary.js';

function boundaryEdges(body) {
  const out=[...(body.segments ?? [])];
  for(const poly of body.polygons ?? [])
    poly.forEach((p,i)=>out.push([p,poly[(i+1)%poly.length]]));
  return out;
}

export function translateUntilContact(components,bodies,speeds,velocity,gravity,seconds,tolerance) {
  let first=seconds, owners=new Set();
  function record(t,id) {
    if(t<0 || t>first) return;
    if(t<first) owners=new Set();
    first=t; owners.add(id);
  }

  // Times when a translating point crosses a finite translating edge, in
  // the edge's frame. If both remain collinear, solve the endpoint events.
  function pointEdge(p,v,g,a,b,id) {
    const edge=sub2(b,a), rel=sub2(p,a), size=dot2(edge,edge);
    const coefficients=[cross2(edge,rel),cross2(edge,v),cross2(edge,g)/2];
    let candidates;
    if(coefficients.every(x=>x===0)) {
      const h=dot2(rel,edge), speed=dot2(v,edge), accel=dot2(g,edge)/2;
      candidates=[...roots([h,speed,accel]),...roots([h-size,speed,accel])];
    } else candidates=roots(coefficients);
    for(const t of candidates) {
      if(!(t>0 && t<=first)) continue;
      const q=plus2(plus2(rel,v,t),g,t*t/2), s=dot2(q,edge);
      const eps=tolerance*Math.sqrt(size);
      if(s>=-eps && s<=size+eps) record(t,id);
    }
  }

  const velocities=components.map((_,i)=>typeof velocity==='function' ? velocity(i) : plus2(velocity,components[i].drift));
  const pairs=[];
  for(const body of bodies) {
    const [vx,vy,omega]=speeds.get(body);
    if(omega!==0) return {status:'unresolved',reason:'rotating finite boundary sweep'};
    const edges=boundaryEdges(body);
    for(const [i,region] of components.entries()) pairs.push({
      region,edges,body,v:sub2(velocities[i],[vx,vy]),g:gravity
    });
  }
  for(let i=0;i<components.length;i++) for(let j=i+1;j<components.length;j++) {
    const other=components[j];
    pairs.push({region:components[i],other,edges:other.outline.map(e=>[e.a,e.b]),
      v:sub2(velocities[i],velocities[j]),g:[0,0]});
  }
  for(const pair of pairs) {
    const {region,edges,v,g,other,body}=pair;
    const opposite=v.map(x=>-x), reverseGravity=g.map(x=>-x);
    if(!v.some(Boolean) && !g.some(Boolean)) continue;
    for(const e of region.outline) {
      if((body && e.body===body) || (other && e.neighbor===other.id)) {
        const speed=dot2(v,e.normal);
        if(speed>0 || (speed===0 && dot2(g,e.normal)>0)) record(0,pair);
      }
      for(const [a,b] of edges) {
        pointEdge(e.a,v,g,a,b,pair);
        pointEdge(a,opposite,reverseGravity,e.a,e.b,pair);
        pointEdge(b,opposite,reverseGravity,e.a,e.b,pair);
      }
    }
  }
  // Crossing order is constant up to the first positive root. This catches
  // penetration starting at an isolated coincident vertex at time zero.
  if(first>0) {
    const t=first/2;
    function throughInterior(a,b,poly) {
      let from=0,to=1;
      for(let i=0;i<poly.length;i++) {
        const p=poly[i], e=sub2(poly[(i+1)%poly.length],p), margin=tolerance*Math.hypot(...e);
        const da=cross2(e,sub2(a,p))-margin, db=cross2(e,sub2(b,p))-margin;
        if(da<=0 && db<=0) return false;
        if(da<=0) from=Math.max(from,da/(da-db));
        if(db<=0) to=Math.min(to,da/(da-db));
      }
      return to>from;
    }
    for(const pair of pairs) {
      const d=plus2(pair.v.map(v=>-v*t),pair.g,-.5*t*t);
      if(pair.region.patches.some(poly=>pair.edges.some(([a,b])=>
          throughInterior(plus2(a,d),plus2(b,d),poly)))) record(0,pair);
    }
  }
  const shifts=velocities.map(v=>plus2(v.map(x=>x*first),gravity,.5*first*first));
  const amounts=components.flatMap((c,i)=>c.patches.map(p=>({
    polygon:p.map(q=>plus2(q,shifts[i])),velocity:plus2(velocities[i],gravity,first)
  })));
  const common=velocities.every(v=>v[0]===velocities[0][0] && v[1]===velocities[0][1]);
  return {status:owners.size ? 'contact' : 'advanced',elapsed:first,
    solids:[...new Set([...owners].filter(p=>p.body).map(p=>p.body.id))],
    waterContacts:[...owners].filter(p=>p.other).map(p=>[p.region.id,p.other.id]),
    displacement:common ? shifts[0] : undefined,velocity:common ? amounts[0].velocity : undefined,
    solidDisplacements:new Map(bodies.map(b=>[b.id,speeds.get(b).slice(0,2).map(v=>v*first)])),
    solidMotions:new Map(bodies.map(b=>[b.id,{velocity:speeds.get(b).slice(0,2),angularVelocity:speeds.get(b)[2]}])),
    amounts,water:amounts.map(a=>a.polygon)};
}

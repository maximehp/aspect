// Subdivide the receiver at the actual corner incidences of the packet's
// faceted tangent cone. Looking back from the source at a circular ball
// instead displaces the boundary of the inscribed silhouette. All roots are
// found on the continuous material patch, before any pixel is projected.
import {along,cross,dot,minus,plus,times,unit} from './region-geometry.js';

const sector=2*Math.PI/24,apothem=Math.cos(sector/2);
function split(poly,u,v,c){
  const a=[],b=[];
  for(let i=0;i<poly.length;i++){
    const p=poly[i],q=poly[(i+1)%poly.length],h=u*p[0]+v*p[1]+c,k=u*q[0]+v*q[1]+c;
    if(h<=0)a.push(p);if(h>=0)b.push(p);
    if(h*k<0){const x=along(p,minus(q,p),h/(h-k));a.push(x);b.push(x);}
  }
  return [a,b];
}
export function sphereContactEvents(contacts){
  const events=new Map();
  function add(mode,s,q,q2,j){
    const key=[mode,s.i,j,...q,...q2].join('/');
    if(events.has(key))return;
    const angle=(j+(mode===3?.5:0))*sector;
    events.set(key,{mode,s,q,q2,c:Math.cos(angle),t:Math.sin(angle)});
  }
  for(const {s,sector:j,a,b} of contacts.values()){
    for(const k of [j,(j+1)%24]){
      add(4,s,a,b,k);add(3,s,a,a,k);add(3,s,b,b,k);
    }
    add(3,s,a,a,(j+23)%24);add(3,s,b,b,(j+23)%24);
  }
  return [...events.values()];
}
export function sphericalApertureRegions(poly,world,balls,corners,leaf,branch,work,contacts){
  const cache=new WeakMap(),events=contacts?sphereContactEvents(contacts):[];
  const center=p=>times(p.reduce(plus,[0,0]),1/p.length);
  function tangent(s,origin){
    const off=minus(s.c,origin),axis=unit(off);
    const u=unit(cross(Math.abs(axis[1])<.8?[0,1,0]:[1,0,0],axis));
    return {axis,u,v:cross(axis,u),height:Math.sqrt(Math.max(0,dot(off,off)-s.r*s.r))};
  }
  for(const s of balls){
    const sectors=new Set();
    for(const p of [...poly,center(poly)]){
      const origin=world(p),{u,v}=tangent(s,origin);
      for(const corner of corners){
        const ray=minus(corner,origin),j=Math.floor(Math.atan2(dot(ray,v),dot(ray,u))/sector);
        for(let k=-1;k<=1;k++)sectors.add((j+k+48)%24);
      }
    }
    for(const j of sectors)for(let k=0;k<corners.length;k++){
      const q=corners[k],q2=corners[(k+1)%corners.length];
      events.push({mode:3,s,q,q2:q,c:Math.cos((j+.5)*sector),t:Math.sin((j+.5)*sector)});
      events.push({mode:4,s,q,q2,c:Math.cos(j*sector),t:Math.sin(j*sector)});
    }
  }
  function incidence(origin,frame,e){
    const {axis,u,v,height}=frame,radial=along(times(u,e.c),v,e.t),ray=minus(e.q,origin);
    if(e.mode===3)return (e.s.r*apothem*dot(axis,ray)-height*dot(radial,ray))/Math.max(1e-15,Math.hypot(...ray));
    return dot(unit(cross(ray,minus(e.q2,origin))),along(times(axis,height),radial,e.s.r));
  }
  function bounded(p,e){
    if(!contacts)return true;
    const origin=world(p),{axis,u,v,height}=tangent(e.s,origin),a=minus(e.q,origin);
    if(e.mode===3){
      const x=dot(a,u),y=dot(a,v);
      return x*e.c+y*e.t>=apothem*Math.hypot(x,y)-1e-8;
    }
    const b=minus(e.q2,origin),ray=along(times(axis,height),along(times(u,e.c),v,e.t),e.s.r);
    const ab=cross(a,b);
    return dot(cross(a,ray),ab)>=-1e-9 && dot(cross(ray,b),ab)>=-1e-9;
  }
  function signs(p){
    if(cache.has(p))return cache.get(p);
    const origin=world(p),frames=new Map();
    const values=events.map(e=>{
      if(!frames.has(e.s))frames.set(e.s,tangent(e.s,origin));
      return incidence(origin,frames.get(e.s),e);
    });
    cache.set(p,values);return values;
  }
  function visit(poly,level,remaining){
    const mid=center(poly),m=signs(mid),vs=poly.map(signs);
    let cuts,chosen;const candidates=[];
    for(const i of remaining){
      const heights=vs.map(v=>v[i]);
      const penetration=Math.min(Math.max(m[i],...heights),-Math.min(m[i],...heights));
      if(penetration>1e-7)candidates.push({i,penetration,heights});
    }
    candidates.sort((a,b)=>b.penetration-a.penetration);
    for(const {i,heights} of candidates){
      const points=[];
      function root(p,q,h,k){
        if(h*k>=0)return;
        for(let n=0;n<14;n++){
          const t=Math.max(.005,Math.min(.995,h/(h-k))),at=along(p,minus(q,p),t),origin=world(at);
          const f=incidence(origin,tangent(events[i].s,origin),events[i]);
          if(Math.abs(f)<2e-10){points.push(at);return;}
          if(f*h>0){p=at;h=f;}else{q=at;k=f;}
        }
        points.push(times(plus(p,q),.5));
      }
      for(let j=0;j<poly.length;j++){
        const k=(j+1)%poly.length;root(poly[j],poly[k],heights[j],heights[k]);
      }
      if(points.length<2)for(let j=0;j<poly.length;j++)root(mid,poly[j],m[i],heights[j]);
      if(points.length>=2 && (!contacts || points.some(q=>bounded(q,events[i])) || bounded(times(plus(points[0],points[1]),.5),events[i]))){cuts=points;chosen=i;break;}
    }
    if(!cuts || level>=10){
      if(cuts)work.unresolvedSphereCornerRegions=(work.unresolvedSphereCornerRegions??0)+1;
      return leaf(poly);
    }
    let longest=0,line;
    for(let i=0;i<cuts.length;i++)for(let j=0;j<i;j++){
      const a=cuts[i],b=cuts[j],d=Math.hypot(...minus(a,b));
      if(d<=longest)continue;longest=d;
      const u=(a[1]-b[1])/d,v=(b[0]-a[0])/d;line={u,v,c:-u*a[0]-v*a[1]};
    }
    if(!line)return leaf(poly);
    const parts=split(poly,line.u,line.v,line.c);if(parts.some(p=>p.length<3))return leaf(poly);
    work.receiverApertureSplits++;work.sphereCornerSections=(work.sphereCornerSections??0)+1;
    const rest=remaining.filter(i=>i!==chosen);
    const [a,b]=parts.map(p=>visit(p,level+1,rest));if(a===b)return a;
    const positive=signs(center(parts[1]))[chosen]>=0;
    return branch(events[chosen],positive?a:b,positive?b:a);
  }
  return visit(poly,0,events.map((_,i)=>i));
}

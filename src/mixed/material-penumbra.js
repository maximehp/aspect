// Enclose the complete finite-source shadow of a convex blocker on the
// receiver. With the source beyond the blocker, interpolation of a source
// point and a blocker point gives a positive weighted sum of these vertex
// projections. The envelope can enter a cell whose centre sees clear sky.
import {along,dot,minus} from './region-geometry.js';
import {filmBounds,segmentLookup} from './film-segments.js';
import {projectedHull} from './projected-shadow-events.js';

export function materialPenumbrae(receiver,light,candidates,bank,work){
  const k=receiver.n.map(Math.abs).indexOf(Math.max(...receiver.n.map(Math.abs))),x=(k+1)%3,y=(k+2)%3;
  const project=q=>[q[x],q[y]],height=q=>dot(receiver.n,minus(q,receiver.c));
  const index=[],unbounded=[],clip=receiver.v.map(project),bounds=filmBounds(clip);
  work.lightingBlockerSearches++;
  for(const body of candidates){
    if(body===receiver || body===light.lamp || body===light.gate || bank[4*(light.gate.gateTable+body.i)]>0)continue;
    work.lightingBlockerCandidates++;
    const verts=body.r>0?Array.from({length:8},(_,i)=>body.lo.map((v,k)=>i&(1<<k)?body.hi[k]:v)):body.vertices;
    const heights=verts.map(height),projection=[];
    let crosses=false;
    for(const a of light.lamp.v){
      const z=height(a),sign=Math.sign(z),lo=Math.min(...heights.map(h=>sign*h)),hi=Math.max(...heights.map(h=>sign*h));
      if(hi< -1e-6 || lo>Math.abs(z)+1e-6)continue;
      if(hi>=Math.abs(z)-1e-6){crosses=true;break;}
      for(let i=0;i<verts.length;i++)projection.push(project(along(a,minus(verts[i],a),z/(z-heights[i]))));
    }
    if(crosses){unbounded.push(body.i);continue;}
    if(projection.length<3)continue;
    const poly=projectedHull(projection),box=filmBounds(poly);
    if(poly.length<3 || box.some(([a,b],j)=>a>bounds[j][1]+1e-5 || b<bounds[j][0]-1e-5))continue;
    index.push({id:body.i,poly,box:box.map(([a,b])=>[a-1e-5,b+1e-5])});
  }
  const lookup=segmentLookup(index);
  function separated(a,b){
    return a.some((p,i)=>{
      const q=a[(i+1)%a.length],dx=q[0]-p[0],dy=q[1]-p[1],pad=1e-5*Math.hypot(dx,dy);
      return b.every(v=>dx*(v[1]-p[1])-dy*(v[0]-p[0]) < -pad);
    });
  }
  return cell=>{
    work.lightingBlockerSearches++;
    const result=[...unbounded];
    for(const {id,poly} of lookup(filmBounds(cell))){
      work.lightingBlockerCandidates++;
      if(!separated(poly,cell) && !separated(cell,poly))result.push(id);
    }
    return result;
  };
}

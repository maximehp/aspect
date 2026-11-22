// Ordinary closed convex pieces carry volume. Several pieces of the same
// owner use one velocity field; authored seams add no motion coordinates.
import { boundary, cross, dot, edgePlanes, intersectHull, length, partition, place, plus, scale, signedDistance, sub, submerged } from './geometry.js';
import { axes, massMatrix, motionModes, volumeBlock } from './volume-moments.js';
import { touchingFeature } from './volume-touch.js';
import { materialAt } from './volume-support.js';
import { uncovered } from './exchange-domain.js';
import { radialSupport } from './exchange-law.js';

const zero=()=>[0,0,0];
function finiteVector(v) {
  if(!Array.isArray(v) || v.length!==3 || !v.every(Number.isFinite)) throw RangeError('Expected a finite world-space vector.');
  return v;
}

export function motionCoordinates(owner,input) {
  const velocity=finiteVector(input.velocity ?? zero()), spin=finiteVector(input.angularVelocity ?? zero());
  let gradient;
  if(input.gradient!==undefined) {
    if(!owner.water || input.angularVelocity!==undefined || input.gradient.length!==3) throw RangeError('A water gradient replaces angular velocity.');
    gradient=input.gradient.map(finiteVector);
    const trace=gradient[0][0]+gradient[1][1]+gradient[2][2];
    if(Math.abs(trace)>64*Number.EPSILON*Math.max(...gradient.flat().map(Math.abs))) throw RangeError('Expected a divergence-free incoming velocity gradient.');
  } else gradient=axes.map((_,row)=>axes.map(axis=>cross(spin,axis)[row]));
  const omega=[gradient[2][1]-gradient[1][2],gradient[0][2]-gradient[2][0],gradient[1][0]-gradient[0][1]];
  const values=[...velocity,...scale(omega,owner.length/2)];
  if(owner.water) {
    values.push(owner.length*gradient[0][0],-owner.length*gradient[2][2]);
    for(const [i,j] of [[0,1],[0,2],[1,2]]) values.push(owner.length*(gradient[i][j]+gradient[j][i])/2);
  }
  return values;
}

export function volumeOwner(input,water,density,offset) {
  if(!(typeof input.id==='string' && input.id.length || Number.isFinite(input.id)) || !input.parts?.length)
    throw RangeError('A volume owner needs a stable identity and closed convex parts.');
  const shapes=input.parts.map(p=>place(boundary(p),input.center,input.axes));
  return ownerFromShapes(input,water,density,offset,shapes);
}

export function ownerFromShapes(input,water,density,offset,shapes) {
  if(shapes.some(p=>p.sheet || p.pocket)) throw RangeError('Occupied volume needs closed material pieces.');
  const props=shapes.map(p=>submerged(p.hull.map(f=>f.points),p.max[1],p.middle));
  const volume=props.reduce((s,p)=>s+p.volume,0), origin=props[0].center;
  if(!(volume>0) || props.some(p=>!(p.volume>0))) throw RangeError('Material pieces must have positive volume.');
  const center=plus(origin,props.reduce((s,p)=>plus(s,sub(p.center,origin),p.volume),zero()),1/volume);
  const size=Math.max(...shapes.flatMap(p=>p.vertices.map(v=>length(sub(v,center)))));
  const blocks=shapes.map(p=>volumeBlock(p.hull.map(f=>f.points),center,size));
  const owner={id:input.id,water,free:water || Boolean(input.free),volume,center,length:size,shapes,blocks,
    density:input.density ?? density,modes:motionModes(water),offset};
  if(!(owner.density>0 && Number.isFinite(owner.density))) throw RangeError('Material density must be positive and finite.');
  owner.mass=owner.density*volume;
  owner.inertia=massMatrix(owner);
  owner.incoming=motionCoordinates(owner,input);
  return owner;
}

export function modeAt(owner,m,point) {
  const r=scale(sub(point,owner.center),1/owner.length);
  return plus(plus(plus(m[0],m[1],r[0]),m[2],r[1]),m[3],r[2]);
}

export function affineResponse(o,q) {
  const velocityAt=point=>o.modes.reduce((v,m,i)=>plus(v,modeAt(o,m,point),q[i]),zero());
  const gradient=axes.map((_,r)=>axes.map((_,c)=>o.modes.reduce((s,m,j)=>s+m[c+1][r]*q[j],0)/o.length));
  return {center:[...o.center],volume:o.volume,mass:o.mass,velocity:q.slice(0,3),gradient,
    angularVelocity:scale(q.slice(3,6),1/o.length),velocityAt};
}

export function volumeContact(left,right,point,normal,size,limit=0,leftMaterial=left.material,rightMaterial=right.material) {
  const row=new Float64Array(size);
  for(const [owner,sign] of [[left,1],[right,-1]]) owner.modes.forEach((mode,k)=>{
    row[owner.offset+k]=sign*dot(modeAt(owner,mode,point),normal);
  });
  return {row,point,normal,left:left.id,right:right.id,leftMaterial,rightMaterial,limit};
}

export function volumeTopology(owners,size,withRows=true) {
  const parts=owners.flatMap(owner=>owner.shapes.map((shape,i)=>({owner,shape,block:owner.blocks[i],adjacent:[],interfaces:new Map()})));
  parts.sort((a,b)=>shapeOrder(a.shape,b.shape));
  const patches=[],candidates=[];
  for(let i=0;i<parts.length;i++) for(let j=i+1;j<parts.length;j++) {
    const left=parts[i],right=parts[j], a=left.shape,b=right.shape, eps=a.tolerance+b.tolerance;
    if(a.min.some((v,k)=>v>b.max[k]+eps || b.min[k]>a.max[k]+eps)) continue;
    const overlap=intersectHull(a,b);
    if(overlap.length && submerged(overlap,Math.min(a.max[1],b.max[1]),a.middle).volume>0)
      throw RangeError('Distinct occupied pieces overlap in volume.');
    let touching=false;
    for(const face of a.hull) for(const other of b.hull) {
      if(dot(face.normal,other.normal)>=0 || other.points.some(p=>Math.abs(signedDistance(face,p))>eps)) continue;
      const polygon=partition(face.points,edgePlanes(other),eps).inside;
      if(polygon.length<3) continue;
      let area=0;
      for(let k=1;k+1<polygon.length;k++) area+=length(cross(sub(polygon[k],polygon[0]),sub(polygon[k+1],polygon[0])))/2;
      if(area<=eps*eps) continue;
      touching=true;
      if(!left.interfaces.has(right)) {
        left.interfaces.set(right,face);
        right.interfaces.set(left,other);
      }
      if(left.owner===right.owner || (!left.owner.free && !right.owner.free)) continue;
      patches.push({left,right,polygon,leftFace:face,rightFace:other,normal:face.normal});
    }
    if(touching) { left.adjacent.push(right); right.adjacent.push(left); }
    else if(left.owner!==right.owner && (left.owner.free || right.owner.free)) candidates.push([left,right]);
  }
  const topology={parts,patches,candidates,features:[],contacts:[]};
  if(withRows) contactRows(topology,size);
  return topology;
}

export function contactRows(topology,size) {
  function add(left,right,points,normal) {
    for(const p of points) topology.contacts.push(volumeContact(left.owner,right.owner,p,normal,size,0,
      materialAt(left.shape,p),materialAt(right.shape,p)));
  }
  for(const {left,right,polygon,normal} of topology.patches) add(left,right,polygon,normal);
  for(const [a,b] of topology.candidates) {
    const hit=touchingFeature(a,b);
    if(hit) { topology.features.push(hit); add(hit.left,hit.right,hit.points,hit.normal); }
  }
}

// A convex solid's vertex mean is strictly inside it. Disjoint convex
// interiors therefore supply a geometry-only ordering of their pieces.
export function shapeOrder(a,b) {
  for(let i=0;i<3;i++) if(a.middle[i]!==b.middle[i]) return a.middle[i]-b.middle[i];
  return 0;
}

export function pairDomain(left,right) {
  const allowed=p=>p.owner.water || p.owner===left.owner || p.owner===right.owner;
  const visited=new Set([left]), queue=[left];
  for(const part of queue) for(const next of part.adjacent) if(!visited.has(next) && allowed(next)) {
    visited.add(next); queue.push(next);
  }
  if(!visited.has(right)) return null;
  return {same:left===right,occupied:queue.map(p=>p.shape),interface:left.interfaces.get(right),left:left.shape,right:right.shape};
}

// For a ray from x to y across a shared plane, its crossing is the
// distance-weighted mean of the two endpoints. After clearing this positive
// denominator, every other face inequality is bilinear in x,y. Its extrema
// on two convex blocks are attained among their pairs of vertices.
function throughInterface(a,b,domain) {
  const f=domain.interface;
  if(!f) return false;
  const left=[...new Set(a.polygons.flat())],right=[...new Set(b.polygons.flat())];
  const eps=domain.left.tolerance+domain.right.tolerance;
  if(Math.min(...domain.right.vertices.map(p=>signedDistance(f,p)))>eps) return false;
  const d=left.map(p=>-signedDistance(f,p)), e=right.map(p=>signedDistance(f,p));
  if(d.some(v=>v< -eps) || e.some(v=>v< -eps)) return false;
  for(const face of [...domain.left.hull,...domain.right.hull]) {
    const l=left.map(p=>signedDistance(face,p)), r=right.map(p=>signedDistance(face,p));
    if(Math.max(...l,...r)<=eps) continue;
    for(let i=0;i<l.length;i++) for(let j=0;j<r.length;j++)
      if(e[j]*l[i]+d[i]*r[j]>eps*(Math.abs(e[j])+Math.abs(d[i]))) return false;
  }
  return true;
}

export function supportOf(a,b,domain,radius,accessible) {
  const radial=radialSupport(a,b,radius);
  if(radial==='empty') return {status:'empty',accessible};
  if(!accessible) {
    const swept={min:a.min.map((x,i)=>Math.min(x,b.min[i])),max:a.max.map((x,i)=>Math.max(x,b.max[i]))};
    accessible=domain.same || throughInterface(a,b,domain) || uncovered(swept,domain.occupied).length===0;
  }
  return {status:accessible && radial==='full' ? 'full' : 'partial',accessible};
}

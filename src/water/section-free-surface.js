// Advance a simply connected region represented by its exterior potential.
// Bernoulli's material trace update follows from the same pressure correction
// with zero pressure on the free boundary. The only shape samples are on it.
import { cross2, dot2, plus2, sub2 } from './section-boundary.js';
import { harmonicField, surfaceMoments } from './section-harmonic.js';
import { roots } from './crossing.js';

const norm=v=>Math.hypot(...v);

// Match the integrated normal speed of every edge. A harmonic field has a
// stream function, so the required flux is a difference at its endpoints.
// The closest nodal velocities solve a cyclic tridiagonal system AA^T.
function edgeVelocities(points,samples) {
  const n=points.length, normals=[], rhs=[], coupling=[];
  for(let i=0;i<n;i++) {
    const j=(i+1)%n, edge=sub2(points[j],points[i]), length=norm(edge);
    if(!(length>0)) throw RangeError('Collapsed free surface edge.');
    const normal=[edge[1]/length,-edge[0]/length];
    normals.push(normal);
    rhs.push(2*(samples[j].stream-samples[i].stream)/length-dot2(normal,plus2(samples[i].velocity,samples[j].velocity)));
  }
  if(rhs.every(v=>v===0)) return samples.map(s=>s.velocity);
  for(let i=0;i<n;i++) coupling.push(dot2(normals[i],normals[(i+1)%n]));
  // Eliminate the first n-1 rows, keeping the coupling to the last row.
  const last=n-1, diagonal=new Float64Array(last), tail=new Float64Array(last);
  tail[0]=coupling[last]; tail[last-1]=coupling[last-1];
  diagonal[0]=2;
  for(let i=1;i<last;i++) {
    const factor=coupling[i-1]/diagonal[i-1];
    diagonal[i]=2-factor*coupling[i-1];
    rhs[i]-=factor*rhs[i-1];
    tail[i]-=factor*tail[i-1];
  }
  let pivot=2;
  for(let i=0;i<last;i++) {
    pivot-=tail[i]*tail[i]/diagonal[i];
    rhs[last]-=tail[i]*rhs[i]/diagonal[i];
  }
  if(!(pivot>64*n*Number.EPSILON)) throw RangeError('Free surface flux equations lost rank.');
  const lambda=new Float64Array(n);
  lambda[last]=rhs[last]/pivot;
  for(let i=last-1;i>=0;i--) {
    const next=i+1<last ? coupling[i]*lambda[i+1] : 0;
    lambda[i]=(rhs[i]-next-tail[i]*lambda[last])/diagonal[i];
  }
  return samples.map((s,i)=>{
    const previous=(i+n-1)%n;
    return plus2(plus2(s.velocity,normals[i],lambda[i]),normals[previous],lambda[previous]);
  });
}

// A uniformly accelerating point against a translating/deforming straight
// edge produces a cubic orientation. Bracket simple roots between extrema
// and retain stationary roots within the polynomial's evaluation error.
function unitRoots(p) {
  const [c,b,a,d]=p;
  if(!d) return roots([c,b,a]).filter(t=>t>=0 && t<=1);
  const ev=t=>((d*t+a)*t+b)*t+c;
  const cuts=[0,...roots([b,2*a,3*d]).filter(t=>t>0 && t<1).sort((x,y)=>x-y),1];
  const result=[];
  for(const t of cuts) {
    const bound=16*Number.EPSILON*(((Math.abs(d)*t+Math.abs(a))*t+Math.abs(b))*t+Math.abs(c));
    if(Math.abs(ev(t))<=bound) result.push(t);
  }
  for(let k=1;k<cuts.length;k++) {
    let lo=cuts[k-1], hi=cuts[k], left=ev(lo), right=ev(hi);
    if(!left || !right || Math.sign(left)===Math.sign(right)) continue;
    for(let i=0;i<60;i++) {
      const mid=(lo+hi)/2, value=ev(mid);
      if(!value || mid===lo || mid===hi) { lo=mid; break; }
      if(Math.sign(value)===Math.sign(left)) lo=mid; else hi=mid;
    }
    result.push(lo);
  }
  return result;
}

function reachesEdge(r,dr,g,e,de) {
  const coefficients=op=>[op(e,r),op(e,dr)+op(de,r),op(e,g)+op(de,dr),op(de,g)];
  const polynomial=coefficients(cross2);
  let times;
  if(polynomial.every(v=>v===0)) {
    const q=coefficients(dot2);
    times=[0,1,...unitRoots(q),...unitRoots([q[0]-dot2(e,e),q[1]-2*dot2(de,e),q[2]-dot2(de,de),q[3]])];
  } else times=unitRoots(polynomial);
  return times.some(t=>{
    const edge=plus2(e,de,t), rel=plus2(plus2(r,dr,t),g,t*t), u=dot2(rel,edge), length2=dot2(edge,edge);
    const margin=32*Number.EPSILON*(length2+norm(edge)*norm(rel));
    return u>=-margin && u<=length2+margin;
  });
}

// A winding query also applies after an initially convex support deforms.
export function containsSurface(points,p) {
  let winding=0;
  for(let i=0;i<points.length;i++) {
    const a=points[i], b=points[(i+1)%points.length], e=sub2(b,a), r=sub2(p,a), d=cross2(e,r);
    if(d===0 && dot2(r,e)>=0 && dot2(sub2(p,b),e)<=0) return true;
    if(a[1]<=p[1] && b[1]>p[1] && d>0) winding++;
    if(a[1]>p[1] && b[1]<=p[1] && d<0) winding--;
  }
  return winding!==0;
}

function crossed(points,end) {
  const n=points.length, delta=points.map((p,i)=>sub2(end[i],p));
  for(let i=0;i<n;i++) {
    const j=(i+1)%n, e=sub2(points[j],points[i]), de=sub2(delta[j],delta[i]);
    if(norm(e)===0) return true;
    const axis=Math.abs(de[0])>Math.abs(de[1]) ? 0 : 1;
    if(de[axis]) {
      const t=-e[axis]/de[axis];
      if(t>=0 && t<=1 && norm(plus2(e,de,t))<=32*Number.EPSILON*norm(e)) return true;
    }
    for(let k=0;k<n;k++) {
      if(k===i || k===j) continue;
      const r=sub2(points[k],points[i]), dr=sub2(delta[k],delta[i]);
      if(reachesEdge(r,dr,[0,0],e,de)) return true;
      const l=(k+1)%n;
      if(k<=i || l===i) continue;
      const other=sub2(points[l],points[k]);
      const side=(edge,offset)=>Math.sign(cross2(edge,offset));
      if(side(e,r)*side(e,sub2(points[l],points[i]))<0 &&
         side(other,sub2(points[i],points[k]))*side(other,sub2(points[j],points[k]))<0) return true;
    }
  }
  return false;
}

export function restoreSurface(amount) {
  const points=amount.polygon.map(p=>[...p]), potential=[...amount.surfacePotential];
  if(points.length<3 || potential.length!==points.length || !potential.every(Number.isFinite) ||
     !points.every(p=>p.length===2 && p.every(Number.isFinite)))
    throw RangeError('A free boundary needs finite positions and one potential per vertex.');
  const {area}=surfaceMoments(points,potential);
  if(crossed(points,points)) throw RangeError('Free surface intersects itself.');
  return {points,potential,area};
}

export function surfaceAmount(surface) {
  return {polygon:surface.points.map(p=>[...p]),velocity:surfaceMoments(surface.points,surface.potential).mean,
    surfacePotential:[...surface.potential]};
}

function sweptSolid(points,end,solids,acceleration,h) {
  // Linear shape interpolation is in the accelerating center-of-mass frame.
  // Its world chord differs from the parabola by at most |a| h²/8 per axis.
  const bounds=[0,1].map(axis=>{
    const coordinates=[...points,...end].map(p=>p[axis]), allowance=Math.abs(acceleration[axis])*h*h/8;
    return [Math.min(...coordinates)-allowance,Math.max(...coordinates)+allowance];
  });
  const gravity=acceleration.map(x=>x*h*h/2);
  for(const body of solids) {
    const vertices=[...(body.polygons ?? []).flat(),...(body.segments ?? []).flat()];
    const travel=(body.velocity ?? [0,0]).map(x=>x*h);
    const near=vertices.length && bounds.every(([lo,hi],axis)=>{
      const values=vertices.map(p=>p[axis]);
      return Math.max(...values)+Math.max(0,travel[axis])>=lo && Math.min(...values)+Math.min(0,travel[axis])<=hi;
    });
    if(!near) continue;
    const edges=[...(body.segments ?? [])];
    for(const poly of body.polygons ?? []) {
      if(containsSurface(poly,points[0])) return true;
      for(let i=0;i<poly.length;i++) edges.push([poly[i],poly[(i+1)%poly.length]]);
    }
    if(vertices.some(p=>containsSurface(points,p))) return true;
    const movement=points.map((p,i)=>sub2(sub2(sub2(end[i],p),gravity),travel));
    for(const [a,b] of edges) {
      const fixed=sub2(b,a);
      for(let i=0;i<points.length;i++) {
        const j=(i+1)%points.length, edge=sub2(points[j],points[i]), de=sub2(movement[j],movement[i]);
        if(reachesEdge(sub2(points[i],a),movement[i],gravity,fixed,[0,0])) return true;
        for(const p of [a,b]) if(reachesEdge(sub2(p,points[i]),movement[i].map(x=>-x),gravity.map(x=>-x),edge,de)) return true;
        // An initial proper crossing may have both solid endpoints outside.
        const r=sub2(a,points[i]);
        if(Math.sign(cross2(edge,r))*Math.sign(cross2(edge,sub2(b,points[i])))<0 &&
           Math.sign(cross2(fixed,sub2(points[i],a)))*Math.sign(cross2(fixed,sub2(points[j],a)))<0) return true;
      }
    }
  }
  return false;
}

export function advanceSurface(surface,solids,acceleration,seconds,order) {
  const pending=reason=>({status:'unresolved',reason});
  if(solids.some(b=>b.angularVelocity)) return pending('rotating finite boundary sweep');
  const {points,potential}=surface, initial=surfaceMoments(points,potential), n=points.length;
  const local=points.map(p=>sub2(p,initial.center));
  const trace=potential.map((v,i)=>v-potential[0]-dot2(initial.mean,sub2(points[i],points[0])));
  const first=harmonicField(local,trace,order);
  const size=Math.max(...local.map(norm)), minEdge=Math.min(...local.map((p,i)=>norm(sub2(p,local[(i+1)%n]))));
  const maxSpeed=Math.max(...local.map(p=>norm(first.at(p).velocity)));
  let h=Math.min(seconds,maxSpeed>0 ? minEdge/(2*maxSpeed) : Infinity);
  if(!(h>0)) return pending('free surface time increment is unresolved');
  for(let attempt=0;attempt<16;attempt++,h/=2) {
    let next=local, nextTrace=trace, converged=false;
    for(let iter=0;iter<32;iter++) {
      const mid=local.map((p,i)=>plus2(p,sub2(next[i],p),.5));
      const midTrace=trace.map((v,i)=>(v+nextTrace[i])/2);
      const field=iter===0 ? first : harmonicField(mid,midTrace,order);
      const samples=mid.map(p=>field.at(p)), motion=edgeVelocities(mid,samples);
      const updated=local.map((p,i)=>plus2(p,motion[i],h));
      const df=samples.map(({velocity},i)=>dot2(sub2(motion[i],velocity.map(v=>v/2)),velocity));
      const updatedTrace=trace.map((v,i)=>v+h*(df[i]-df[0]));
      const positionError=Math.max(...next.map((p,i)=>norm(sub2(p,updated[i]))));
      const traceError=Math.max(...nextTrace.map((v,i)=>Math.abs(v-updatedTrace[i])));
      next=updated; nextTrace=updatedTrace;
      const scale=Math.max(size,maxSpeed*h);
      if(positionError<=64*Number.EPSILON*scale && traceError<=128*Number.EPSILON*scale*maxSpeed) {
        converged=true; break;
      }
    }
    if(!converged || crossed(local,next)) continue;
    const after=surfaceMoments(next,nextTrace);
    if(Math.abs(initial.area-after.area)>512*n*Number.EPSILON*initial.area) continue;
    // Uniform translation decouples from shape. Reconstruct its exact
    // center and momentum after advancing the internal shape in its own frame.
    const center=plus2(plus2(initial.center,initial.mean,h),acceleration,h*h/2);
    const mean=plus2(initial.mean,acceleration,h);
    const world=next.map(p=>plus2(center,sub2(p,after.center)));
    if(sweptSolid(points,world,solids,acceleration,h)) return pending('swept free surface meets a solid and requires a coupled boundary update');
    const carried=nextTrace.map((v,i)=>v-nextTrace[0]+dot2(sub2(mean,after.mean),sub2(next[i],next[0])));
    const area=surfaceMoments(world,carried).area;
    return {status:'advanced',elapsed:h,surface:{points:world,potential:carried,area},
      quality:first.quality(),solidDisplacements:new Map(solids.map(b=>[b.id,(b.velocity ?? [0,0]).map(v=>v*h)])),
      solidMotions:new Map(solids.map(b=>[b.id,{velocity:[...(b.velocity ?? [0,0])],angularVelocity:0}]))};
  }
  return pending('free surface midpoint or swept geometry failed to resolve');
}

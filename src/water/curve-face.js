// A linear observation of a translated parallelogram section is extremal
// on its four generators. Each generator is cubic in material depth.
import { dot, edgePlanes, length, plus, scale, signedDistance, sub } from './geometry.js';
import { cubicAt, cubicExtrema, restrict } from './curve-fibers.js';
import { separatedFraction, traceDeficit } from './curve-gap.js';
import { relativePlaneRows } from './volume-carry.js';

export function clippedSegment(a,b,face,eps) {
  let lo=0,hi=1;
  for(const side of edgePlanes(face)) {
    const x=signedDistance(side,a),y=signedDistance(side,b);
    if(Math.min(x,y)>eps) return [];
    if(x>eps) lo=Math.max(lo,x/(x-y));
    if(y>eps) hi=Math.min(hi,x/(x-y));
  }
  if(lo>hi) return [];
  const d=sub(b,a),p=plus(a,d,lo);
  return length(d)*(hi-lo)<=eps ? [p] : [p,plus(a,d,hi)];
}

export function chartFace(record,frame,shape) {
  const {s,owner}=record,{W,U,V,t0,dt}=frame;
  const d=restrict(s.displacement,t0,t0+dt);
  const generators=[[-.5,-.5],[-.5,.5],[.5,.5],[.5,-.5]].map(([u,v])=>{
    const bottom=plus(plus(frame.bottom,U,u),V,v);
    return d.map((c,i)=>plus(plus(bottom,W,i/3),c));
  });
  const eps=4*(shape.tolerance+Math.max(...owner.shapes.map(x=>x.tolerance)))+
    128*Number.EPSILON*Math.max(...d.map(length));
  const candidates=shape.hull.map(face=>{
    const traces=generators.map(row=>row.map(p=>signedDistance(face,p)));
    const extrema=traces.map(cubicExtrema);
    const gap=Math.min(...extrema.flat().map(z=>z.value));
    return {face,traces,extrema,gap};
  }).filter(c=>c.gap>=-eps).sort((a,b)=>b.gap-a.gap);
  if(!candidates.length) return null;
  const {face,traces,extrema,gap}=candidates[0],points=[];
  if(gap<=eps) {
    if(candidates.length>1) return null; // Several supporting normals at a corner.
    const active=traces.map((_,i)=>i).filter(i=>extrema[i].some(z=>z.value<=eps));
    if(active.length>2 || active.some(i=>Math.max(...traces[i])-Math.min(...traces[i])<=2*eps)) return null;
    // All generators differ only by a constant. At each extremizing
    // depth the touching set is a point or a line; its area is zero.
    for(const {t,value} of extrema[active[0]]) if(value<=eps) {
      const ends=active.map(i=>cubicAt(generators[i],t));
      for(const p of clippedSegment(ends[0],ends.at(-1),face,eps))
        if(!points.some(q=>length(sub(p,q))<=eps)) points.push(p);
    }
    if(!points.length) return null;
  }
  return {face,sites:points.map(point=>({point,normal:face.normal})),gap,eps,generators,velocity:restrict(s.velocity,t0,t0+dt)};
}

// In the rotating solid frame the face is fixed. The swept gap is a
// scalar cubic in depth at every time. Bound the exponential in time by
// its Bernstein coefficients and minimize each coefficient over depth.
export function sweptChartFace(geometry,water,solid,h,mean,relativeGravity,inspect=false,releaseScale=0) {
  const {face,generators,velocity,eps}=geometry,n=face.normal;
  const a=solid.gradient.map(row=>scale(row,h)),b=water.gradient.map(row=>scale(row,h));
  const na=Math.hypot(...a.flat()),nb=Math.hypot(...b.flat()),norm=na+nb;
  if(norm>12) return {safe:false,deficit:Infinity};
  const {left,product}=relativePlaneRows(n,a,b);
  const center=sub(water.center,solid.center),pole=dot(n,sub(face.points[0],solid.center));
  const quadratic=scale(relativeGravity,.5*h*h),travel=plus(scale(sub(water.velocity,solid.velocity),h),quadratic,-2);
  const c=left.map((row,k)=>dot(row,center)+(k ? dot(left[k-1],travel) : -pole)+(k>=2 ? dot(left[k-2],quadratic) : 0));
  const tail=(v,k,factorial)=>Math.exp(v)*v**k/factorial;
  const remainder=length(center)*tail(na,9,362880)+length(travel)*tail(na,8,40320)+length(quadratic)*tail(na,7,5040);
  const shear=velocity.map(v=>scale(sub(v,mean),h*water.curveAmplitude));
  let deficit=0;
  const witnesses=[],curves=[];
  for(const row of generators) {
    const coefficients=row.map((p,i)=>{
      const r=sub(p,water.center),v=shear[i];
      return [...c.map((x,k)=>x+dot(product[k],r)+(k ? dot(product[k-1],v) : 0)),
        -remainder-length(r)*tail(norm,9,362880)-length(v)*tail(norm,8,40320)];
    });
    const powers=coefficients[0].map((_,k)=>coefficients.map(a=>a[k]));
    if(inspect) curves.push(powers);
    const onMiss=inspect && ((t,correction)=>{
      const point=cubicAt(row,t);
      if(edgePlanes(face).every(side=>signedDistance(side,point)<=eps))
        witnesses.push({point,normal:n,gap:signedDistance(face,point),correction});
    });
    deficit=Math.max(deficit,traceDeficit(powers,h,eps,geometry.sites.length,onMiss));
  }
  return {safe:deficit===0,deficit,witnesses,release:deficit && inspect ? separatedFraction(curves,eps+releaseScale) : 0};
}

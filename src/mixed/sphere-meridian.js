// Inside a homogeneous, nonscattering ball all the reflected chords lie in
// one disk. A separating plane for that disk excludes a neighbour throughout
// the orbit, including returns at arbitrarily high order.
import {along,cross,dot,minus,times} from './region-geometry.js';

export function sphereMeridian(ball,neighbors,incident,work){
  if(!incident?.inside || !(incident.R<1) || ball.mat[3]<1)return;
  if(Math.abs(Math.hypot(...minus(incident.point,ball.c))-ball.r)>1e-8){
    work.sphereMeridianOffSurface=(work.sphereMeridianOffSurface??0)+1;return;
  }
  const n=incident.normal;
  if(Math.abs(dot(n,n)-1)>1e-10 || Math.abs(dot(incident.inside,incident.inside)-1)>1e-10){
    work.sphereMeridianNonunit=(work.sphereMeridianNonunit??0)+1;return;
  }
  const axis=cross(n,incident.inside),sine=Math.hypot(...axis);
  // An almost axial ray has no robustly determined meridian.
  if(sine<1e-9){work.sphereMeridianAxial=(work.sphereMeridianAxial??0)+1;return;}
  const k=times(axis,1/sine),guard=2e-5*(1+ball.r+Math.hypot(...ball.c));
  for(const b of neighbors){
    work.sphereMeridianSeparations=(work.sphereMeridianSeparations??0)+1;
    if(!b.r){
      // The projected plane normal has length |N x k| in this disk.
      const clearance=Math.abs(dot(b.n,minus(ball.c,b.c)))-ball.r*Math.hypot(...cross(b.n,k));
      if(clearance>guard)continue;
    }
    // The neighbour's entire axis-aligned bound lies on one side of the
    // meridian plane. Uncertain overlaps retain the finite-body search.
    let lo=0,hi=0;
    for(let j=0;j<3;j++){
      const a=k[j]*(b.lo[j]-ball.c[j]),z=k[j]*(b.hi[j]-ball.c[j]);
      lo+=Math.min(a,z);hi+=Math.max(a,z);
    }
    if(lo<=guard && hi>=-guard)return;
  }
  if(ball.contactLinks.some(l=>Math.abs(dot(k,minus(l.q,ball.c)))<=guard))return;
  work.sphereMeridianOrbits=(work.sphereMeridianOrbits??0)+1;
  const tangent=cross(k,n),sinDelta=2*incident.ct*sine,cosDelta=2*sine*sine-1;
  const sinExit=Math.min(1,sine*ball.mat[3]);
  let a=1,b=0,steps=0;
  return {advance(){
    const nextA=a*cosDelta-b*sinDelta; b=a*sinDelta+b*cosDelta;a=nextA;
    // Control accumulated roundoff while preserving the invariant incidence
    // at the critical angle. Refract the exit using the original exterior cos.
    if((++steps&31)===0){const length=Math.hypot(a,b);a/=length;b/=length;}
    work.sphereMeridianSteps=(work.sphereMeridianSteps??0)+1;
  },exit(){
    const origin=along(along(ball.c,n,ball.r*a),tangent,ball.r*b);
    const direction=along(times(n,incident.c*a-sinExit*b),tangent,incident.c*b+sinExit*a);
    work.sphereMeridianExits=(work.sphereMeridianExits??0)+1;
    return [origin,direction];
  },internal(){
    return along(times(n,-incident.ct*a-sine*b),tangent,-incident.ct*b+sine*a);
  }};
}

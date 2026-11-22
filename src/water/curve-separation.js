// Disjoint occupied components have neither a shared chord nor a pressure
// constraint. Their existing solves can be composed while a separating
// axis survives the complete drift, including gravity and rotation.
import { chartBox } from './curve-fibers.js';
import { length, sub } from './geometry.js';

export function separateChart(record,solids,compileDry) {
  const {owner,s}=record;
  const dMax=Math.max(...s.displacement.map(length));
  const speedSpan=Math.max(...s.velocity.flatMap(a=>s.velocity.map(b=>length(sub(a,b)))));
  const waterBoxes=owner.shapes.map(shape=>chartBox(shape,s));
  function separatedFraction(solid,pad,travel,gravity) {
    let fraction=Infinity;
    for(const w of waterBoxes) for(const part of solid.shapes) {
      let best=0;
      for(let i=0;i<3;i++) {
        const eps=w.eps+part.tolerance,upper=w.lo[i]-part.max[i]-eps,lower=part.min[i]-w.hi[i]-eps;
        if(upper>0) best=Math.max(best,upper/(pad+gravity[i]+Math.max(0,travel[i])));
        if(lower>0) best=Math.max(best,lower/(pad+gravity[i]+Math.max(0,-travel[i])));
      }
      fraction=Math.min(fraction,best);
    }
    return fraction;
  }
  const zero=[0,0,0];
  if(!solids.every(o=>separatedFraction(o,0,zero,zero)>0)) return null;
  let dry;
  return (method,h,options,waterResult)=>{
    dry ??= compileDry();
    const dryResult=dry[method](h,options);
    if(dryResult.status==='unresolved') return null;
    const wp=waterResult.projection ?? waterResult,sp=dryResult.projection ?? dryResult;
    const projection={...wp,responses:new Map([...wp.responses,...sp.responses]),contacts:[...wp.contacts,...sp.contacts],
      supportPieces:wp.supportPieces+sp.supportPieces,sourcePieces:wp.sourcePieces+sp.sourcePieces,
      ownerSpeedRmsBounds:new Map([...wp.ownerSpeedRmsBounds,...sp.ownerSpeedRmsBounds]),
      speedRmsBound:Math.max(wp.speedRmsBound,sp.speedRmsBound),
      normalVelocityResidual:Math.max(wp.normalVelocityResidual,sp.normalVelocityResidual),separatedSolidOwners:solids.length};
    if(method==='step') {
      const water=wp.responses.get(owner.id),G=h*Math.hypot(...water.gradient.flat());
      const radius=Math.max(...owner.shapes.flatMap(shape=>shape.vertices.map(v=>length(sub(v,water.center)))))+dMax;
      const strain=Math.expm1(G)*radius+Math.exp(G)*h*Math.abs(water.curveAmplitude)*speedSpan;
      // A fractional exponential displacement is bounded by that
      // fraction times expm1(G). A rigid point travels at most r*angle.
      // Use the gravity derivative supremum throughout the proposed drift.
      const gravity=(options.acceleration ?? zero).map(x=>h*h*Math.abs(x));
      let safe=Infinity;
      for(const o of solids) {
        const r=sp.responses.get(o.id),rotation=o.length*h*length(r.angularVelocity);
        const travel=sub(r.velocity,water.velocity).map(x=>h*x);
        safe=Math.min(safe,separatedFraction(o,strain+rotation,travel,gravity));
      }
      if(!(safe>1)) return {status:'unresolved',projection,
        reason:'a swept separation bound closed before the end of the curved material interval',
        suggestedSeconds:safe>0 ? h*Math.min(1-1e-8,safe*(1-1e-8)) : undefined};
    }
    return method==='project' ? projection : {...waterResult,solids:dryResult.solids,projection};
  };
}

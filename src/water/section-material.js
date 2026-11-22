// Candidate material clock for an invariant span. The projection chooses a
// velocity. Its support map supplies the time of its next geometry change.
// A failed continuation returns the last committed amount and elapsed time.
import { compileWaterSection, sectionBodies } from './section-projection.js';
import { plus2 } from './section-boundary.js';
import { advanceSurface, containsSurface, restoreSurface, surfaceAmount } from './section-free-surface.js';
import { harmonicField } from './section-harmonic.js';

function movedSolid(body,event) {
  const translation=event.solidDisplacements.get(body.id);
  const move=p=>plus2(p,translation);
  const result={...body,...event.solidMotions.get(body.id),center:move(body.center ?? [0,0])};
  if(body.polygons) result.polygons=body.polygons.map(poly=>poly.map(move));
  if(body.segments) result.segments=body.segments.map(edge=>edge.map(move));
  return result;
}

export function createSectionMaterial(input) {
  const {span,density=1000,panelLength,harmonicOrder=4}=input;
  if(!Number.isInteger(harmonicOrder) || harmonicOrder<1 || harmonicOrder>8)
    throw RangeError('Harmonic order must be an integer from one to eight.');
  const options={span,density,panelLength};
  let solids=structuredClone(input.solids ?? []);
  const saved=input.water.filter(p=>p.surfacePotential!==undefined);
  if(saved.length && input.water.length!==1) throw RangeError('Multiple independent free potential traces need a coupled contact solve.');
  if(!(span>0 && density>0 && panelLength>0 && [span,density,panelLength].every(Number.isFinite)))
    throw RangeError('Expected positive water span, density and panel length.');
  let surface=saved.length ? restoreSurface(saved[0]) : null;
  if(surface) sectionBodies(solids);
  let compiled=surface ? null : compileWaterSection({...options,water:input.water,solids});
  let field;
  let time=0;
  const volume=()=>surface ? surface.area*span : compiled.volume;
  const initialVolume=volume();

  function snapshot() {
    return {time,volume:volume(),initialVolume,harmonicOrder,amounts:surface ? [surfaceAmount(surface)] : compiled.amounts(),solids:structuredClone(solids)};
  }

  function velocityAt(point) {
    if(point.length!==2 || !point.every(Number.isFinite)) throw RangeError('Expected a finite section point.');
    if(!surface) return compiled.velocityAt(point);
    if(!containsSurface(surface.points,point)) return null;
    field ??= harmonicField(surface.points,surface.potential,harmonicOrder);
    return field.at(point).velocity;
  }

  function advance(seconds,{acceleration=[0,0]}={}) {
    const start=time, target=start+seconds, events=[];
    if(!Number.isFinite(seconds) || seconds<0 || !Number.isFinite(target) || (seconds>0 && target===start))
      throw RangeError('Duration is outside the material clock range.');
    if(acceleration.length!==2 || !acceleration.every(Number.isFinite)) throw RangeError('Expected finite planar acceleration.');
    function pending(reason) {
      return {status:'unresolved',reason,elapsed:time-start,remaining:target-time,events};
    }
    while(time<target) {
      const begin=time, interval=target-begin;
      let projection,event,next,nextSurface;
      try {
        let free=surface;
        if(!free) {
          projection=compiled.project({seconds:interval,acceleration});
          event=projection.advanceSupport();
          if(event.status==='unresolved' && event.reason==='deforming occupied support') free=projection.freeSurface();
        }
        if(free) event=advanceSurface(free,solids,acceleration,interval,harmonicOrder);
        if(event.status==='unresolved') return pending(event.reason);
        if(!(event.elapsed>0) || time+event.elapsed===time)
          return pending('contact requires a new swept support at the current time');
        const moved=solids.map(body=>movedSolid(body,event));
        nextSurface=event.surface;
        if(!nextSurface) next=compileWaterSection({...options,water:event.amounts,solids:moved});
        // A changed pose may expose a faulty sweep or an ambiguous overlap.
        // Check the complete amount before making that geometry authoritative.
        const nextVolume=nextSurface ? nextSurface.area*span : next.volume;
        const count=nextSurface ? nextSurface.points.length : event.amounts.length;
        const limit=512*Number.EPSILON*Math.max(initialVolume,nextVolume)*(1+count);
        if(Math.abs(nextVolume-initialVolume)>limit) return pending('advanced geometry changed the retained volume');
        solids=moved;
      } catch(error) {
        if(!(error instanceof RangeError)) throw error;
        return pending(error.message);
      }
      compiled=next;
      surface=nextSurface;
      field=undefined;
      time=event.elapsed===interval ? target : time+event.elapsed;
      if(event.status==='contact' || projection?.pressureUnknowns>0 || nextSurface)
        events.push({time:begin,until:time,solidContacts:event.solids ?? [],
          waterContacts:event.waterContacts ?? [],loads:projection?.loads ?? new Map(),
          pressureUnknowns:projection?.pressureUnknowns ?? 0,
          ...(nextSurface ? {harmonicOrder,...event.quality} : {})});
    }
    return {status:'advanced',elapsed:time-start,remaining:0,events};
  }
  return {advance,snapshot,velocityAt,get time(){return time;}};
}

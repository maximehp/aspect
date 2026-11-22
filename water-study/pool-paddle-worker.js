import { createPaddlePool } from '../src/fluid/paddle-pool.js';
import { pool,strokePhases } from './pool-stroke.js';

const model=createPaddlePool(pool);
let previousStroke,previousHold,phases;
function reset(stroke,hold){
  let start=0;
  phases=strokePhases(stroke==='quiet',hold).map(phase=>{
    const count=Math.max(1,Math.ceil(phase.duration*60));
    const item={...phase,start,count,h:phase.duration/count,states:[]};
    start+=phase.duration;
    return item;
  });
  phases[0].states.push(model.initial());
  previousStroke=stroke;previousHold=hold;
}
// Keep already visited states for backward seeking. A partial frame never
// becomes the starting point for later integration.
self.onmessage=({data:{time,stroke,hold,id}})=>{
  if(stroke!==previousStroke || hold!==previousHold)reset(stroke,hold);
  let state,active;
  for(const part of phases){
    if(!part.states.length)part.states.push(state);
    const elapsed=Math.max(0,Math.min(part.duration,time-part.start));
    const finished=time>=part.start+part.duration-1e-10;
    const index=finished?part.count:Math.min(part.count,Math.floor(elapsed/part.h));
    while(part.states.length<=index)part.states.push(model.step(part.states.at(-1),part.h,part.drive));
    state=part.states[index];active=part;
    if(!finished){
      const fraction=elapsed-index*part.h;
      if(fraction>1e-12)state=model.step(state,fraction,part.drive);
      break;
    }
  }
  const impulse=active.drive===null?state.impulse[0]-active.states[0].impulse[0]:0;
  const phase=time===0?'Ready':stroke==='quiet'&&active.name==='Driving'?'Undisturbed':active.name;
  self.postMessage({id,phase,position:state.q,energy:model.energy(state).fluid,impulse});
};
self.postMessage({traces:[]});

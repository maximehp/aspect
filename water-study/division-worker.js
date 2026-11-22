import {capillaryTransform} from '../src/fluid/capillary-transform.js';
import {densityPlane,phaseComponents} from '../src/fluid/capillary-section.js';
import {bridge,box,material,lobeImpulse,axialGap} from './capillary-bridge.js';

const model=capillaryTransform({degree:9,lengths:box,material});
const history=[model.initial(bridge)],branches={};
const step=.004,kickFrame=30,size=160;
self.onmessage=({data:{frame,forcing,id}})=>{
  const index=Math.max(0,Math.min(forcing==='reverse'?60:40,Math.round(frame)));
  while(history.length<=Math.min(index,kickFrame))history.push(model.step(history.at(-1),step));
  let s=history[index];
  if(index>=kickFrame){
    const states=branches[forcing]??=[forcing==='kick'?model.impulse(history[kickFrame],lobeImpulse()):forcing==='reverse'?model.reverseFlow(history[kickFrame]):history[kickFrame]];
    while(states.length<=index-kickFrame)states.push(model.step(states.at(-1),step));
    s=states[index-kickFrame];
  }
  const section=densityPlane(model,s,2,0,size);
  const [components]=phaseComponents(model,s,24,[2]);
  const velocities=[-1,1].map(sign=>model.sample(s,[sign*Math.PI/2,0,0]).velocity[1]);
  self.postMessage({id,index,image:section.values,size,components,velocities,gap:axialGap(model,s)},[section.values.buffer]);
};

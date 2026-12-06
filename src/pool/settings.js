import {materials,POOL_CAMERA} from './scene.js';
import {snowmelt} from './snowmelt.js';
import {harbour} from './signal-harbour.js';
import {oculus} from './oculus-court.js';

const arcade={title:'Arcade pool',camera:POOL_CAMERA,angle:-57,sunHeight:.96,materials,
  sunlight:[2.40,1.82,1.15],absorption:[.39,.087,.056],skyLow:[.69,1.10,1.80],skyHigh:[.065,.27,.90],
  caption:'A 10 cm paddle stroke sends waves through the tiled basin. Follow the cork from the deck, or dive beneath the arcade’s reflection.'};
function landscape(spec){
  const palette=materials.slice();
  [palette[0],palette[1],palette[2]]=[spec.deck,spec.basin,spec.rim];
  const indices={};
  for(const [key,finish] of Object.entries(spec.finishes)){
    indices[key]=palette.length;palette.push(finish);
  }
  return {...spec,materials:palette,surround:mesh=>spec.build(mesh,indices)};
}
export const waterSettings={pool:arcade,snowmelt:landscape(snowmelt),harbour:landscape(harbour),oculus:landscape(oculus)};

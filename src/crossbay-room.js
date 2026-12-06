// Fresh validation layout specified after the common projection/contact policy was fixed.
import {roundedBox} from './rounded-box.js';
export function crossbayScene(){
 const panel=(id,center,axisU,axisV,color)=>({id,center,axisU,axisV,color});
 const sheets=[
  panel('deck',[0,0,0],[1.48,0,.18],[-.12,0,.97],[.37,.69,.46]),
  panel('return',[-.12,.74,-.79],[1.48,0,.18],[.02,.74,.12],[.83,.56,.62]),
  panel('floating shelf',[.18,.48,-.13],[.87,.07,-.29],[.16,-.03,.40],[.28,.49,.76]),
  panel('upright',[.24,.69,-.18],[.18,0,.49],[.02,.61,-.01],[.64,.27,.16]),
  {...panel('strip',[-.22,1.48,-.30],[.76,.13,.18],[.05,.02,-.17],[.21,.36,.49]),
   emission:[{powers:[0,0,0],rgb:[.52,.32,.17]},{powers:[2,0,0],rgb:[.22,.13,.31]}]}];
 const axes=[[1,0,0],[0,1,0],[0,0,1]],angle=-.54,c=Math.cos(angle),s=Math.sin(angle);
 return {rectangles:sheets,roundedBoxes:[
  roundedBox('sphere',[-.71,.263,.26],axes,[.23,.23,.23],.23,[.55,.48,.79]),
  roundedBox('rail',[.69,.105,.46],[[c,0,s],[0,1,0],[-s,0,c]],[.48,.09,.105],.047,[.27,.74,.52])],
  lightPosition:[1.18,1.67,.89],lampRGB:[2.3,2.7,1.5]};
}

export const CROSSBAY_CAMERA = {
  position:[2.65,1.9,2.86],
  yaw:Math.atan2(-2.65,2.91),
  pitch:Math.atan2(-1.25,Math.hypot(2.65,2.91)),
  fov:2*Math.atan(.46),
};

export function crossedShelves(card='matte',nearWall=false,intensity=1) {
  const room=crossbayScene();
  if(card!=='absent')room.rectangles.push({
    id:'freestanding card',center:[-.97,.78,.56],axisU:[0,.19,.03],axisV:[.085,-.015,.24],
    color:card==='black'?[0,0,0]:[.78,.58,.32],
  });
  if(nearWall)room.lightPosition=[.78,1.44,-.56];
  room.lampRGB=room.lampRGB.map(x=>x*intensity);
  return room;
}

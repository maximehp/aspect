// Bound the actual north-wall lamp aperture from the current authored pose.
// Each comparison solid contains the rounded box or is contained by it.
import {buildRoom} from '../src/room.js';
import { shadowVolume } from '../src/visibility.js';
import { partitionReceiver, projectedFootprint } from '../research/lighting/aperture-partition.js';

export function cavityLampApertures(edits) {
  const scene=buildRoom(edits), wall=scene.rectangles.find(r=>r.id==='north-wall');
  const paper=scene.rectangles.find(r=>r.id==='print-paper');
  const gap=paper.center[2]-wall.center[2];
  // The only material entered between these two planes must be the two faces.
  // Sheets ending at the room perimeter cannot obstruct their interior segments.
  const wallX=wall.axisU[0], wallY=wall.axisV[1];
  function intersectsGap(s) {
    if(s===paper || s===wall) return false;
    const ext=s.axes ? [0,1,2].map(k=>s.axes.reduce((a,v,i)=>a+Math.abs(v[k])*s.halfSize[i],0))
      : [0,1,2].map(k=>Math.abs(s.axisU[k])+Math.abs(s.axisV[k]));
    return Math.abs(s.center[0]-wall.center[0]) < wallX+ext[0] &&
      Math.abs(s.center[1]-wall.center[1]) < wallY+ext[1] &&
      s.center[2]+ext[2]>wall.center[2] && s.center[2]-ext[2]<wall.center[2]+gap;
  }
  if([...scene.rectangles,...scene.roundedBoxes].some(intersectsGap))
    throw Error('An intervening surface requires a different cavity transfer.');
  function footprint(s) {
    return projectedFootprint(wall,shadowVolume(s,scene.lightPosition));
  }
  const planar=scene.rectangles.filter(r=>r!==wall).map(footprint).filter(Boolean);
  function lit(outer) {
    const projected=[...planar];
    for(const box of scene.roundedBoxes) {
      const half=box.halfSize.map(v=>outer?v:v-box.radius+box.radius/Math.sqrt(3));
      const axes=box.axes.map((v,i)=>v.map(k=>k*half[i]));
      for(let i=0;i<3;i++) for(const sign of [-1,1]) {
        const center=box.center.map((v,k)=>v+sign*axes[i][k]);
        const p=footprint({center,axisU:axes[(i+1)%3],axisV:axes[(i+2)%3]});
        if(p) projected.push(p);
      }
    }
    return partitionReceiver(projected).filter(p=>p.lit).map(p=>p.uv.map(([u,v])=>
      [wall.center[0]+u*wallX,wall.center[1]+v*wallY]));
  }
  return {lower:lit(true),upper:lit(false)};
}
if(import.meta.url===new URL(process.argv[1],'file:').href)
  console.log(JSON.stringify(cavityLampApertures(JSON.parse(process.argv[2] || '{}'))));

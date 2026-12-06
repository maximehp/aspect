// Every straight light segment lies in the convex hull of its two endpoint
// sets. A pane or mirror separates two such hulls. Exclude whole authored
// bodies from a receiver/source pair before examining any camera region.
import {pencilEnvelope as envelope,outsideEnvelope as excluded} from './pencil-envelope.js';
export function materialSourceCandidates(shapes,owner,path,work){
  const s=shapes[owner];
  const receiver=!s.r?s.v:Array.from({length:8},(_,j)=>s.lo.map((v,k)=>j&(1<<k)?s.hi[k]:v));
  if(path.gate && path.mirror)return [shapes,shapes];
  const aperture=path.gate??path.mirror;
  const cones=aperture?[envelope([...receiver,...aperture.v]),envelope([...aperture.v,...path.lamp.v])]:
    [envelope([...receiver,...path.lamp.v])];
  const lists=cones.map(hull=>shapes.filter(s=>{
    work.fieldConeCandidateTests=(work.fieldConeCandidateTests??0)+1;
    return !excluded(s,hull);
  }));
  work.lightingBlockerSearches+=lists.length;work.lightingBlockerCandidates+=shapes.length*lists.length;
  if(path.mirror)return lists;
  return [shapes.filter(s=>lists.some(items=>items.includes(s)))];
}

export function planarSourceField(s,l){
  return !s.r && s.nd===1 && !l.mirror;
}

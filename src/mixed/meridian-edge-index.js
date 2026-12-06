import {cross,dot,minus,unit} from './region-geometry.js';

// Between two vertex azimuths the same finite tetrahedral edges cross the
// meridian. Use that exact interval to share their directory across sweeps.
export function meridianEdgeIndex(axis,C,edges){
  const u=unit(cross(axis,Math.abs(axis[0])<.8?[1,0,0]:[0,1,0])),v=cross(axis,u);
  const azimuth=d=>{const a=Math.atan2(dot(d,v),dot(d,u));return a<0?a+Math.PI:a===Math.PI?0:a;};
  const events=[],permanent=[],atZero=new Set();
  for(const edge of edges){
    const a=minus(edge.a.q,C),b=minus(edge.b.q,C);
    if(Math.hypot(dot(a,u),dot(a,v))<1e-10 || Math.hypot(dot(b,u),dot(b,v))<1e-10){
      permanent.push(edge);continue;
    }
    const lo=Math.min(azimuth(a),azimuth(b)),hi=Math.max(azimuth(a),azimuth(b)),mid=(hi+lo)/2;
    const s=Math.sin(mid),c=Math.cos(mid),height=d=>c*dot(d,v)-s*dot(d,u);
    const interior=height(a)*height(b)<0;
    if(!interior)atZero.add(edge);
    events.push([lo,edge,interior],[hi,edge,!interior]);
  }
  events.sort((a,b)=>a[0]-b[0]);
  const angles=[],edits=[];
  for(const [angle,edge,on] of events){
    if(angle!==angles.at(-1)){angles.push(angle);edits.push([]);}
    edits.at(-1).push([edge,on]);
  }
  const cache=new Map(),active=new Set(atZero);
  // Checkpoints bound the replay of finite insertions and removals on
  // random-access meridians. No receiver coordinates are discretized.
  const stride=64,checkpoints=[];
  for(let i=0;i<edits.length;i++){
    if(i%stride===0)checkpoints.push([...active]);
    for(const [edge,on] of edits[i])if(on)active.add(edge);else active.delete(edge);
  }
  return e=>{
    const angle=azimuth(e);let lo=0,hi=angles.length;
    while(lo<hi){const m=(lo+hi)>>1;if(angles[m]<=angle)lo=m+1;else hi=m;}
    if(Math.abs((angles[lo]??Math.PI)-angle)<1e-10 || Math.abs(angle-(angles[lo-1]??0))<1e-10)return edges;
    if(cache.has(lo))return cache.get(lo);
    const start=Math.floor(Math.max(0,lo-1)/stride)*stride,set=new Set(checkpoints[start/stride]??atZero);
    for(let i=start;i<lo;i++)for(const [edge,on] of edits[i])if(on)set.add(edge);else set.delete(edge);
    const list=[...permanent,...set].sort((a,b)=>a.id-b.id);cache.set(lo,list);return list;
  };
}

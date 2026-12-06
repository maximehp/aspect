import {materialSegments} from '../../src/mixed/material-pages.js';
// Prepare independent intrinsic receiver charts and discard their scratch
// arenas before visiting another receiver. Only reachable programs cross
// the worker boundary. The parent interns them in scene order.
import {parentPort} from 'node:worker_threads';
import {zoneLayout,compileLightingZones} from '../../src/mixed/lighting-zones.js';
import {expressionStore,sceneGeometry,times,unit} from '../../src/mixed/region-geometry.js';
import {apertureCompiler} from '../../src/mixed/region-apertures.js';
import {materialApertureField} from '../../src/mixed/material-aperture-field.js';
import {packetDomains,displacedMedia} from '../../src/mixed/packet-domains.js';

let context;
parentPort.on('message',({packet,id})=>{
  if(packet){
    const {geo,bank,shader}=packet,layout=zoneLayout(shader);
    const shapes=sceneGeometry(geo,bank),zones=compileLightingZones(geo,bank,layout,768,true,false,false).words;
    context={bank,shapes,zones,layout,domains:packetDomains(shader),displaced:displacedMedia(shader),cache:{}};
    return;
  }
  const {bank,shapes,zones,layout,domains,displaced,cache}=context,s=shapes[id];
  const start=performance.now(),store=expressionStore(),work=new Proxy({},{get:(o,k)=>o[k]??0});
  const local=apertureCompiler(shapes,bank,layout,store,work,zones,domains,cache);
  const chart=materialApertureField(shapes,bank,layout,store,work,zones,domains,cache,local,displaced,'paged');
  function region(normal,j,face){
    try{return chart.region(s,normal,j,face);}
    catch(err){throw new Error('Material receiver '+id+', source '+j+', face '+(face??-1)+', normal '+normal.join(','),{cause:err});}
  }
  if(s.r===0){
    for(const side of [0,1])for(const {j} of chart.terms)region(times(s.n,1-2*side),j);
  }else{
    for(let mask=1;mask<7;mask++)for(let signs=0;signs<8;signs++){
      if(signs&~mask)continue;
      const k=31-Math.clz32(mask),normal=times(unit(s.v[k]),signs&(1<<k)?-1:1);
      for(const {j} of chart.terms)region(normal,j,mask+8*signs);
    }
  }
  const field=cache.materialApertures,segments=materialSegments(field);
  const pages=segments.map(p=>p.words.slice()),indices=new Map(segments.map((p,i)=>[p.offset,i]));
  const roots=[...field.roots].map(([key,addr])=>[key,addr,indices.get(field.pageOrigins?.get(key)??0)]);
  const bytes=pages.reduce((total,p)=>total+p.byteLength,0);
  const stats={id,sourceBytes:bytes,reachableBytes:bytes,charts:roots.length,ms:performance.now()-start,work:{...work}};
  delete cache.materialApertures;
  parentPort.postMessage({roots,pages,stats},pages.map(p=>p.buffer));
});

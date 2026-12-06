import {compilePoolGeometry,sunDirection} from './geometry-field.js';
import {packetKey,unpack} from './packet.js';
import {waterSettings} from './settings.js';
let geometry,previous,sentKey,opening,openingKey;
async function openingPacket(setting){
  const [key,response]=await Promise.all([packetKey(url=>fetch(url).then(r=>{
    if(!r.ok)throw Error('Missing pool authoring source');return r.text();
  }),0,waterSettings[setting].angle,'off',setting),fetch(new URL('../../assets/pool/'+(setting==='pool'?'gallery':setting)+'.bin.gz',import.meta.url))]);
  if(!response.ok)return null;
  return unpack(await new Response(response.body.pipeThrough(new DecompressionStream('gzip'))).arrayBuffer(),key);
}
self.onmessage=async({data:{offset,angle,pourSetup,setting='pool'}})=>{
  try{
    const start=performance.now(),key=[setting,offset,pourSetup].join('/');
    const site=waterSettings[setting];
    if(openingKey!==setting){opening=null;openingKey=setting;}
    const cached=offset===0&&angle===site.angle&&pourSetup==='off'?
      await (opening??=openingPacket(setting).catch(()=>null)):null;
    let packet,work={sceneCompilations:0,transferIntegrations:0,equilibriumSolves:0};
    if(cached){
      packet={...cached,tree:sentKey===key?null:cached.tree.slice(),triangles:cached.triangles.slice()};
    }else{
      const changed=key!==previous;
      if(changed){geometry=compilePoolGeometry(offset,48,pourSetup,site);previous=key;}
      const equilibrium=geometry.settle(sunDirection(angle,site.sunHeight));
      packet={triangles:geometry.pack(),tree:sentKey===key?null:geometry.tree.slice(),roots:geometry.roots,equilibrium};
      work={sceneCompilations:Number(changed),transferIntegrations:changed?geometry.work.transferIntegrations:0,equilibriumSolves:1};
    }
    sentKey=key;
    self.postMessage({...packet,cached:Boolean(cached),work,ms:performance.now()-start},
      packet.tree?[packet.triangles.buffer,packet.tree.buffer]:[packet.triangles.buffer]);
  }catch(error){self.postMessage({error:error.message});}
};

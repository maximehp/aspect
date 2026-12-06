import {paneProjectionWGSL} from './pane-projection.js';
// A terminal leaf supplies a visible plane and material expression. Project
// its air segment before shading. Both kernels use the same sample address;
// the air completion stamp participates in the normal tile repair protocol.
export function terminalProjection(source) {
  const entry=source.match(/@compute @workgroup_size\(4,CAMERA_SAMPLE_Y\) fn cameraSamples\([^]*?\n\}/)?.[0];
  const call='hasViewProgram=true;filmUV=filmPosition(pixel,off);var L=radiance(view.eye.xyz,d);';
  if(!entry?.includes(call) || !source.includes('fn dustRegion('))return source;
  const locate=`hasViewProgram=true;filmUV=filmPosition(pixel,off);
    let root=i32(viewRegions[0].x);var expr:vec2i;
    if(tileDescriptor.z>0u){
      let index=i32(tileDescriptor.z)-1;expr=surfaceExpression(index);
      let row=vec4i(viewRegions[i32(viewRegions[0].y)+index]);terminalSpan=row.z-2;
      if(row.z<0){expr=sphereRegion(row,filmUV);}
    }else{expr=viewExpression(filmUV,root);}`;
  const general=entry.replace(call,locate+'if(viewTerminal || paneLeaf(root,expr)>=0){return;}var L=radiance(view.eye.xyz,d);');
  const prefix=entry.slice(0,entry.indexOf(call)).replace('fn cameraSamples(', 'fn cameraTerminalMedium(');
  const select=locate+'if(!viewTerminal){return;}let air=16u*TILE_SIDE*TILE_SIDE+4u*addr;';
  const medium=prefix+select+`
    let eye=view.eye.xyz;let hit=regionHit(eye,d,-1,expr);
    dustChart=i32(viewRegions[root].y);dustShort=false;dustUV=filmUV;
    let medium=segment(eye,d,hit.t,true);
    samples[air+1u]=vec4f(medium.T,hit.t);
    samples[air+2u]=vec4f(hit.n,bitcast<f32>(2u*u32(hit.id+1)+u32(hit.side)));
    samples[air+3u]=vec4f(d,0);
    samples[air]=vec4f(medium.S,bitcast<f32>(0x3f800000u+cameraTileStamp()));
  }`;
  const surface=entry.replace('fn cameraSamples(', 'fn cameraTerminalSamples(')
    .replace(call,select+`
      let scatter=samples[air];if(bitcast<u32>(scatter.w)!=0x3f800000u+cameraTileStamp()){return;}
      let t=samples[air+1u];let face=samples[air+2u];let tag=bitcast<u32>(face.w);
      let hit=Hit(i32(tag/2u)-1,t.w,face.xyz,i32(tag&1u));cameraFirstHit=hit;
      let incoming=samples[air+3u].xyz;var L=scatter.xyz;
      if(hit.id>=0){L+=t.xyz*settled(hit.id,view.eye.xyz+incoming*hit.t,hit.side,-incoming);}`)
    .replace('directImage(view.eye.xyz,d)','directImage(view.eye.xyz,incoming)');
  const paneSelect=locate+'if(viewTerminal){return;}let pair=paneLeaf(root,expr);if(pair<0){return;}let at=paneAirAddress(addr);';
  const paneAir=prefix.replace('fn cameraTerminalMedium(', 'fn cameraPaneMedium(')+paneSelect+
    'preparePaneAir(root,expr,pair,view.eye.xyz,d,at);\n}';
  const pane=entry.replace('fn cameraSamples(', 'fn cameraPaneSamples(')
    .replace(call,paneSelect+'if(bitcast<u32>(samples[at].w)!=0x3f800000u+cameraTileStamp()){return;}var L=paneDrawing(expr,at);');
  return (source.replace(entry,[general,medium,surface,paneAir,pane].join('\n'))+paneProjectionWGSL)
    .replaceAll('gid.y*TILE_SIDE+gid.x','gid.y*sampleSide()+gid.x')
    .replaceAll('16u*TILE_SIDE*TILE_SIDE','sampleSlots()')
    .replace('var<uniform> tileOrigin: vec2u;','var<uniform> tileDescriptor: vec4u;')
    .replaceAll('tileOrigin+', 'tileDescriptor.xy+')
    .replaceAll('tileOrigin.x','tileDescriptor.x').replaceAll('tileOrigin.y','tileDescriptor.y')+
    `fn sampleSide()->u32{return select(TILE_SIDE,min(8u,TILE_SIDE),view.size.y<=180u);}
     fn sampleSlots()->u32{return sampleSide()*sampleSide()*select(4u,16u,view.size.y<=180u);}`;
}

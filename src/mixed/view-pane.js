// Each leaf of a planar pane chart refers to a settled surface and an air
// expression. If both terms end on certified planes, evaluate this composed
// expression in the packet's contribution order. Share the radiance arithmetic
// with the general continuation so the Metal kernel has one lighting call site.
export function terminalPaneShader(source) {
  if (!source.includes('fn dustRegion(')) return source;
  const tag = 'struct Branch {p:vec3f,d:vec3f,w:vec3f,owner:i32,chart:i32}';
  const loop = 'while(pending>0){\n    pending--;var q=stack[pending];';
  const split =
    'stack[pending]=Branch(q.p,ld,lw,h.id,select(roots.x,roots.y,smallR));pending++;q.w=sw;q.d=sd;q.chart=select(roots.y,roots.x,smallR);';
  if (
    ![tag, loop, split, 'var drawing=viewExpression(filmUV,beam);', 'let smallR=max(rw.x'].every((marker) =>
      source.includes(marker),
    )
  )
    return source;
  return source
    .replace(tag, tag.replace('chart:i32', 'chart:i32,surfaceID:i32,light:i32'))
    .replace(
      /Branch\(eye,dir,vec3f\(1\),-1,select\(-1,i32\(viewRegions\[0\].x\),hasViewProgram\)\)/,
      'Branch(eye,dir,vec3f(1),-1,select(-1,i32(viewRegions[0].x),hasViewProgram),-2,-1)',
    )
    .replaceAll('Branch(q.p,ld,lw,h.id,-1)', 'Branch(q.p,ld,lw,h.id,-1,-2,-1)')
    .replace(
      loop,
      'var second:Branch;var hasSecond=false;while(pending>0 || hasSecond){\n    var q:Branch;if(hasSecond){q=second;hasSecond=false;}else{pending--;q=stack[pending];}',
    )
    .replace(
      'var drawing=viewExpression(filmUV,beam);',
      `var drawing=vec2i(q.surfaceID,-1);
      if(q.surfaceID== -2){drawing=viewExpression(filmUV,beam);}else{viewLightOwner=q.surfaceID;viewLightProgram=q.light;}q.surfaceID=-2;`,
    )
    .replace(
      'let smallR=max(rw.x',
      `var surfaceID=vec2i(-2);var light=vec2i(-1);
        if(all(roots>=vec2i(0)) && s.pad0.y==0.){
          let r=viewExpression(filmUV,roots.x);let ok=viewTerminal;let rLight=viewLightProgram;
          let t=viewExpression(filmUV,roots.y);
          if(ok && viewTerminal){surfaceID=vec2i(r.x,t.x);light=vec2i(rLight,viewLightProgram);}
        }
        let paired=surfaceID.x!= -2;
        let smallR=max(rw.x`,
    )
    .replace(
      split,
      `
        let large=Branch(q.p,ld,lw,h.id,select(roots.x,roots.y,smallR),select(surfaceID.x,surfaceID.y,smallR),select(light.x,light.y,smallR));
        if(paired){second=large;hasSecond=true;}else{stack[pending]=large;pending++;}
        q.w=sw;q.d=sd;q.chart=select(roots.y,roots.x,smallR);q.surfaceID=select(surfaceID.y,surfaceID.x,smallR);q.light=select(light.y,light.x,smallR);`,
    )
    .replace(
      'q.chart=select(roots.x,roots.y,smallR);}',
      'q.chart=select(roots.x,roots.y,smallR);q.surfaceID=select(surfaceID.x,surfaceID.y,smallR);q.light=select(light.x,light.y,smallR);}',
    );
}

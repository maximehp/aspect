// Overlay the transmitted and reflected visibility partitions in their shared
// incident-ray coordinates. A leaf names the two surface expressions in
// contribution order. Coincident/uncertain numerical strips retain both
// halfspaces with the packet's original predicate on the device.
export function composeInterfaceRegions(data, expressions, reflected, transmitted, domain, put, stats) {
  if(reflected<0 || transmitted<0)return -1;
  const cache=new Map();
  const dot=(l,p)=>l[0]*p[0]+l[1]*p[1]+l[2];
  function restrict(poly,line,sign){
    const out=[];
    for(let i=0;i<poly.length;i++){
      const a=poly[i],b=poly[(i+1)%poly.length];
      const x=sign*dot(line,a)+.000004,y=sign*dot(line,b)+.000004;
      if(x>=0)out.push(a);
      if(x*y<0)out.push(a.map((v,k)=>v+(b[k]-v)*x/(x-y)));
    }
    return out;
  }
  function joined(a,b,poly){
    const q=4*a,r=4*b;
    if(data[q+3]<0 && data[r+3]<0){
      const left=data[q],right=data[r];
      if(expressions[4*left]===-2 || expressions[4*right]===-2)return -1;
      const key='leaf/'+left+'/'+right;
      if(!cache.has(key)){cache.set(key,put(left,right,Number(expressions[4*left+2]>0 && expressions[4*right+2]>0),-1));stats.interfaceLeafPairs++;}
      return cache.get(key);
    }
    const useLeft=data[q+3]>=0;
    const node=useLeft?a:b,i=4*node,line=data.slice(i,i+3);
    const left=data[i+4],right=data[i+3];
    const values=poly.map(p=>dot(line,p));
    const child=(branch,poly)=>useLeft?joined(branch,b,poly):joined(a,branch,poly);
    if(Math.max(...values)<-.000005)return child(left,poly);
    if(Math.min(...values)>.000005)return child(right,poly);
    stats.interfaceRegionClips+=2;
    const lo=child(left,restrict(poly,line,-1)),hi=child(right,restrict(poly,line,1));
    if(lo===hi)return lo;
    const key=node+'/'+lo+'/'+hi;
    if(!cache.has(key)){
      // Internal nodes use signed child indices in a separate descriptor.
      const split=put(...line,1);put(lo,hi,0,0);cache.set(key,split);
    }
    return cache.get(key);
  }
  return joined(data[4*reflected],data[4*transmitted],domain);
}

export function composedInterfaceShader(source) {
  const begin=source.indexOf('var surfaceID=vec2i(-2);');
  const end=source.indexOf('let smallR=',begin);
  if(begin<0 || end<0)return source;
  const header='let entry=vec4i(viewRegions[i32(viewRegions[beam].z)+h.id]);';
  const dielectric='else if(kind==3){\n        var roots=vec2i(-1);';
  if(!source.includes(dielectric)||!source.includes(header))throw Error('Unknown dielectric branch');
  const split='q.w=sw;q.d=sd;q.chart=select(roots.y,roots.x,R<=T);';
  const keep='q.w=lw;q.d=ld;q.chart=select(roots.x,roots.y,R<=T);';
  const operand='let composed=interfacePair(filmUV,route);';
  return (source.slice(0,begin)+`
        let surfaceID=interfacePair(filmUV,route);
        let light=vec2i(-1);
        let paired=surfaceID.x!= -2 && s.pad0.y==0. && terminalExpression(surfaceID.x) && terminalExpression(surfaceID.y);
        `+source.slice(end))
    .replace('var roots=vec2i(-1);if(beam>=0 && viewRegions[beam].z>=0.){roots=vec2i(viewRegions[i32(viewRegions[beam].z)+h.id].xy);}',
      'var route=-1;var roots=vec2i(-1);if(beam>=0 && viewRegions[beam].z>=0.){let entry=vec4i(viewRegions[i32(viewRegions[beam].z)+h.id]);roots=entry.xy;route=entry.z;}')
    .replace('else{viewLightOwner=q.surfaceID;viewLightProgram=q.light;}','else{drawing=surfaceExpression(q.surfaceID);}')
    .replace(dielectric,dielectric+'var route=-1;')
    .replace('if(entry.w==0 || entry.w==h.side+1){roots=entry.xy;}', 'if(entry.w==0 || entry.w==h.side+1){roots=entry.xy;route=entry.z;}')
    .replace('let n=h.n*f32(1-2*h.side);',operand+'let n=h.n*f32(1-2*h.side);')
    .replace('q.d=reflected;q.chart=roots.x;', 'q.d=reflected;q.chart=roots.x;q.surfaceID=composed.x;')
    .replace('Branch(q.p,ld,lw,h.id,select(roots.x,roots.y,R<=T),-2,-1)', 'Branch(q.p,ld,lw,h.id,select(roots.x,roots.y,R<=T),select(composed.x,composed.y,R<=T),-1)')
    .replace(split,split+'q.surfaceID=select(composed.y,composed.x,R<=T);')
    .replace(keep,keep+'q.surfaceID=select(composed.x,composed.y,R<=T);')
    +`
    fn interfacePair(uv:vec2f,root:i32)->vec2i{
      var node=root;
      while(node>=0){
        let row=viewRegions[node];if(row.w<0.){return vec2i(row.xy);}
        let child=vec2i(viewRegions[node+1].xy);
        node=select(child.x,child.y,dot(row.xyz,vec3f(uv,1))>=0.);
      }return vec2i(-2);
    }
    fn terminalExpression(id:i32)->bool{
      if(id<0){return false;}return viewRegions[i32(viewRegions[0].y)+id].z>0.;
    }
    fn surfaceExpression(id:i32)->vec2i{
      let row=vec4i(viewRegions[i32(viewRegions[0].y)+id]);
      viewLightOwner=row.x;viewLightProgram=row.w;viewTerminal=row.z>0;return row.xy;
    }`;
}

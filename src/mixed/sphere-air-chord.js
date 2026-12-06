// The departing sphere is wholly inside one convex, freely scattering box.
// Other optically occupied bodies start outside it and have visible closed
// interfaces. A first-hit chord cannot enter one before its terminal.
// Walk the *existing* settled tetrahedra by their common vertex identities.
// An unpaired face or a numerical edge tie explicitly declines the walk.
export function sphereAirChord(ball,shapes,media,displaced,bank,work){
  const host=media.find(m=>m.owner<0 && !m.faces && m.scatter);
  if(!host || !displaced.get(media.indexOf(host))?.includes(media[ball.mediumIndex].base))return;
  if(host.c.some((v,k)=>Math.abs(ball.c[k]-v)+ball.r>=host.half[k]))return;
  for(const [i,m] of media.entries()){
    if(m===host || i===ball.mediumIndex)continue;
    if(!m.faces && m.owner<0)return;
    const surface=m.owner>=0?[shapes[m.owner]]:shapes.filter(s=>s.mediumIndex===i);
    if(!surface.length || surface.some(s=>s.kind!==3))return;
    if(!m.c.some((v,k)=>Math.abs(v-ball.c[k])>ball.r+m.half[k]+1e-5))return;
  }
  const [size,tree]=bank.subarray(4*(host.base+4),4*(host.base+4)+2);
  const seeds=[],offsets=[],faces=new Map(),adj=[],outer=[];
  const low=Array.from(bank.subarray(4*tree,4*tree+3)),high=Array.from(bank.subarray(4*tree+4,4*tree+7));
  for(let i=0;i<size;i++){
    const at=4*(tree+2*i),offset=bank[at+7];if(offset<0)continue;
    const cell=offsets.length;
    offsets.push(offset);
    const corners=[0,1,2,3].map(j=>bank[4*(offset+1+j)+3]);
    for(let j=0;j<4;j++){
      // A coordinate face at a global extremum of the entire tetrahedral
      // mesh is a terminal support. Its depth is shared with the box face.
      const n=bank.subarray(4*(offset+1+j),4*(offset+1+j)+3);
      const axis=n.findIndex((v,k)=>v!==0 && n[(k+1)%3]===0 && n[(k+2)%3]===0);
      if(axis>=0){
        const upper=Number(n[axis]<0),bound=(upper?high:low)[axis];
        if(bank[at+4*upper+axis]===bound)outer[4*cell+j]=2*axis+upper;
      }
      const face=corners.filter((_,k)=>k!==j).sort((a,b)=>a-b).join('/');
      const prev=faces.get(face),here=4*cell+j;
      if(prev===undefined){faces.set(face,here);adj[here]=-1;}
      else if(prev>=0){adj[here]=Math.floor(prev/4);adj[prev]=cell;faces.set(face,~prev);}
      else{
        // More than two incident cells do not define a unique successor.
        const a=~prev,b=adj[a];if(b>=0)for(let k=0;k<4;k++)if(adj[b*4+k]===Math.floor(a/4))adj[b*4+k]=-1;
        adj[a]=adj[here]=-1;
      }
    }
    // Eight physical octants around the ball. A seed's AABB and its four
    // barycentric supports must intersect the interval hull of the octant.
    for(let oct=0;oct<8;oct++){
      const lo=ball.c.map((v,k)=>v-((oct>>k)&1?0:ball.r)-2e-5);
      const hi=ball.c.map((v,k)=>v+((oct>>k)&1?ball.r:0)+2e-5);
      if(lo.some((x,k)=>x>bank[at+4+k]+2e-5 || hi[k]<bank[at+k]-2e-5))continue;
      let outside=false;
      for(let j=0;j<4;j++){
        const normal=bank.subarray(4*(offset+1+j),4*(offset+1+j)+3);
        let max=Number(j===0);
        for(let k=0;k<3;k++)max+=normal[k]*((normal[k]>0?hi:lo)[k]-bank[4*offset+k]);
        if(max < -2e-5*(1+Math.hypot(...normal))){outside=true;break;}
      }
      if(!outside)(seeds[oct]??=[]).push(cell);
    }
  }
  // Header addresses are local to this immutable operand. A coefficient
  // update uses the existing bank offsets while the mesh is unchanged.
  let exteriorFaces=0;
  for(let i=0;i<outer.length;i++)if(outer[i]!==undefined && adj[i]===-1){
    adj[i]=-2-outer[i];exteriorFaces++;
  }
  work.airExteriorFaces=exteriorFaces;
  const data=[host.base,11,...Array(8).fill(0),tree];
  for(const [i,offset] of offsets.entries())data.push(offset,...adj.slice(4*i,4*i+4));
  for(let j=0;j<8;j++){
    data[j+2]=data.length;const cells=seeds[j]??[];data.push(cells.length,...cells);
  }
  work.airAdjacencyCells=offsets.length;work.airFaceIdentities=4*offsets.length;
  work.airSeedBoxTests=8*offsets.length;
  return {base:host.base,data:Int32Array.from(data),seedCounts:seeds.map(s=>s.length),
    pairedHalfFaces:adj.filter(i=>i>=0).length,cells:offsets.length};
}

// Use the packet's polynomial/exponential moments for each positive interval.
// The ordinary packet marks its half-open tangent sides with a convention;
// unresolved parallel supports use that implementation in the caller.
export function sphereAirShader(source,charge){
  const a=source.indexOf('let len=hi-lo;let x=k*len;'),b=source.indexOf('var upstream=',a);
  if(a<0 || b<0)throw Error('Missing settled air moments');
  const moment=source.slice(a,b).replace(/\s*}\s*$/,'');
  const treeAt=source.lastIndexOf('let tree=vec2i(bank[base+4].xy);',a);
  if(treeAt<0)throw Error('Missing settled donor hierarchy');
  const remainder=source.slice(treeAt,b)
    .replace('var near=sp.x;', 'var near=cursor;')
    .replace('var lo=sp.x;', 'var lo=cursor;')
    .replace('let low=bank[tree.y+2*t]',charge('fallbackBVHNodes')+'let low=bank[tree.y+2*t]')
    .replace('if(offset<0){continue;}let off=',"if(offset<0){continue;}"+charge('fallbackTetrahedra')+'let off=')
    .replace('let len=hi-lo;',charge('fallbackMoments')+'let len=hi-lo;');
  return `
  var<private> remainderCount:u32;
  fn remainingAir(base:i32,p:vec3f,d:vec3f,cursor:f32,terminal:f32)->vec3f{
    ${source.includes('fn closedRay(')?'if(closedRay(p,d)){return vec3f(0);}':''}
    ${charge('airFallbacks')}remainderCount++;let k=bank[base+2].xyz;let alb=bank[base+3];let sp=vec2f(0.,terminal);
    var scatter=vec3f(0);${remainder}
    return scatter;
  }
  @group(0) @binding(9) var<storage,read> neighbors:array<i32>;
  fn walkAir(p:vec3f,d:vec3f,end:f32)->vec4f{
    ${source.includes('fn closedRay(')?'if(closedRay(p,d)){return vec4f(0,0,0,1);}':''}
    let ball=shapes[operands[0]];let base=neighbors[0];let extent=bank[base+1].xyz;
    let center=bank[base].xyz;
    var terminal=end;
    for(var i=0u;i<3u;i++){
      if(d[i]!=0.){terminal=min(terminal,(center[i]+select(-extent[i],extent[i],d[i]>0.)-p[i])/d[i]);}
    }
    if(terminal<=0.){return vec4f(0,0,0,1);}
    let rel=p-ball.center.xyz;let oct=u32(rel.x>=0.)+2u*u32(rel.y>=0.)+4u*u32(rel.z>=0.);
    let list=neighbors[2u+oct];var cell= -1;
    for(var i=0;i<neighbors[list];i++){
      ${charge('airSeedTests')}let id=neighbors[list+1+i];let offset=neighbors[neighbors[1]+5*id];
      let off=p-bank[offset].xyz;var inside=true;
      for(var j=0;j<4;j++){let v=bank[offset+1+j].xyz;
        if(dot(v,off)+f32(j==0)<0.){inside=false;break;}
      }
      if(inside){cell=id;break;}
    }
    if(cell<0){${charge('airSeedMiss')}return vec4f(remainingAir(base,p,d,0.,terminal),1.);}
    let k=bank[base+2].xyz;let alb=bank[base+3];var scatter=vec3f(0);
    let sp=vec2f(0.,terminal);var cursor=0.;
    while(cell>=0){
      ${charge('airCellVisits')}let row=neighbors[1]+5*cell;let offset=neighbors[row];
      let off=p-bank[offset].xyz;var z:array<f32,4>;var g:array<f32,4>;
      var lo=0.;var hi=terminal;var nextFace= -1;var second=inf;var nearest=inf;
      for(var i=0;i<4;i++){
        ${charge('airFaceTests')}let v=bank[offset+1+i].xyz;z[i]=dot(v,off)+f32(i==0);g[i]=dot(v,d);
        let mag=max(abs(v.x),max(abs(v.y),abs(v.z)));
        if(abs(g[i])<1e-7*mag){if(z[i]<=2e-7*mag){${charge('airParallel')}return vec4f(scatter+remainingAir(base,p,d,cursor,terminal),1.);}continue;}
        var depth= -z[i]/g[i];let neighbor=neighbors[row+1+i];
        if(neighbor < -1 && g[i]<0.){
          let face= -2-neighbor;let axis=u32(face/2);
          depth=(bank[neighbors[10]+face%2][axis]-p[axis])/d[axis];
        }
        if(g[i]>0.){lo=max(lo,depth);}else if(depth<nearest){second=nearest;nearest=depth;nextFace=i;}
        else{second=min(second,depth);}
      }
      hi=min(terminal,nearest);let tol=4e-6*(1.+cursor);
      if(hi<=cursor || hi<=lo || abs(cursor-lo)>tol){${charge('airProgressMiss')}return vec4f(scatter+remainingAir(base,p,d,cursor,terminal),1.);}
      ${charge('airMomentIntervals')}${moment}
      if(hi==terminal){return vec4f(scatter,1.);}
      if(neighbors[row+1+nextFace]< -1){${charge('airExteriorExits')}return vec4f(scatter,1.);}
      if(second-hi<tol){${charge('airTies')}return vec4f(scatter+remainingAir(base,p,d,hi,terminal),1.);}
      cursor=hi;cell=neighbors[row+1+nextFace];
    }
    if(terminal-cursor<1e-5){${charge('airTerminalSlivers')}}
    ${charge('airUnpaired')}return vec4f(scatter+remainingAir(base,p,d,cursor,terminal),1.);
  }`;
}

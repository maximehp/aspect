// The primary surface, reflected and transmitted expressions come from the
// overlaid continuous charts. Preserve the packet's branch threshold, smaller
// contribution first, and separate accumulation of segment and surface terms.
export const paneProjectionWGSL=`
fn paneLeaf(root:i32,expr:vec2i)->i32{
  if(expr.x<0 || expr.y!= -1){return -1;}
  let s=shapes[expr.x];if(s.normal.w!=4. || s.pad0.y!=0.){return -1;}
  if(tileDescriptor.w>0u){return i32(tileDescriptor.w)-1;}
  let routes=i32(viewRegions[root].z);
  if(routes<0){return -1;}var node=i32(viewRegions[routes+expr.x].z);
  while(node>=0){
    let row=viewRegions[node];if(row.w<0.){return select(-1,node,row.z>0.);}
    let child=vec2i(viewRegions[node+1].xy);
    node=select(child.x,child.y,dot(row.xyz,vec3f(filmUV,1))>=0.);
  }
  return -1;
}
// A tile-local record carries the evaluated depth and volume expression to
// the material pass. Its address exists only for this publication.
fn paneAirAddress(addr:u32)->u32{return 16u*TILE_SIDE*TILE_SIDE+12u*addr;}
fn preparePaneAir(root:i32,expr:vec2i,pair:i32,eye:vec3f,d:vec3f,at:u32){
  let pane=regionHit(eye,d,-1,expr);
  let p=eye+d*pane.t;let surface=shapes[expr.x];let mat=bank[i32(surface.v.w)];
  let roots=vec2i(viewRegions[i32(viewRegions[root].z)+expr.x].xy);
  let ids=vec2i(viewRegions[pair].xy);
  dustUV=filmUV;dustShort=false;dustChart=i32(viewRegions[root].y);
  let initial=segment(eye,d,pane.t,true);dustChart=-1;
  let T=paneTransmission(dot(d,pane.n),mat.w);let reflected=reflect(d,pane.n);
  let rw=initial.T*(1.-T);let tw=initial.T*T*mat.xyz;
  let smallR=max(rw.x,max(rw.y,rw.z))<=max(tw.x,max(tw.y,tw.z));
  samples[at+1u]=vec4f(pane.n,pane.t);
  samples[at+2u]=vec4f(rw,f32(pane.side));
  samples[at+3u]=vec4f(tw,f32(u32(smallR)));
  for(var term=0u;term<2u;term++){
    let reflection=smallR==(term==0u);let k=select(1,0,reflection);
    let w=select(tw,rw,reflection);let maxW=max(w.x,max(w.y,w.z));
    let j=at+4u+4u*term;
    if((term==0u && maxW<=1e-5) || maxW<1e-5){samples[j]=vec4f(0,0,0,-2);continue;}
    let ray=select(d,reflected,reflection);
    let hit=regionHit(p,ray,pane.id,surfaceExpression(ids[k]));
    dustUV=filmUV;dustShort=false;dustChart=i32(viewRegions[roots[k]].y);
    let path=segment(p,ray,hit.t,true);dustChart=-1;
    samples[j]=vec4f(path.S,f32(hit.id));
    samples[j+1u]=vec4f(path.T,f32(hit.side));
    samples[j+2u]=vec4f(p+ray*hit.t,f32(ids[k]));
    samples[j+3u]=vec4f(ray,0);
  }
  samples[at]=vec4f(initial.S,bitcast<f32>(0x3f800000u+cameraTileStamp()));
}
fn paneDrawing(expr:vec2i,at:u32)->vec3f{
  let first=samples[at+1u];let rw=samples[at+2u];let tw=samples[at+3u];
  cameraFirstHit=Hit(expr.x,first.w,first.xyz,i32(rw.w));
  var out=samples[at].xyz;
  for(var term=0u;term<2u;term++){
    let j=at+4u+4u*term;let scatter=samples[j];let id=i32(scatter.w);
    if(id== -2){continue;}
    let w=select(tw.xyz,rw.xyz,(tw.w>0.)==(term==0u));
    out+=w*scatter.xyz;
    if(id>=0){
      let t=samples[j+1u];let p=samples[j+2u];
      _=surfaceExpression(i32(p.w));
      out+=(w*t.xyz)*settled(id,p.xyz,i32(t.w),-samples[j+3u].xyz);
    }
  }
  return out;
}`;

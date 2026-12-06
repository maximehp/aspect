// Apply the resident quadratic source on the physical intervals of one
// convex chord. The exit remains a weighted optical input. A numerical
// ambiguity leaves the original input intact, including its whole gain.
export const solidMetrics=['interiorInputs','exitPlaneTests','ownerBinComparisons','entryCandidates','cellReads','cellPlaneTests',
  'momentIntervals','completedChords','ambiguousEntries','ambiguousExits','ambiguousCells'];
export function solidChordShader(source,counted=false){
  const a=source.indexOf('let len=hi-lo;let x=k*len;'),b=source.indexOf('var upstream=',a);
  if(a<0 || b<0)throw Error('Missing settled medium moment basis');
  const moment=source.slice(a,b).replace(/\s*}\s*$/,'');
  const inc=k=>counted?'atomicAdd(&work['+solidMetrics.indexOf(k)+'],1u);':'';
  return source.slice(0,source.indexOf('fn first('))+`
  struct FieldRead {point:vec4f,ray:vec4f,gain:vec4f}
  struct ReadQueue {count:atomic<u32>,x:atomic<u32>,y:u32,z:u32}
  @group(0) @binding(3) var<storage,read> solid:array<u32>;
  @group(0) @binding(10) var<storage,read_write> values:array<FieldRead>;
  @group(0) @binding(11) var<storage,read_write> queue:ReadQueue;
  ${counted?'@group(0) @binding(6) var<storage,read_write> work:array<atomic<u32>>;':''}
  fn bin(at:u32,n:u32,x:f32)->u32{
    var lo=0u;var hi=n;while(lo<hi){${inc('ownerBinComparisons')}let m=(lo+hi)/2u;
      if(bitcast<f32>(solid[at+m])<=x){lo=m+1u;}else{hi=m;}}return lo;
  }
  @compute @workgroup_size(1) fn interior(@builtin(global_invocation_id) gid:vec3u){
    let r=values[gid.x];let id=i32(-3.-r.point.w)-i32(solid[0]);
    if(id<0 || id>=i32(solid[0])){return;}
    ${inc('interiorInputs')}let side=solid[1+id];if(side==0u){return;}
    let header=solid[side];let base=solid[header];let rows=solid[header+1u];
    let p=r.point.xyz;let d=r.ray.xyz;var terminal=inf;var exitId= -1;var second=inf;
    for(var j=0u;j<solid[header+3u];j++){
      let i=i32(solid[header+4u+j]);if(i==id){continue;}${inc('exitPlaneTests')}
      let s=shapes[i];let den=dot(d,s.normal.xyz);if(den<=0.){continue;}
      let t=dot(s.center.xyz-p,s.normal.xyz)/den;
      if(t<terminal){second=terminal;terminal=t;exitId=i;}else{second=min(second,t);}
    }
    if(exitId<0 || terminal<=0. || second-terminal<2e-6){${inc('ambiguousExits')}return;}
    let u=bin(solid[side+5u],solid[side+3u],p[solid[side+1u]]);
    let v=bin(solid[side+6u],solid[side+4u],p[solid[side+2u]]);
    let list=solid[solid[side+7u]+u+v*(solid[side+3u]+1u)];
    var cell= -1;
    for(var j=0u;j<solid[list];j++){
      ${inc('entryCandidates')}let i=solid[list+1u+j];let off=solid[rows+5u*i];var contains=true;
      for(var k=0u;k<4u;k++){
        let n=bank[off+1u+k].xyz;let z=dot(p-bank[off].xyz,n)+f32(k==0u);
        let tol=2e-6*max(1.,max(abs(n.x),max(abs(n.y),abs(n.z))));
        if(z < -tol || (abs(z)<=tol && dot(n,d)<=0.)){contains=false;break;}
      }
      if(contains){if(cell>=0){${inc('ambiguousEntries')}return;}cell=i32(i);}
    }
    if(cell<0){${inc('ambiguousEntries')}return;}
    let sp=vec2f(0.,terminal);let k=bank[base+2u].xyz;let alb=bank[base+3u];var scatter=vec3f(0);var cursor=0.;
    loop {
      ${inc('cellReads')}let row=rows+5u*u32(cell);let offset=i32(solid[row]);let delta=p-bank[offset].xyz;
      var z:array<f32,4>;var g:array<f32,4>;var nearest=inf;var runner=inf;var face=0u;var enter=0.;
      for(var i=0u;i<4u;i++){
        ${inc('cellPlaneTests')}let n=bank[offset+1+i32(i)].xyz;z[i]=dot(n,delta)+f32(i==0u);g[i]=dot(n,d);
        let mag=max(abs(n.x),max(abs(n.y),abs(n.z)));
        if(abs(g[i])<1e-7*mag){
          if(z[i]<2e-7*mag){${inc('ambiguousCells')}return;}continue;
        }
        let t= -z[i]/g[i];
        if(g[i]>0.){enter=max(enter,t);}else if(t<nearest){runner=nearest;nearest=t;face=i;}else{runner=min(runner,t);}
      }
      let next=i32(solid[row+1u+face]);let tol=3e-6*(1.+cursor);
      let ends=next<0 && abs(nearest-terminal)<tol;
      if(nearest<=cursor || abs(enter-cursor)>tol || (!ends && (next<0 || nearest>=terminal || runner-nearest<tol))){
        ${inc('ambiguousCells')}return;
      }
      let lo=cursor;let hi=select(nearest,terminal,ends);
      ${inc('momentIntervals')}${moment}
      if(ends){break;}cursor=hi;cell=next;
    }
    ${inc('completedChords')}let added=atomicAdd(&queue.count,1u);
    if(added>=arrayLength(&values)){return;}atomicAdd(&queue.x,1u);
    values[added]=FieldRead(vec4f(p+terminal*d,-3.-f32(exitId)-2.*f32(solid[0])),r.ray,vec4f(r.gain.xyz*exp(-k*terminal),0.));
    values[gid.x]=FieldRead(vec4f(p,0.),vec4f(d,f32(added+1u)),vec4f(scatter*r.gain.xyz,1.));
  }`;
}

// Use the same physical half-spaces for reads of a settled surface and air.
export function closedDomainShader(source, boxes) {
  if (!boxes?.length) return source;
  const vec = (v) => 'vec3f(' + v.map(Math.fround).join(',') + ')';
  const tests = boxes.map((b) => 'interiorDirection(p,d,' + vec(b.lo) + ',' + vec(b.hi) + ')').join(' || ');
  const materialTests = boxes
    .map((b) => 'closedSideOfBox(q,n,' + vec(b.lo) + ',' + vec(b.hi) + ')')
    .join(' || ');
  const code = `
fn interiorDirection(p:vec3f,d:vec3f,lo:vec3f,hi:vec3f)->bool{
  return all((p>lo)|((p==lo)&(d>vec3f(0)))) && all((p<hi)|((p==hi)&(d<vec3f(0))));
}
fn closedRay(p:vec3f,d:vec3f)->bool{return ${tests};}
fn closedSideOfBox(q:vec3f,n:vec3f,lo:vec3f,hi:vec3f)->bool{
  if(any(q<lo) || any(q>hi)){return false;}
  for(var k=0;k<3;k++){
    let axial=n[(k+1)%3]==0. && n[(k+2)%3]==0.;
    if(q[k]==lo[k] && !(axial && n[k]==1.)){return false;}
    if(q[k]==hi[k] && !(axial && n[k]== -1.)){return false;}
  }
  return true;
}
fn closedMaterial(id:i32,p:vec3f,side:i32)->bool{
  let s=shapes[id];var q=p;let n=s.normal.xyz*f32(1-2*side);
  if(s.center.w==0.){for(var k=0;k<3;k++){
    if(abs(n[k])==1. && s.vertices[1][k]==s.vertices[0][k] && s.vertices[2][k]==s.vertices[0][k] &&
       s.vertices[3][k]==s.vertices[0][k]){q[k]=s.vertices[0][k];}
  }}
  return ${materialTests};
}
`;
  function augment(marker, replacement) {
    if (source.split(marker).length !== 2) throw Error('Unknown mixed field for closed domain at ' + marker);
    source = source.replace(marker, replacement);
  }
  augment('fn first(', code + 'fn first(');
  augment(
    'fn settled(id:i32,p:vec3f,side:i32,wo:vec3f)->vec3f{',
    '$&if(closedMaterial(id,p,side)){return vec3f(0);}',
  );
  augment('fn radiance(eye:vec3f,dir:vec3f)->vec3f{', '$&if(closedRay(eye,dir)){return vec3f(0);}');
  augment('if(sources){', 'if(sources && !closedRay(p,d)){');
  return source;
}

// The receiver-only kernel reads material and extinction. A preceding GPU
// dispatch can resolve the homogeneous interiors before calling that kernel.
export function splitClosedMaterial(source) {
  const start = source.indexOf('\nfn interiorDirection('), end = source.indexOf('fn first(');
  if (start < 0) return;
  const masks = source.slice(0, end) + `
  struct Entry {point:vec4f,ray:vec4f,gain:vec4f}
  @group(0) @binding(10) var<storage,read_write> entries:array<Entry>;
  @compute @workgroup_size(1) fn closedReceivers(@builtin(global_invocation_id) gid:vec3u){
    let i=gid.x;if(i>=arrayLength(&entries) || entries[i].point.w<=0.){return;}
    let r=entries[i];let id=i32(r.point.w)-1;
    let side=i32(dot(shapes[id].normal.xyz,r.ray.xyz)>0.);
    if(closedMaterial(id,r.point.xyz,side)){
      entries[i].point.w=0.;entries[i].gain=vec4f(0,0,0,1);
    }
  }`;
  const open = (source.slice(0, start) + source.slice(end))
    .replace('if(closedMaterial(id,p,side)){return vec3f(0);}', '')
    .replace('if(closedRay(eye,dir)){return vec3f(0);}', '')
    .replace('if(sources && !closedRay(p,d)){', 'if(sources){');
  return {masks,open};
}

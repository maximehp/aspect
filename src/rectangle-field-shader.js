// Reads a numeric lowering of the settled corner expressions. Only the eye
// ray intersects authored geometry. Surface evaluation has no ray queries.
export const rectangleFieldShader = `
struct View {
  eye:vec4f, forward:vec4f, right:vec4f, up:vec4f, lamp:vec4f, intensity:vec4f,
  size:vec4u, eyeLow:vec4f, forwardLow:vec4f, rightLow:vec4f, upLow:vec4f
}
@group(0) @binding(0) var<storage,read> geometry:array<vec4f>;
@group(0) @binding(1) var<uniform> view:View;
@group(0) @binding(2) var<storage,read> field:array<vec4f>;

fn interval(axis:vec4f,p:vec4f)->u32 {
  var lo=0u; var hi=u32(axis.y);
  while(lo<hi){
    let mid=(lo+hi)/2u;
    if(dot(field[u32(axis.x)+mid],p)>=0.){lo=mid+1u;}else{hi=mid;}
  }
  return lo;
}
fn surfaceValue(owner:u32,back:bool,p:vec4f)->vec3f {
  let side=geometry[owner+5u];
  let list=select(side.xy,side.zw,back);
  var rgb=geometry[owner+4u].xyz;
  for(var k=0u;k<u32(list.y);k++){
    let law=u32(field[u32(list.x)+k].x);
    let ax=field[law];let ay=field[law+1u];let header=field[law+2u];
    let ix=interval(ax,p);let iy=interval(ay,p);
    let cell=field[u32(header.x)+ix*(1u+u32(ay.y))+iy];
    var sum=0.;
    for(var j=0u;j<u32(cell.y);j++){
      let term=field[u32(cell.x)+j];
      let x=dot(field[u32(ax.z+term.x)],p);
      let y=dot(field[u32(ay.z+term.y)],p);
      let a=inverseSqrt(1.+x*x);let b=inverseSqrt(1.+y*y);
      sum+=term.z*(x*a*atan(y*a)+y*b*atan(x*b));
    }
    rgb+=header.yzw*(max(0.,sum)*0.15915494309189535);
  }
  return rgb;
}
fn sampleAt(d:vec3f)->vec3f {
  var nearest=1e30;var owner=0u;var back=false;
  for(var i=0u;i<arrayLength(&geometry);i+=11u){
    let center=geometry[i].xyz;let normal=geometry[i+1u].xyz;
    let denom=dot(normal,d);
    if(denom==0.){continue;}
    let delta=view.eye.xyz-center;
    let t=-dot(normal,delta)/denom;
    if(t<=0. || t>=nearest){continue;}
    let q=delta+t*d;
    if(abs(dot(geometry[i+2u].xyz,q))<=1. && abs(dot(geometry[i+3u].xyz,q))<=1.){
      nearest=t;owner=i;back=denom>0.;
    }
  }
  if(nearest==1e30){return vec3f(0);}
  return surfaceValue(owner,back,vec4f(view.eye.xyz+nearest*d,1));
}
@vertex fn vs(@builtin(vertex_index) i:u32)->@builtin(position) vec4f{
  let p=vec2f(f32((i<<1u)&2u),f32(i&2u));return vec4f(p*2-1,0,1);
}
@fragment fn fs(@builtin(position) pos:vec4f)->@location(0) vec4f{
  let uv=pos.xy-vec2f(view.size.xy)*.5;
  var sum=vec3f(0);
  for(var j=0u;j<16u;j++){
    let offset=(vec2f(f32(j%4u),f32(j/4u))-1.5)*.25;
    let xy=uv+offset;
    sum+=sampleAt(view.forward.xyz+view.right.xyz*xy.x-view.up.xyz*xy.y);
  }
  return vec4f(sum/16.,1);
}`;

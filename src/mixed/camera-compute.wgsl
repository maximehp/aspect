// Evaluate separate footprint samples into a reusable projection tile. The
// second entry integrates the visible lamp edge and writes the linear film.
override TILE_SIDE:u32=64;
@group(1) @binding(0) var<uniform> tileOrigin: vec2u;
@group(1) @binding(1) var<storage,read_write> samples: array<vec4f>;
@group(1) @binding(2) var destination: texture_storage_2d<rgba16float,write>;
@group(1) @binding(3) var<storage,read_write> footprints: array<vec2u>;

@compute @workgroup_size(4,4) fn classifyCameraPixel(@builtin(global_invocation_id) gid:vec3u) {
  let pixel=tileOrigin+gid.xy;
  if(any(pixel>=view.size.xy)){return;}
  let uv=vec2f(pixel)+.5-vec2f(view.size.xy)*.5;
  let center=view.forward.xyz+view.right.xyz*uv.x-view.up.xyz*uv.y;
  var primary=-2;var uniformOwner=true;
  for(var i=0;i<4;i++){
    let v=vec2f(f32(i%2),f32(i/2))-.5;
    let d=normalize(center+view.right.xyz*v.x-view.up.xyz*v.y);
    let h=first(view.eye.xyz,d,-1);
    if(i==0){primary=h.id;}else{uniformOwner=uniformOwner && h.id==primary;}
  }
  let emitterPixel=emitterEdge(view.eye.xyz,center,!uniformOwner);
  let grid=select(2u,4u,view.size.y<=180u);
  let count=select(grid*grid,1u,uniformOwner && (primary<0 || shapes[max(primary,0)].normal.w==0.));
  footprints[gid.y*TILE_SIDE+gid.x]=vec2u(count,u32(emitterPixel));
}
@compute @workgroup_size(4,4) fn cameraSamples(@builtin(global_invocation_id) gid:vec3u) {
  let pixel=tileOrigin+gid.xy;
  if(any(pixel>=view.size.xy)){return;}
  let flags=footprints[gid.y*TILE_SIDE+gid.x];let count=flags.x;
  if(gid.z>=count){return;}
  let grid=select(2u,4u,view.size.y<=180u);
  let addr=(gid.y*TILE_SIDE+gid.x)*grid*grid+gid.z;
  let uv=vec2f(pixel)+.5-vec2f(view.size.xy)*.5;
  let center=view.forward.xyz+view.right.xyz*uv.x-view.up.xyz*uv.y;
  let off=select((vec2f(vec2u(gid.z%grid,gid.z/grid))+.5)/f32(grid)-.5,vec2f(0),count==1);
  let d=normalize(center+view.right.xyz*off.x-view.up.xyz*off.y);
  var L=radiance(view.eye.xyz,d);
  if(flags.y!=0){L-=directImage(view.eye.xyz,d);}
  samples[addr]=vec4f(L/f32(count),1);
}
@compute @workgroup_size(4,4) fn writeCameraPixel(@builtin(global_invocation_id) gid:vec3u) {
  let pixel=tileOrigin+gid.xy;
  if(any(pixel>=view.size.xy)){return;}
  let index=gid.y*TILE_SIDE+gid.x;
  let addr=index*select(4u,16u,view.size.y<=180u);
  let flags=footprints[index];
  var L=vec3f(0);for(var j=0u;j<flags.x;j++){L+=samples[addr+j].xyz;}
  if(flags.y!=0){
    let uv=vec2f(pixel)+.5-vec2f(view.size.xy)*.5;
    L+=primaryEmitter(view.eye.xyz,uv);
  }
  textureStore(destination,pixel,vec4f(L,1));
}

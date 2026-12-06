// Convert the resident linear film to the projected display target.
export function projectedDisplayPipeline(device,format){
  const resolveModule = device.createShaderModule({
    code: `
    @group(0) @binding(0) var film:texture_2d<f32>;
    @vertex fn vs(@builtin(vertex_index) i:u32)->@builtin(position) vec4f{
      let p=vec2f(f32((i<<1u)&2u),f32(i&2u));return vec4f(p*2-1,0,1);
    }
    @fragment fn fs(@builtin(position) pos:vec4f)->@location(0) vec4f{
      let value=max(vec3f(0),textureLoad(film,vec2i(pos.xy),0).xyz);
      let linear=value/(1+value);
      let srgb=select(12.92*linear,1.055*pow(linear,vec3f(1/2.4))-.055,linear>vec3f(.0031308));
      let threshold=fract(52.9829189*fract(dot(floor(pos.xy),vec2f(.06711056,.00583715))));
      return vec4f(floor(clamp(srgb,vec3f(0),vec3f(1))*255+threshold)/255,1);
    }`,
  });
  return device.createRenderPipelineAsync({
    layout: 'auto',
    vertex: { module: resolveModule, entryPoint: 'vs' },
    fragment: { module: resolveModule, entryPoint: 'fs', targets: [{ format }] },
  });
}

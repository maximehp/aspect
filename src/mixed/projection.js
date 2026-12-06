// Add completion tags to known projection kernels in resident and newly prepared
// packets. The tags occupy unused scratch components and never enter radiance.
export function checkedCameraProjection(shader) {
  const stamp = 'cameraTileStamp()';
  const changes = [
    [
      '@compute @workgroup_size(4,4) fn classifyCameraPixel',
      `fn cameraTileStamp()->u32{
      return 1u+tileOrigin.x/4u+(tileOrigin.y/4u)*((view.size.x+3u)/4u);
    }
    @compute @workgroup_size(4,4) fn classifyCameraPixel`,
    ],
    ['vec2u(count,u32(emitterPixel))', `vec2u(count,(${stamp}<<1u)|u32(emitterPixel))`],
    ['if(gid.z>=count)', `if((flags.y>>1u)!=${stamp} || gid.z>=count)`],
    [
      'samples[addr]=vec4f(L/f32(count),1);',
      `samples[addr]=vec4f(L/f32(count),bitcast<f32>(0x3f800000u+${stamp}));`,
    ],
    [
      'let flags=footprints[index];',
      `let flags=footprints[index];
      if((flags.y>>1u)!=${stamp}){textureStore(destination,pixel,vec4f(0,0,0,-1));return;}`,
    ],
    [
      'L+=samples[addr+j].xyz;',
      `let sample=samples[addr+j];
      if(bitcast<u32>(sample.w)!=(0x3f800000u+${stamp})){textureStore(destination,pixel,vec4f(0,0,0,-2));return;}
      L+=sample.xyz;`,
    ],
    ['if(flags.y!=0)', 'if((flags.y&1u)!=0u)'],
  ];
  const start = shader.indexOf(changes[0][0]);
  if (start < 0) return shader;
  let code = shader.slice(start);
  for (const [from, to] of changes) {
    if (!code.includes(from)) return shader;
    code = code.replaceAll(from, to);
  }
  return shader.slice(0, start) + code;
}

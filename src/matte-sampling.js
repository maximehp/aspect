// Four extremal samples enclose the sixteen reference locations on a single
// certified planar receiver. A convex opaque blocker casts a convex shadow
// from a point source. If all four rays meet it, the whole quadrilateral is
// behind it. The remaining approximation is the mean of the reflected field.
export function matteSamplingShader(program) {
  const direct = 'fn direct(id:i32,p:vec3f,n:vec3f,anchor:bool,keys:PointKey)->vec3f{';
  const blocked = 'if(trace(p,Ray(l,vec3f(0),vec2u(0)),id,1.0,anchor,keys).id>=0){return emitted;}';
  const fragment = program?.indexOf('@fragment fn fs(') ?? -1;
  if (fragment < 0) return null;
  const start = program.indexOf('var sum=vec3f(0);', fragment);
  const end = program.indexOf('let linear=sum/(16+sum);', start);
  if (start < 0 || end < 0 || !program.includes(direct) || !program.includes(blocked) ||
      !program.includes('let ls=u32(bank[q+3].y)') || !program.includes('fn primaryOwnerCell(') || !program.includes('if(c<=0){return emitted;}')) return null;
  const accumulate = `
    let ix=vec2u(p.xy);var sum=vec3f(0);
    subpixel=vec2i(-3);let owner=primaryOwnerCell(ix);
    var planar=owner>=0;
    for(var j=1;j<16 && planar;j++){
      subpixel=vec2i(2*(j%4)-3,2*(j/4)-3);
      planar=primaryOwnerCell(ix)==owner;
    }
    var corner:array<vec3f,4>;var reduced=false;
    if(planar){
      var lo=vec3f(3.4e38);var hi=vec3f(-3.4e38);
      var blocker= -2;var sameShadow=true;
      for(var i=0;i<4;i++){
        subpixel=vec2i(6*(i%2)-3,6*(i/2)-3);shadowOwner= -2;
        let a=samplingPixel(ix);if(a.rgb.w<0){discard;}
        if(i==0){blocker=shadowOwner;}
        sameShadow=sameShadow && a.rgb.w==1. && a.hit.w==f32(owner) &&
          (blocker>=0 || blocker== -3) && shadowOwner==blocker;
        corner[i]=a.rgb.xyz;lo=min(lo,corner[i]);hi=max(hi,corner[i]);
      }
      reduced=sameShadow && all(hi-lo<=vec3f(.00025)+.002*abs(lo)) && all(lo>vec3f(0));
    }
    if(reduced){
      sum=4.*(corner[0]+corner[1]+corner[2]+corner[3]);
    }else{
      ${program.slice(start + 'var sum=vec3f(0);'.length, end)}
    }
    `;
  // Instrument only the fragment entry. Arbitrary optical audit queries keep
  // the original direct and sampleSurface functions in the same module.
  const functionText = (signature) => {
    const at = program.indexOf(signature);
    const close = program.indexOf('\n}', at);
    return at < 0 || close < 0 ? '' : program.slice(at, close + 2);
  };
  const surface = functionText('fn sampleSurface(');
  const pixel = functionText('fn displayPixel(');
  const originalDirect = functionText(direct);
  if (!surface.includes('direct(id,p,n,false,keys)') || !pixel.includes('sampleSurface(') ||
      !originalDirect.includes(blocked)) return null;
  const samplingDirect = originalDirect.replace('fn direct(', 'fn samplingDirect(')
    .replace('if(c<=0){return emitted;}',
      'if(c<=0){shadowOwner=select(-2,-3,bank[ls].x==0.);return emitted;}')
    .replace(blocked,`let occluder=trace(p,Ray(l,vec3f(0),vec2u(0)),id,1.0,anchor,keys).id;
      shadowOwner=select(-2,occluder,bank[ls].x==0.);if(occluder>=0){return emitted;}`);
  const samplingSurface = surface.replace('fn sampleSurface(', 'fn samplingSurface(')
    .replace('direct(id,p,n,false,keys)', 'samplingDirect(id,p,n,false,keys)');
  const samplingPixel = pixel.replace('fn displayPixel(', 'fn samplingPixel(')
    .replaceAll('sampleSurface(', 'samplingSurface(');
  return program.slice(0, start) + accumulate + program.slice(end) +
    '\nvar<private> shadowOwner:i32;\n' + samplingDirect + '\n' + samplingSurface + '\n' + samplingPixel;
}

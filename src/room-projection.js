import { projectedPointKey } from './projected-point-key.js';
// Ray offsets are eighths of a native pixel. The center remains the default for
// primary ownership checks and surface-equation audits in the same module.
export function projectedRoomShader(shader) {
  function replace(from, to) {
    if (!shader.includes(from)) throw Error('Unsupported camera projection in the prepared room.');
    shader = shader.replace(from, to);
  }
  replace('fn cameraRay(pixel:vec2u)', 'var<private> subpixel:vec2i;\nfn cameraRay(pixel:vec2u)');
  replace('vec2f(pixel)+0.5-', 'vec2f(pixel)+0.5+vec2f(subpixel)*.125-');
  replace(
    'q.d[k]=combine(combine(p,dx,xy.x),dy,-xy.y);',
    `let center=combine(combine(p,dx,xy.x),dy,-xy.y);
   q.d[k]=combine(combine(center,wide(.125*view.right[k],.125*view.rightLow[k]),subpixel.x),
     wide(.125*view.up[k],.125*view.upLow[k]),-subpixel.y);`,
  );
  replace('fn pixelAt(ix:vec2u)', projectedPointKey + '\nfn pixelAt(ix:vec2u)');
  // The source tangent planes already contain both halves of their coefficients.
  // Their sign at the start of a shadow ray also needs the material point's
  // low coordinates. Other origins in a transported expression keep their own test.
  replace(
    'fn outsideLampHull(',
    'var<private> materialPoint:vec3f; var<private> materialLow:vec3f;\nfn outsideLampHull(',
  );
  // Installed materials offset their tangent-plane bank addresses.
  const tangent = shader.match(/planeSign\(h,(bank\[[^\]]+\]),p,vec3f\(0\)\)/);
  if (!tangent) throw Error('Missing rounded source tangent test.');
  replace(tangent[0], `planeSign(h,${tangent[1]},p,select(vec3f(0),materialLow,all(p==materialPoint)))`);
  replace('pLow:vec3f)->Audit {', 'pLow:vec3f)->Audit {\n materialPoint=p;materialLow=pLow;');
  replace('var pLow=vec3f(0);', 'var pLow=vec3f(0);var hitKeys=roundedKey(p);var preciseKeys=false;');
  replace(
    'p=accuratePoint(wideR,param);p[k]=s.center[k];',
    `
     p=accuratePoint(wideR,param);p[k]=s.center[k];
     if(any(subpixel!=vec2i(0))){
       hitKeys=roundedKey(p);preciseKeys=true;
       for(var axis=0u;axis<3u;axis++){
         if(axis==k){continue;}
         let z=combine(wideR.eye[axis],fixedProduct(wideR.d[axis],param),1);
         hitKeys.axis[axis]=projectedKey(z);
         pLow[axis]=asFloat(combine(z,scalarDigits(p[axis]),-1));
       }
     }`,
  );
  replace(
    'return sampleSurface(h.id,p,h.n,roundedKey(p),pLow);',
    'if(!preciseKeys){hitKeys=roundedKey(p);}return sampleSurface(h.id,p,h.n,hitKeys,pLow);',
  );
  const start = shader.indexOf('@fragment fn fs(');
  const end = shader.indexOf('\n}', start);
  if (start < 0 || end < 0) throw Error('Missing room display entry point.');
  return (
    shader.slice(0, start) +
    `@fragment fn fs(@builtin(position) p:vec4f)->@location(0) vec4f{
    var sum=vec3f(0);
    for(var j=0;j<16;j++){
      subpixel=vec2i(2*(j%4)-3,2*(j/4)-3);
      let a=pixelAt(vec2u(p.xy));
      if(a.rgb.w<0){discard;}
      sum+=a.rgb.xyz;
    }
    let linear=sum/(16+sum);
    let srgb=select(12.92*linear,1.055*pow(linear,vec3f(1/2.4))-.055,linear>vec3f(.0031308));
    // Ordered stochastic rounding is centered, achromatic and stable between frames.
    let threshold=fract(52.9829189*fract(dot(floor(p.xy),vec2f(.06711056,.00583715))));
    return vec4f(floor(clamp(srgb,vec3f(0),vec3f(1))*255+threshold)/255,1);
  }` +
    shader.slice(end + 2)
  );
}

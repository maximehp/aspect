// Keep the source's aperture and transmission arithmetic identical in both
// address spaces. Camera-local terms use the pose buffer. Material regions
// refer directly to the field buffer, whose addresses survive a new pose.
export function residentMaterialShader(shader){
  const angles='let t=f32(f.z)*pi/12.;let h=f32((f.z+1)%24)*pi/12.;';
  if(!shader.includes(angles))throw Error('Unknown sphere contour operand');
  shader=shader.replace(angles,'let angular=contourBasis[f.z];')
    .replace('u*cos(t)+v*sin(t)','u*angular.x+v*angular.y')
    .replace('u*cos(h)+v*sin(h)','u*angular.z+v*angular.w');
  const kernels=['roundWindow','windowVertex','windowEndpoint','windowIntegral','windowTransmission','materialInterpolant','silhouetteRun','materialRegionDrawing','boundaryDepth','preparedTransmission','regionTransmission',
    'supportLine','projectedWorldCorner','unionCorner','unionEndpoint','segmentUnion','arithmeticAccumulation','arithmeticValue','arithmeticPiece','arithmeticAperture','regionAperture'];
  if(shader.includes('fn convexIntegral('))kernels.push('convexIntegral','convexRange','convexSupport','convexActive');
  const names=new RegExp('\\b('+kernels.join('|')+')\\b','g');
  const fieldName=name=>'field'+name[0].toUpperCase()+name.slice(1);
  function definition(name){
    const start=shader.indexOf('fn '+name+'(');
    if(start<0)throw Error('Missing material expression '+name);
    let end=shader.indexOf('{',start)+1,depth=1;
    while(depth && end<shader.length){
      const char=shader[end++];if(char==='{')depth++;else if(char==='}')depth--;
    }
    return shader.slice(start,end);
  }
  const copies=kernels.map(name=>definition(name).replace(names,fieldName).replaceAll('expr[','fieldExpressions[fieldPage + '));
  const settled=definition('settled'),marker='let drawing=materialRegionDrawing(expr[addr],p,n,id);';
  if(!settled.includes(marker))throw Error('Missing material region evaluation');
  const indirect='let addr=i32(expr[program+1+term/4][term%4]);';
  if(!settled.includes(indirect))throw Error('Missing settled source list');
  const drawing=settled.replace(indirect,`let header=vec4i(expr[program]);var termRow:vec4f;
    if(header.y== -9 || header.y== -10){termRow=fieldExpressions[256*header.w+header.z+term];}
    else{termRow=expr[i32(expr[program+1+term/4][term%4])];}`).replace(marker,`var roundValue= -1.;
    if(termRow.x== -1. && termRow.y== -11.){
      let pair=i32(termRow.z);let curve=expr[pair+1];fieldPage=256*max(0,i32(curve.z));
      let window=i32(fieldExpressions[fieldPage-1-i32(curve.x)].x);
      let root=window-2-i32(fieldExpressions[fieldPage+window+2].z);
      let d=p-s.vertices[0].xyz;let u=s.vertices[1].xyz-s.vertices[0].xyz;let v=s.vertices[3].xyz-s.vertices[0].xyz;
      roundValue=fieldRoundWindow(root,p,n,vec2f(dot(d,u)/dot(u,u),dot(d,v)/dot(v,v)));
      termRow=select(expr[pair],curve,roundValue>=0.);
    }
    let fromField=termRow.x< -1.;fieldPage=256*max(0,i32(termRow.z));let drawing=fieldMaterialRegionDrawing(termRow,p,n,id);`)
    .replaceAll('regionAperture(','installedAperture(roundValue,fromField,').replaceAll('regionTransmission(','installedTransmission(fromField,');
  return shader.replace(settled,drawing)+'\n'+copies.join('\n')+`
    var<private> fieldPage:i32;
    @group(0) @binding(8) var<uniform> contourBasis:array<vec4f,24>;
    @group(0) @binding(7) var<storage,read> fieldExpressions:array<vec4f>;
    fn installedAperture(roundValue:f32,fromField:bool,at:i32,l:Light,p:vec3f,n:vec3f,k:Kernel,id:i32)->f32{
      if(roundValue>=0.){return roundValue;}
      if(fromField){return fieldRegionAperture(at,l,p,n,k,id);}return regionAperture(at,l,p,n,k,id);
    }
    fn installedTransmission(fromField:bool,at:i32,p:vec3f,d:vec3f,end:f32)->vec3f{
      if(fromField){return fieldRegionTransmission(at,p,d,end);}return regionTransmission(at,p,d,end);
    }`;
}

// Count at the optical operation itself. Carry is unnecessary within a
// 128-pixel tile for the output counters; indirect counts use uint64 pairs.
export const wholeMetrics=['linearWrites','cameraSamples','missingRegionPixels','polygonCuts','unionEdgeTests',
  'unpackedEdgeClips','blockerSearches','blockerCandidates','sheetCoverTests','generalFootprints','generalGlassPaths','mediumRegionSpans',
  'generalDustPaths','fullVisibilitySearches','preparedGlassNodes','preparedAirSpans','preparedDustTerms','preparedApertureEdges','outOfSupportFlux','preparedMaterialRegionTests','preparedDustRegionTests','preparedSheetCoverage','preparedCurvedMaterialValues','arithmeticEdges','subsetEdges','unionEdges','segmentUnionEdges','projectedUnionSegments','preparedLimbCoverage','omittedZeroDustProducts','primarySheetSamples','omittedUnionSupports','reusedWorldCorners','preparedDonorIncidences','preparedSourceEdgeOrders','preparedInterpolantBoundaryTests','exteriorRegionReads','exteriorCoverageGroups','exteriorCandidates','exteriorFiniteFallbacks','exteriorArcTests','silhouetteTests','silhouetteDecisions','preparedSolidInterfaces','preparedTransmittedInterfaces','preparedPaneInterfaces','pairPrimaryRootTests','pairPartnerRootTests','pairEntryRoots','pairLawReads','pairUnpreparedLaws','pairInternalReturns','pairTerminalReads','pairExceptionFallbacks','pairRestoredExitLaws','pairChordLossReads','pairFilteredRays','pairCertifiedHits','pairCertifiedMisses','windowSupportValues','windowIntervalTests','windowVisibleSegments','chordFaceEvaluations','windowRuleTests','windowPreparedArcs','windowOwnTests','windowMaskTests','windowVertexValues','windowNamedOwn','windowNamedMasks','windowOrderedHoles','windowSortComparisons','windowOrderedMaskTests','windowPolynomialValues','windowPolynomialCollars','windowDarkReads','windowClearReads','windowAngleAtans','windowEndpointCalls','windowFaceTests','namedSphereExitLaws','stackReads','stackPlaneTests','stackEdgeTests','windowHorizonArcs','convexWindowReads','convexSupportLoads','convexRangeTests','convexSilhouetteFrames','convexEnclosureZeros','convexNamedSquareEdges','convexSquareSlabs','convexAdjacentPairs'];
export const wholeAuditBytes=256*wholeMetrics.length*8+64;
export function auditWholeView(shader){
  const inc=(metric,count='1u')=>'chargeRegion('+wholeMetrics.indexOf(metric)+'u,'+count+');';
  const entries={cut:'polygonCuts',packedCover:'unionEdgeTests',covered:'unpackedEdgeClips',classify:'blockerCandidates',
    sheetCovers:'sheetCoverTests',foot:'generalFootprints',regionSpan:'mediumRegionSpans',segment:'generalDustPaths',first:'fullVisibilitySearches'};
  for(const [fn,metric] of Object.entries(entries)){
    const signature=shader.match(new RegExp('fn '+fn+'\\([^{}]*?\\)(?:->[^{}]+)?\\{'))?.[0];
    if(!signature && fn==='sheetCovers' && !shader.includes('sheetCovers('))continue;
    if(!signature)throw Error('Missing whole-view audit site '+fn);
    shader=shader.replace(signature,signature+inc(metric));
  }
  const generic=shader.indexOf('fn radiance(');
  if(generic>=0){
    let end=shader.indexOf('{',generic)+1,depth=1;
    while(end<shader.length && depth){depth+=Number(shader[end]==='{')-Number(shader[end]==='}');end++;}
    const block=shader.slice(generic,end).replace(/if\(kind==(1|3|4)\)\{/g,site=>site+inc('generalGlassPaths'));
    if(block===shader.slice(generic,end))throw Error('Unknown general glass construction');
    shader=shader.slice(0,generic)+block+shader.slice(end);
  }
  if(shader.includes('fn exteriorLimit(')){
    for(const [site,metric] of [
      ['let info=vec4i(expr[at]);let gate=shapes[info.w];','exteriorRegionReads'],
      ['let row=vec4i(expr[at+1+g]);let s=shapes[i32(expr[row.x].y)];','exteriorCoverageGroups'],
      ['let item=expr[row.x+i];let relative=p-shapes[i32(item.y)].center.xyz;','exteriorCandidates'],
      ['let a=(xy-signs*core)+dir*start;','exteriorArcTests'],
      ['let center=expr[chart];let delta=launch-center.xyz;','silhouetteTests'],
      ['if(abs(g)>err){','silhouetteDecisions'],
      ['instruction=i32(expr[instruction+1].x);h=vec4i(expr[instruction]);','exteriorFiniteFallbacks']
    ]){
      if(!shader.includes(site))throw Error('Missing exterior audit site '+metric);
      shader=shader.replace(site,site+inc(metric));
    }
  }
  if(shader.includes('fn convexIntegral(')){
    const start=shader.indexOf('fn convexIntegral('),end=shader.indexOf('\n}',start)+2;
    const charge=inc('convexSupportLoads','cwLoads')+inc('convexRangeTests','cwRanges')+inc('convexSilhouetteFrames','cwFrames')+
      inc('windowIntervalTests','windowComparisons')+inc('windowOwnTests','windowOwn')+inc('windowMaskTests','windowComparisons-windowOwn')+
      inc('windowVisibleSegments','windowSegments')+inc('windowAngleAtans','windowAtans');
    const body=shader.slice(start,end).replace('let boxes=',inc('convexWindowReads')+'cwLoads=0u;cwRanges=0u;cwFrames=0u;let boxes=')
      .replace('hi.w))){return 0.;','hi.w))){'+inc('convexEnclosureZeros')+'return 0.;')
      .replaceAll('return 0.;',charge+'return 0.;').replace('return max(0.,expr[at].z*total',charge+'return max(0.,expr[at].z*total');
    shader=shader.slice(0,start)+body+shader.slice(end);
    shader=shader.replace('var<private> cwStart:i32;','var<private> cwLoads:u32;var<private> cwRanges:u32;var<private> cwFrames:u32;var<private> cwStart:i32;')
      .replace('let b=cwStart+5*id;','cwLoads++;let b=cwStart+5*id;').replace('if(cwBall!=ball){','if(cwBall!=ball){cwFrames++;')
      .replace('var range=it;let b=cwBounds[group];','cwRanges++;var range=it;let b=cwBounds[group];')
      .replace('let positive=id==1u',inc('convexNamedSquareEdges')+'let positive=id==1u')
      .replace('let a= -o/d;',inc('convexSquareSlabs')+'let a= -o/d;')
      .replace('range=windowClip(range,a,o,d,true);',inc('convexAdjacentPairs')+'windowOwn+=2u;range=windowClip(range,a,o,d,true);')
      .replace('it=windowClip(it,convexSupport(k),o,d,false);','windowOwn++;it=windowClip(it,convexSupport(k),o,d,false);')
      .replace('range=windowClip(range,c,o,d,keep);','windowOwn+=u32(own);range=windowClip(range,c,o,d,keep);');
  }
  const sites=[
    ['fn stackMember(at:i32,p:vec3f,d:vec3f)->vec4i{',inc('stackReads')],
    ['surface=vec4i(expr[at+1+member]);',inc('stackPlaneTests')],
    ['for(var edge=0;edge<4;edge++){',inc('stackEdgeTests')],
    ['let arc=atan2(cross(H,M).z,dot(H,M))-cross(windowPole,M-H).z;',inc('windowHorizonArcs')],
    ['let pair=vec2i(expr[directory+2+2*j].xy);',inc('preparedLimbCoverage')],
    ['for(var leg=0;leg<=i32(mirror>=0);leg++){',inc('blockerSearches')],
    ['let pixel=gid.xy+evaluationOrigin.xy;', 'diagnosticPixel=pixel;auditRegionBucket=(13u*pixel.x+41u*pixel.y)%256u;'],
    ['let program=idsHere.x;', 'diagnosticSample=i;diagnosticProgram=program-1u;'],
    ['let addr=i32(code&0x00ffffffu);','diagnosticSample=i;diagnosticProgram=u32(addr);'],
    ['out/=f32(samples);',inc('primarySheetSamples')],
    ['sampleValues[index]=vec4f(out,select(1.,2.,filterEmitter));',inc('cameraSamples')+'if(zeroDustProducts>0u){'+inc('omittedZeroDustProducts','zeroDustProducts')+'}'],
    ['var atLow:vec4f;var atHigh:vec4f;','if(bank[offset].w>0.){zeroDustProducts+=10u-countOneBits(sourceBits);}'],
    ['sampleValues[index]=vec4f(0,0,0,-1);',inc('missingRegionPixels')],
    ['let ray=rays[h.z%32];','diagnosticNode=vec2i(j,h.x);'],
    ['let path=regionAir(air,p,d,t);','checkExpression(path.S,1u);checkExpression(path.T,2u);'],
    ['if(h.x<0){continue;}let q=p+d*t;', 'checkExpression(w,3u);'],
    ['let change=atHigh-atLow;','checkExpression(atLow.xyz,4u);checkExpression(change.xyz,5u);'],
    ['result.S+=preparedTransmission(extinction,p,d,end,sp.x)*scatter;','checkExpression(scatter,6u);'],
    ['drive+=frac*le*T;','checkExpression(drive,7u);'],
    ['var drive=vec3f(0);','checkExpression(indirect,8u);'],
    ['out+=w*settled(h.x,q,children.z,-d,children.w,normal);','checkExpression(out,9u);'],
    ['fn arithmeticAperture(at:i32,l:Light,p:vec3f,n:vec3f,k:Kernel)->f32{',inc('preparedApertureEdges','u32(expr[at].z)')+inc('arithmeticEdges','u32(expr[at].z)')],
    ['fn segmentUnion(at:i32,l:Light,p:vec3f,n:vec3f,k:Kernel)->f32{',inc('preparedApertureEdges','u32(expr[at].z)')+inc('segmentUnionEdges','u32(expr[at].z)')],
    ['var previous=vec2f(0);','var omittedSupports=0u;var sharedWorld=0u;'],
    ['previous=projectedWorldCorner(e.z,p);','omittedSupports++;sharedWorld+=u32(e.x== -2);'],
    ['let flux=edge(l,p,k,previous,stop);previous=stop;','omittedSupports++;sharedWorld++;'],
    ['axes[op.x]=axis;',inc('projectedUnionSegments')],
    ['if(power < -guard || power>bound+guard){',inc('outOfSupportFlux')],
    ['let s=vec4i(expr[donorPage + at+1+j]);',inc('preparedAirSpans')],
    ['let donor=vec4i(expr[donorPage + donorAddress]);',inc('preparedDustTerms')],
    ['let onSheet=dot(point-s.vertices[selector.y].xyz,side)>=-2e-7;',inc('preparedSheetCoverage')],
    ['let node=vec4i(expr[at]);',inc('preparedMaterialRegionTests')],
    ['let decision=vec4i(expr[at]);',inc('preparedMaterialRegionTests')],
    ['if(node.z>=3){',inc('preparedCurvedMaterialValues')],
    ['if(node.z==5){',inc('preparedSourceEdgeOrders')],
    ['fn materialInterpolant(law:vec3i,p:vec3f,n:vec3f)->bool{',inc('preparedInterpolantBoundaryTests')],
    ['let line=expr[donorPage+branch].xyz;',inc('preparedDustRegionTests')],
    ['if(expr[donorPage + branch].w==1.){',inc('preparedDonorIncidences')],
    ['if(expr[at].y== -3.){',inc('preparedApertureEdges','u32(expr[at].z)')+inc('subsetEdges','u32(expr[at].z)')],
    ['let eta=mat.w;let R=ray.incidence.z;',inc('namedSphereExitLaws')],
    ['let mat=bank[i32(s.v.w)];let kind=i32(s.normal.w);',inc('preparedGlassNodes')],
    ['let c=clamp(-dot(n,d),0.,1.);let eta=select(1./mat.w,mat.w,children.z!=0);',inc('preparedSolidInterfaces')],
    ['let R=.5*(rs*rs+rp*rp);wr=vec3f(R);',inc('preparedTransmittedInterfaces')],
    ['if(kind==4){let T=paneTransmission(dot(n,d),mat.w);',inc('preparedPaneInterfaces')],
    ['textureStore(image,pixel,vec4f(out,1.));',inc('linearWrites')],
  ];
  if(shader.includes('fn windowIntegral('))sites.push(
    ['let dir=vec4i(expr[at+1]);var lines:array<vec3f,384>;','windowAtans=0u;windowEndpoints=0u;windowComparisons=0u;windowSegments=0u;windowOwn=0u;windowOrderedClips=0u;'],
    ['let a0=normalize(base);',inc('windowClearReads')],
    ['if(!clearAnchor && edges.y==0 && weight==0.){',inc('windowDarkReads')],
    ['let liveCount=supportCount;',inc('windowSupportValues','u32(liveCount)')],
    ['let plane=expr[at+entry.x+f];',inc('windowFaceTests')],
    ['let side=dot(guard.xy,uv)+guard.z-guard.w;',inc('windowFaceTests')],
    ['let b=at+entry.z;let basis=expr[b];',inc('windowPolynomialValues')],
    ['if(weight==1.){edges.y=regular;}',"else {"+inc('windowPolynomialCollars')+"}"],
    ['if(cs<=0. || sn>=.01){','windowAtans++;'],
    ['let q=expr[at].xyz+uv.x*expr[at+1].xyz+uv.y*expr[at+2].xyz;',inc('windowVertexValues')],
    ['r=windowClip(r,c,o,d,select(!same || mask.x<e.y,same,e.y==0));','windowOrderedClips+=u32(ordered);'],
    ['let pair=vec2i(expr[at+ownRoots].xy);',inc('windowNamedOwn')],
    ['let pair=vec2i(expr[at+mask.w].xy);',inc('windowNamedMasks')],
    ['if(r.y>r.x){sum+=windowArc(origin,slope,cursor,r.x,centerDirection,n);',inc('windowOrderedHoles')],
    ['let box=expr[rules+1+3*i];',inc('windowRuleTests')],
    ['let pair=vec4i(expr[at+e.w+k/2]);',inc('windowPreparedArcs')],
    ['it=windowClip(it,c,o,d,i>=0 && dot(c.xy,l.xy)>0.);','windowOwn++;'],
    ['let first=z[i];let last=z[i]+end*g[i];',inc('chordFaceEvaluations')],
    ['let h=dot(l.xy,o)+l.z;','windowComparisons++;'],
    ['let delta=b-a;\n  let m=cross(a,delta);','windowSegments++;'],
  );
  shader=shader.replace('if(id< -2){return windowVertex', 'windowEndpoints++;if(id< -2){return windowVertex')
    .replace('return max(0.,clearSum*',inc('windowVisibleSegments','windowSegments')+inc('windowAngleAtans','windowAtans')+'return max(0.,clearSum*');
  shader=shader.replace('return max(0.,total*expr[at].z/(2.*pi));',
    inc('windowAngleAtans','windowAtans')+inc('windowEndpointCalls','windowEndpoints')+inc('windowOrderedMaskTests','windowOrderedClips')+inc('windowOwnTests','windowOwn')+inc('windowMaskTests','windowComparisons-windowOwn')+inc('windowIntervalTests','windowComparisons')+inc('windowVisibleSegments','windowSegments')+'return max(0.,total*expr[at].z/(2.*pi));');
  shader=shader.replace('while(i>0 && holes[i-1].x>r.x){','while(i>0){'+inc('windowSortComparisons')+'if(holes[i-1].x<=r.x){break;}');
  if(shader.includes('fn pairValue('))sites.push(
    ['if(ray.successor>=0 && ray.owner!=0){', "if(ray.owner<0){"+inc('pairPrimaryRootTests')+"}else{"+inc('pairPartnerRootTests')+"}"],
    ['if(ray.successor>=0 && ray.owner!=1){', "if(ray.owner<0){"+inc('pairPrimaryRootTests')+"}else{"+inc('pairPartnerRootTests')+"}"],
    ['let h=sqrt(max(0.,disc));',inc('pairEntryRoots')],
    ['var near=vec2f(1e25,0);var owner=0;', "if(ray.successor<0){"+inc('pairCertifiedMisses')+"}else if(ray.successor>0){"+inc('pairCertifiedHits')+"}"],
    ['let mat=expr[at];\n  if(expr[at+2].x==0.){',inc('pairUnpreparedLaws')],
    ['let x=c*256.;',inc('pairLawReads')],
    ['if(ray.inside!=0){',inc('pairInternalReturns')],
    ['if(near.x==1e25){',inc('pairTerminalReads')],
    ['if(pairException(head,ray.p,ray.d,near.x)){',inc('pairExceptionFallbacks')],
    ['c=ray.incidence.y;ct=ray.incidence.x;R=ray.incidence.z;',inc('pairRestoredExitLaws')],
    ['w*=ray.chordLoss;',inc('pairChordLossReads')],
    ['let value=pairValue(at,view.eye.xyz,d);',inc('pairFilteredRays')]
  );
  for(const [marker,op] of sites){
    if(!shader.includes(marker))throw Error('Missing whole-view audit site '+marker);
    shader=shader.replaceAll(marker,marker+op);
  }
  const run='for(var i=0;i<i32(expr[piece].x);i++){';
  if(!shader.includes(run))throw Error('Missing prepared union run');
  shader=shader.replace(run,inc('preparedApertureEdges','u32(select(expr[piece].x,expr[piece].z,grouped))')+
    inc('unionEdges','u32(select(expr[piece].x,expr[piece].z,grouped))')+run);
  shader=shader.replace('}return supportedFlux(sum,unblocked)*k.amp/(2*pi);','}'+inc('omittedUnionSupports','omittedSupports')+inc('reusedWorldCorners','sharedWorld')+'return supportedFlux(sum,unblocked)*k.amp/(2*pi);');
  return shader+`
    var<private> windowAtans:u32;var<private> windowEndpoints:u32;var<private> windowOrderedClips:u32;var<private> windowOwn:u32;var<private> windowComparisons:u32;var<private> windowSegments:u32;
    var<private> auditRegionBucket:u32;
    var<private> zeroDustProducts:u32;
    var<private> diagnosticPixel:vec2u;
    var<private> diagnosticProgram:u32;
    var<private> diagnosticSample:u32;
    var<private> diagnosticNode:vec2i;
    fn checkExpression(value:vec3f,stage:u32){
      let bits=bitcast<vec3u>(value)&vec3u(0x7fffffffu);
      if(any(bits>=vec3u(0x477fe001u))){
        let at=${256*wholeMetrics.length*2}u;
        if(atomicAdd(&receipt[at],1u)==0u){
          atomicStore(&receipt[at+1u],stage);atomicStore(&receipt[at+2u],diagnosticPixel.x);
          atomicStore(&receipt[at+3u],diagnosticPixel.y);atomicStore(&receipt[at+4u],diagnosticSample);
          atomicStore(&receipt[at+5u],diagnosticProgram);atomicStore(&receipt[at+6u],u32(diagnosticNode.x));
          atomicStore(&receipt[at+7u],u32(diagnosticNode.y));
          for(var j=0u;j<3u;j++){atomicStore(&receipt[at+8u+j],bitcast<u32>(value[j]));}
        }
      }
    }
    fn chargeRegion(metric:u32,n:u32){
      let at=2u*(auditRegionBucket*${wholeMetrics.length}u+metric);
      let old=atomicAdd(&receipt[at],n);if(old+n<old){atomicAdd(&receipt[at+1u],1u);}
    }`;
}

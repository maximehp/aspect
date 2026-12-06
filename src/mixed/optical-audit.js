// Optional counters for an ordinary completed projection. The same entry points
// and arithmetic run with or without this diagnostic. Each invocation reduces
// locally. Paired low/high words also count films exceeding 2^32 operations.
const operations = [
  'coveragePixels',
  'cameraSamples',
  'linearWrites',
  'primaryHitSearches',
  'secondaryHitSearches',
  'materialEvaluations',
  'apertures',
  'sheetCoverTests',
  'zoneLookups',
  'zoneDark',
  'zoneClear',
  'zonePenumbra',
  'bareFallbacks',
  'paneFallbacks',
  'foldedFallbacks',
  'emitterCoverageFallbacks',
  'blockerCandidates',
  'blockerClassifications',
  'shadowFootprints',
  'polygonCuts',
  'unionEvaluations',
  'overlapClips',
  'unionEdgeTests',
  'paneTransmissionEvaluations',
  'glassInterfaceReconstructions',
  'mediumSegments',
  'mediumRegionSpans',
  'mediumTreeNodes',
  'mediumTetrahedra',
  'closedMediumExpressions',
  'scatteringChords',
  'paneInterfaces',
  'fallbacksAfterDielectric',
  'fallbacksAfterPane',
  'finiteSourcePaneFallbacks',
  'roundedEdgeExpressions',
  'enclosureTests',
  'enclosureDark',
  'blockerSearches',
  'unpackedEdgeClips',
  'preparedPolygonReconstructions',
  'preparedEdgeExpressions',
  'blockedFoldedExpressions',
];
const buckets = 256;
const clipOperations = new Set(['polygonCuts', 'unpackedEdgeClips', 'unionEdgeTests', 'preparedPolygonReconstructions']);
const searchOperations = new Set(['blockerSearches', 'sheetCoverTests']);
const scalingMetrics=[
  'coveragePixels','cameraSamples','linearWrites','polygonCuts','unionEdgeTests','unpackedEdgeClips',
  'preparedPolygonReconstructions','blockerSearches','sheetCoverTests','paneFallbacks','paneInterfaces',
  'glassInterfaceReconstructions','mediumRegionSpans','mediumTreeNodes','fallbackDustBoxes','fallbackDustCells',
  'fullPrimarySceneSearches','fullContinuationSceneSearches','preparedEdgeExpressions','materializedContourCuts','compiledCornerPrograms','compiledCornerInterpolations','flatFaceHits',
  'hullAlternativeEvents','primaryMediumTerms','continuationMediumTerms','contourIdentityRejoins','paneProjectionDraws','facetChordHits',
];
function scalingShader(source,paths,shapes,strict=false){
  const metrics=auditMetrics(paths,'geometry',shapes);
  const counted=opticalAuditShader(source,paths,'geometry',shapes);
  const tail=counted.lastIndexOf('var<private> auditOpticalPath:i32;');
  if(tail<0)throw Error('Missing projection audit declaration');
  const body=counted.slice(0,tail).replace(/auditWork\[(\d+)\](\+\+|\+=([^;]+));/g,(all,k,op,value)=>{
    const index=scalingMetrics.indexOf(metrics[k]);
    if(index<0)return '';
    return strict?'auditIncrement('+index+'u,'+(value??'1u')+');':'count_'+metrics[k]+op+';';
  });
  if(body.includes('auditWork['))throw Error('Unexpected dynamic scaling counter');
  if(strict){
    // Charge at the operation site. A missing sample or a later early return
    // does not drop earlier operations from the count.
    const pixel=body.includes('let pixel=tileDescriptor.xy+gid.xy;')?
      'let pixel=tileDescriptor.xy+gid.xy;':'let pixel=tileOrigin+gid.xy;';
    if(!body.includes(pixel))throw Error('Missing camera audit address');
    return body.replaceAll(pixel,pixel+'auditBucket=(13u*pixel.x+41u*pixel.y+67u*gid.z)%'+buckets+'u;')+`
      @group(0) @binding(7) var<storage,read_write> auditTotals:array<atomic<u32>>;
      var<private> auditBucket:u32;
      var<private> auditLastInterface:i32;
      fn auditFlush(pixel:vec2u){}
      fn auditIncrement(index:u32,n:u32){
        let at=2u*(auditBucket*${scalingMetrics.length}u+index);
        let old=atomicAdd(&auditTotals[at],n);
        if(old+n<old){atomicAdd(&auditTotals[at+1u],1u);}
      }`;
  }
  // Scalar counters never need indirect addressing. Flush each invocation at
  // precisely the same sites as the full attribution program (including air).
  return body+'var<private> auditLastInterface:i32;\n'+scalingMetrics.map(k=>'var<private> count_'+k+':u32;').join('\n')+`
    @group(0) @binding(7) var<storage,read_write> auditTotals:array<atomic<u32>>;
    fn auditFlush(pixel:vec2u){
      let base=2u*${scalingMetrics.length}u*(((pixel.y/16u)*131u+pixel.x/16u)%${buckets}u);
      ${scalingMetrics.map((k,i)=>`if(count_${k}!=0u){let old=atomicAdd(&auditTotals[base+${2*i}u],count_${k});
        if(old+count_${k}<old){atomicAdd(&auditTotals[base+${2*i+1}u],1u);}}`).join('\n')}
    }`;
}
function auditMetrics(paths, mode, shapes) {
  if(mode==='scaling'||mode==='strict-scaling')return scalingMetrics;
  const keys = operations.slice();
  if (mode==='geometry' || mode==='geometry-lanes') keys.push('generalApertureScheduleReads','materializedContourCuts','compiledCornerPrograms','compiledCornerInterpolations','flatFaceHits','paneProjectionDraws','sphereContourReads','sphereNamedFront','sphereNamedRear','contourIdentityRejoins','primaryMediumTerms','continuationMediumTerms','facetMediumTerms','facetChordReads','facetChordHits','receiverGateReads','receiverGateCuts','receiverGateEmpty','receiverGateFull','shadowCoreEvaluations','enclosedShadowEdges','sourceMediumEvaluations','sourceMediumFallbacks','sourceMediumCells','boxBandReads','boxBandFaceComparisons','boxBandEndpointComparisons','sweepMasks','sweepRankLookups','certifiedDustBoxSpans','certifiedBlockerClasses','preparedDielectricPairs','preparedPanePairs','interfacePairLookups','endpointDonorSets','endpointDonorGroups','endpointDonorExclusions','sectionExpressionReads','sectionExpressionRows','sectionExpressionFallbacks','dustShortRegions','dustEndpointOrderComparisons','dustTangentDomains','hullAlternativeEvents','hullAlternativeExpressions','dustLineParallel','dustLineBoundary','dustLineRegionEvaluations','dustLineRegionSkips','dustLineRegionSpans','preparedSourceHorizons','generalSourceHorizons','gatePathFallbacks','edgeHalfPlanes','orderedHullTerms','orderedHullReads','shadeGateZeros','dielectricReflectionsOrSplits','primaryVisibilityFallbacks','continuationVisibilityFallbacks','posedHitEvaluations','posedSolidComparisons','dustRegionLookups','preparedDustCells','fallbackDustCells','preparedDustCandidates','preparedDustBoxes','fallbackDustBoxes','preparedGateSections','preparedPaneComposites','fullPrimarySceneSearches','fullContinuationSceneSearches');
  if(mode==='cuts')for(const type of ['source','hull','sheet','sphere','union'])for(const action of ['Keep','Discard','Mixed'])keys.push(type+'Cut'+action);
  if (mode==='gate') keys.push(...Array.from({length:9},(_,k)=>'gateCorners'+k),
    'gateDepth','gateMissingReceiver','gateBadCorner','gateBadOrder','gateUncertain','gateProgram');
  if (mode === 'shapes') for(let i=0;i<shapes;i++)keys.push('shape'+i+'PlaneClips');
  if (mode !== 'paths' && mode !== 'selected') return keys;
  for (const path of [...Array.from({length:paths},(_,i)=>'path'+i), 'apparentEmitter','cameraDielectric','cameraPane'])
    for (const op of ['ShadowClips','LightingBlockerSearches','GlassPathReconstructions']) keys.push(path+op);
  return keys;
}
export function opticalAuditShader(shader, paths = 0, mode = 'scalar', shapes = 0, selected = -1) {
  if(mode==='scaling'||mode==='strict-scaling')return scalingShader(shader,paths,shapes,mode==='strict-scaling');
  const sharedLanes = mode === 'geometry-lanes';
  if (sharedLanes) mode = 'geometry';
  const metrics = auditMetrics(paths, mode, shapes);
  const index=name=>metrics.indexOf(name);
  const inc = name => {
    let code='auditWork['+index(name)+']++;';
    if (mode==='paths' || mode==='selected') {
      if (name==='glassInterfaceReconstructions') code+='auditWork['+index('cameraDielectricGlassPathReconstructions')+']++;';
      if (name==='paneInterfaces') code+='auditWork['+index('cameraPaneGlassPathReconstructions')+']++;';
    }
    return code;
  };
  if (mode === 'paths' || mode === 'selected' || mode === 'shapes' || mode === 'receivers') {
    const signature=shader.match(/fn aperture\(([^{}]*)\)->f32\{/);
    if(!signature || !signature[1].includes('zonePath:i32'))throw Error('Missing indexed aperture for attribution');
    const args=signature[1].split(',').map(s=>s.trim().split(':')[0]).join(',');
    const group='select('+paths+',zonePath,zonePath>=0)';
    const charge = mode === 'shapes' ? '' : mode === 'receivers'
      ? 'if(zonePath=='+selected+'){auditReceiver(select('+shapes+',owner,owner>=0),auditValues()-before);}'
      : 'auditCharge('+group+',auditValues()-before);';
    shader=shader.replace(signature[0],signature[0]+
      (mode==='shapes'?'auditOpticalPath=zonePath;':'let before=auditValues();')+
      'let result=observedAperture('+args+');'+charge+'return result;}\n'+
      signature[0].replace('fn aperture(', 'fn observedAperture('));
  }
  if (mode==='shapes') {
    const sig='fn foot(l:Light,p:vec3f,id:i32,mirror:i32,fold:i32,side:f32,poly:ptr<function,Poly>){';
    if(!shader.includes(sig))throw Error('Unknown footprint operator');
    shader=shader.replace(sig,sig+'let old=auditWork['+index('polygonCuts')+'];observedFoot(l,p,id,mirror,fold,side,poly);'+
      'if(auditOpticalPath=='+selected+'){auditWork['+operations.length+'+id]+=auditWork['+index('polygonCuts')+']-old;}}\n'+
      sig.replace('fn foot(', 'fn observedFoot('));
  }
  if(mode==='dust'){
    shader=shader.replace('let path=segment(q.p,q.d,h.t,true);',
      'auditDustAddress=u32(q.owner+1)*6u+3u*u32(dustChart>=0);auditDust=vec3u(0);let path=segment(q.p,q.d,h.t,true);'+
      'for(var k=0u;k<3u;k++){if(auditDust[k]!=0u){let at='+2*buckets*metrics.length+'u+2u*(auditDustAddress+k);let old=atomicAdd(&auditTotals[at],auditDust[k]);if(old+auditDust[k]<old){atomicAdd(&auditTotals[at+1u],1u);}}}')
      .replace('let off=p-bank[offset].xyz;', 'if(entering< -1 && j<3){auditDust[j]++;}let off=p-bank[offset].xyz;');
    shader+='\nvar<private> auditDustAddress:u32;var<private> auditDust:vec3u;';
  }
  if(mode==='camera'){
    const marker='fn first(p:vec3f,d:vec3f,owner:i32)->Hit{';
    if(!shader.includes(marker))throw Error('Missing full camera hit');
    shader=shader.replace(marker,marker+`let address=${2*buckets*metrics.length}u+2u*u32(owner+1);
      let old=atomicAdd(&auditTotals[address],1u);if(old==0xffffffffu){atomicAdd(&auditTotals[address+1u],1u);}`);
  }
  if(mode==='pairs'){
    const call='iv=packedCover(&points,ranges[i],a,b,j<i);';
    if(!shader.includes(call))throw Error('Missing streamed overlap');
    shader=shader.replace(call,`let pair=u32(refs[j].x*${shapes}+refs[i].x);
      let address=${2*buckets*metrics.length}u+2u*pair;
      let prior=atomicAdd(&auditTotals[address],1u);
      if(prior==0xffffffffu){atomicAdd(&auditTotals[address+1u],1u);}`+call);
  }
  function after(marker, addition, required = true) {
    if (!shader.includes(marker)) {
      if (required) throw Error('Missing optical counter site ' + marker);
      return;
    }
    // Only the two copies of the volume integrand share counter sites.
    // A matching token in a later, unrelated helper belongs to that helper.
    const at=shader.indexOf(marker);
    const main=shader.indexOf('fn segmentZone('),terminal=shader.indexOf('fn terminalSegment(');
    if(main>=0 && at>=main && at<shader.indexOf('\n}',main) && terminal>=0){
      const end=shader.indexOf('\n}',terminal);
      const body=shader.slice(terminal,end);
      shader=shader.slice(0,terminal)+body.replace(marker,marker+addition)+shader.slice(end);
    }
    shader = shader.replace(marker, marker + addition);
  }
  function entry(name, op, required = true) {
    const match = shader.match(new RegExp('fn ' + name + '\\([^{}]*\\)[^{}]*\\{'));
    if (match) after(match[0], inc(op));
    else if (required) throw Error('Missing counted optical function ' + name);
  }
  if(mode==='cuts'){
    const sig=shader.match(/fn aperture\([^{}]*\)->f32\{/)[0];
    after(sig,'auditClipType=0;');
    after('fn foot(l:Light,p:vec3f,id:i32,mirror:i32,fold:i32,side:f32,poly:ptr<function,Poly>){',
      'auditClipType=select(select(2,3,shapes[id].center.w>0.),1,shapes[id].center.w<0.);');
    const intersection=shader.match(/fn intersection\([^{}]*\)\{/)[0];
    after(intersection,'auditClipType=4;');
    after('if(!prepared && !fixed){if(inside==(*poly).n){',
      'auditWork['+index('sourceCutKeep')+'+3*auditClipType]++;');
    after('return;}if(inside==0){(*poly).n=0;',
      'auditWork['+index('sourceCutDiscard')+'+3*auditClipType]++;');
    const marker='let terms=select((*poly).n,i32(program&7u),prepared);';
    after(marker,'if(!prepared && !fixed){auditWork['+index('sourceCutMixed')+'+3*auditClipType]++;}');
    shader+='\nvar<private> auditClipType:i32;';
  }
  if(mode==='gate'){
    const start=shader.indexOf('fn preparedGate(');
    if(start<0)throw Error('Missing gate section operator');
    let part=shader.slice(start);
    const incGate=k=>'if(path=='+selected+'){'+inc(k)+'}';
    part=part.replace('if(path<0 || count<4 || count>5)', 'if(path=='+selected+'){auditWork['+index('gateCorners0')+'+min(8,count)]++;}if(path<0 || count<4 || count>5)')
      .replace('if(depth<.001){','if(depth<.001){'+incGate('gateDepth'))
      .replace('if(at<0){return false;}let box','if(at<0){'+incGate('gateMissingReceiver')+'return false;}let box')
      .replace('if(near.x==near.y || near.z==near.w){','if(near.x==near.y || near.z==near.w){'+incGate('gateBadCorner'))
      .replace('else if(code!=(first+i)%4){','else if(code!=(first+i)%4){'+incGate('gateBadOrder'))
      .replace('if(min(abs(x),abs(y))<=err){','if(min(abs(x),abs(y))<=err){'+incGate('gateUncertain'))
      .replace('let terms=vec4i(zones[section+idx*count+first]);',incGate('gateProgram')+'let terms=vec4i(zones[section+idx*count+first]);');
    shader=shader.slice(0,start)+part;
  }
  if(mode==='geometry'){
    for(const [fn,end,marker] of [
      ['fn covered(','fn packedCover(','for(var j=0;j<(*poly).n;j++){'],
      ['fn packedCover(','fn classify(','for(var j=0;j<range.y;j++){'],
    ]){
      const a=shader.indexOf(fn),b=shader.indexOf(end,a),part=shader.slice(a,b);
      if(!part.includes(marker))throw Error('Missing interval half-plane in '+fn);
      shader=shader.slice(0,a)+part.replace(marker,marker+inc('edgeHalfPlanes'))+shader.slice(b);
    }
    shader=shader.replace('return first(p,d,owner);\n      }',
      'if(owner<0){'+inc('primaryVisibilityFallbacks')+'}else{'+inc('continuationVisibilityFallbacks')+'}return first(p,d,owner);\n      }');
    shader=shader.replace('if(id<0){return first(p,d,owner);}',`if(id<0){if(owner<0){${inc('primaryVisibilityFallbacks')}}else{${inc('continuationVisibilityFallbacks')}}return first(p,d,owner);}${inc('posedHitEvaluations')}`);
    after('if(other>=0){',inc('posedSolidComparisons'),false);
    after('fn first(p:vec3f,d:vec3f,owner:i32)->Hit{','if(owner<0){'+inc('fullPrimarySceneSearches')+'}else{'+inc('fullContinuationSceneSearches')+'}',false);
    after('let q=(*poly).p[(corner+head.x-offset)%head.x];',inc('hullAlternativeEvents'),false);
    after('let action=vec4i(zones[head.w+state]);',inc('hullAlternativeExpressions'),false);
    entry('dustRegion','dustRegionLookups',false);
    after('if(dustShort && row.y>=0.){',inc('dustShortRegions'),false);
    entry('lineDustFaces','dustLineRegionEvaluations',false);
    after('while(pair<0){',inc('dustEndpointOrderComparisons'),false);
    after('digit=2;tangent=true;',inc('dustTangentDomains'),false);
    after('if(abs(g)<=parallel[j]){',inc('dustLineParallel'),false);
    after('if(pair<0){',inc('dustLineBoundary'),false);
    after('if(faces.x== -4){',inc('dustLineRegionSkips'),false);
    after('if(faces.x>= -1){',inc('dustLineRegionSpans'),false);
    
    after('if(h.z>=0.){',inc('preparedSourceHorizons'),false);
    after('(*base).n=i32(coeff.w);',inc('preparedSourceHorizons'),false);
    after('!preparedHorizon(l,p,n,owner,zonePath,&base)){',inc('generalSourceHorizons'),false);
    after(shader.includes('fn receiverGate(')?'!receiverGate(l,p,gate,zonePath,&base)){':'!preparedGate(l,p,gate,zonePath,owner,n,&base)){',inc('gatePathFallbacks'),false);
    entry('receiverGate','receiverGateReads',false);
    if(shader.includes('fn preparePaneAir(')){
      shader+='\nvar<private> auditPaneAir:bool;';
      after('eye:vec3f,d:vec3f,at:u32){','auditPaneAir=true;');
      after('if(program>=0){code=i32(viewRegions[program+i/4][i%4]);','if(code>=0){if(auditPaneAir){'+inc('continuationMediumTerms')+'}else{'+inc('primaryMediumTerms')+'}}',false);
    }else after('if(program>=0){code=i32(viewRegions[program+i/4][i%4]);','if(code>=0){'+inc('primaryMediumTerms')+'}',false);
    after('if(unchangedNext>=0 && keptContour){',inc('contourIdentityRejoins'),false);
    after('fn zoneCut(poly:ptr<function,Poly>,line:vec3f,mask:u32){','if(mask>=65536u){'+inc('materializedContourCuts')+'}',false);
    after('if(accepted){apertureSchedule=desc.y;',inc('generalApertureScheduleReads'),false);
    entry('paneDrawing','paneProjectionDraws',false);
    after('if(other<= -5){',inc('flatFaceHits'),false);
    entry('evaluateContourCorners','compiledCornerPrograms',false);
    after('(*poly).p[4+i]=mix(a,b,da/(da-db));',inc('compiledCornerInterpolations'),false);
    entry('sphereRegion','sphereContourReads',false);
    after('if(z>q.w){',inc('sphereNamedFront'),false);
    after('if(z< -q.w){',inc('sphereNamedRear'),false);
    entry('facetExit','facetChordReads',false);
    after('if(relation==1){',inc('facetMediumTerms'),false);
    after('if(relation==2){',inc('facetMediumTerms'),false);
    after('if(relation==3){',inc('facetMediumTerms'),false);
    after('if(exit>=0){drawing=vec2i(exit,-1);',inc('facetChordHits'),false);
    after('if(any(masks==vec4i(0))){',inc('receiverGateEmpty'),false);
    after('if(all(masks==vec4i(15))){',inc('receiverGateFull'),false);
    shader=shader.replace('zoneCut(base,plane,mask);canonical=false;', 'if(mask==16u){'+inc('receiverGateCuts')+'}zoneCut(base,plane,mask);canonical=false;');
    after('if(section>=0){',inc('preparedDustBoxes'),false);
    after('var near=sp.x;var far=sp.y;',inc('fallbackDustBoxes'),false);
    after('let terms=vec4i(zones[section+idx*count+first]);',inc('preparedGateSections'),false);
    after('if(region>=0){let read=vec4i(viewRegions[region+1+t]);',inc('preparedDustCandidates'),false);
    after('let off=p-bank[offset].xyz;',shader.includes('let region=dustRegion(j);') ?
      `if(entering>= -1){${inc('preparedDustCells')}}else{${inc('fallbackDustCells')}}` : inc('fallbackDustCells'),false);
    after('preparedClass=true;',inc('certifiedBlockerClasses'),false);
    entry('interfacePair','interfacePairLookups',false);
    after('let composed=interfacePair(filmUV,route);','if(composed.x>=0){'+inc('preparedDielectricPairs')+'}',false);
    after('let surfaceID=interfacePair(filmUV,route);','if(surfaceID.x>=0){'+inc('preparedPanePairs')+'}',false);
    after('let core=zones[at]+motion.xyxy*(p[i32(motion.z)]-motion.w);',inc('shadowCoreEvaluations'),false);
    after('if(all(min(a,b)>core.xy) && all(max(a,b)<core.zw)){',inc('enclosedShadowEdges'),false);
    entry('sourceFaces','sourceMediumEvaluations',false);
    after('pair=sourceFaces(i,d);','if(pair.x== -100){'+inc('sourceMediumFallbacks')+'}else{'+inc('sourceMediumCells')+'}',false);
    after('let read=vec4i(viewRegions[region+1+row]);',inc('preparedDustCandidates'),false);
    after('pendingRows=activeWord.x & u32(groupRows.y);','auditWork['+index('endpointDonorExclusions')+']+=countOneBits(u32(groupRows.y)& ~pendingRows);',false);
    entry('namedBoxBoundary','boxBandReads',false);
    after('if((donorBoundary[k]&bit)!=0u){',inc('boxBandEndpointComparisons'),false);
    after('if((donorBoundary[3+k]&bit)!=0u){',inc('boxBandEndpointComparisons'),false);
    after('let xy=sweepAxes[k];',inc('boxBandFaceComparisons'),false);
    entry('lineDonors','sweepMasks',false);
    entry('sweepRank','sweepRankLookups',false);
    after('if(insideBox){',inc('certifiedDustBoxSpans'),false);
    entry('chordDonors','endpointDonorSets',false);
    entry('donorGroup','endpointDonorGroups',false);
    after('if((activeWord.x&(1u<<u32(donor%16)))==0u){',inc('endpointDonorExclusions'),false);
    entry('drawSections','sectionExpressionReads',false);
    after('let row=vec4i(zones[h.z+i]);',inc('sectionExpressionRows'),false);
    after('continue;}variant=i32(zones[h+2].x);',inc('sectionExpressionFallbacks'),false);
    entry('readPortalPolygon','orderedHullReads',false);
    after('let desc=vec2i(zones[program.w+2*i].xy);',inc('orderedHullTerms'),false);
    after('if(domain.x*dot(pane.normal.xyz,p-pane.center.xyz)>domain.y){',inc('shadeGateZeros'),false);
    after('let reflected=reflect(q.d,n);',inc('dielectricReflectionsOrSplits'),false);
  }
  for (const [func, op] of Object.entries({
    settled: 'materialEvaluations',
    aperture: 'apertures',
    sheetCovers: 'sheetCoverTests',
    classify: 'blockerClassifications',
    foot: 'shadowFootprints',
    cut: 'polygonCuts',
    intersection: 'overlapClips',
    packedCover: 'unionEdgeTests',
    covered: 'unpackedEdgeClips',
    paneTransmission: 'paneTransmissionEvaluations',
    segment: 'mediumSegments',
    regionSpan: 'mediumRegionSpans',
  }))
    entry(func, op, !['sheetCovers', 'paneTransmission', 'regionSpan', 'segment'].includes(func));
  if (shader.includes('fn segmentZone('))
    shader = shader.replace(
      '->Segment{' + inc('mediumSegments') + 'return segmentZone',
      '->Segment{return segmentZone',
    );
  if (shader.includes('fn enclosedPoint(')) {
    entry('enclosedPoint', 'enclosureTests');
    const i = shader.indexOf('fn enclosedPoint('),
      end = shader.indexOf('return true;', i);
    shader = shader.slice(0, end) + inc('enclosureDark') + shader.slice(end);
  }
  entry('lightingZone', 'zoneLookups', false);
  after(
    'let expression=i32(row.x);',
    'if(expression>1 && row.y==1.){' + inc('roundedEdgeExpressions') + '}',
    false,
  );
  after(
    'let expression=i32(row.x);',
    `if(expression==0){${inc('zoneDark')}}else if(expression==1){${inc('zoneClear')}}else if(expression>1){${inc('zonePenumbra')}}`,
    false,
  );
  const base = shader.includes('zoneNode=lightingZone(')
    ? (shader.includes('fn preparedHorizon(') ? 'else{if(k.amp!=1. || !preparedHorizon(' : 'else{cut(&base,line(l,n,p));')
    : 'var base=square();cut(&base,line(l,n,p));';
  if (!shader.includes(base)) throw Error('Missing aperture fallback counter');
  const header = shader.match(/zones\[owner\*(\d+)\+path\]/)?.[1];
  const gated = header
    ? `if(owner>=0 && zonePath>=0 && gate>=0 && zones[owner*${header}+zonePath].x>=0.){${inc('finiteSourcePaneFallbacks')}}`
    : '';
  const fallback =
    gated +
    `if(owner>=0 && auditLastInterface==3){${inc('fallbacksAfterDielectric')}}if(owner>=0 && auditLastInterface==4){${inc('fallbacksAfterPane')}}if(owner<0){${inc('emitterCoverageFallbacks')}}else if(mirror>=0){${inc('foldedFallbacks')}}else if(gate>=0){${inc('paneFallbacks')}}else{${inc('bareFallbacks')}}`;
  shader = shader.replace(
    base,
    base.startsWith('else{') ? 'else{' + fallback + base.slice(5) : fallback + base,
  );
  const candidate = shader.match(
    /for\(var leg=0;leg<=i32\(mirror>=0\);leg\+\+\)\{\s*for\(var i=0;i<\d+;i\+\+\)\{/,
  );
  if(candidate)after(candidate[0],inc('blockerCandidates'));
  else after('for(var candidate=0;candidate<candidateCount;candidate++){',inc('blockerCandidates'));
  after('for(var leg=0;leg<=i32(mirror>=0);leg++){', inc('blockerSearches'));
  if (shader.includes('fn zoneCut(')) {
    const prepared = shader.includes('let prepared=mask<16u;');
    after('fn zoneCut(poly:ptr<function,Poly>,line:vec3f,mask:u32){',
      'if(mask<16u){' + inc(prepared ? 'preparedEdgeExpressions' : 'preparedPolygonReconstructions') + '}');
  }
  shader=shader.replace('zoneCut(base,plane,mask);canonical=false;', 'if(mask==16u){'+inc('polygonCuts')+'}zoneCut(base,plane,mask);canonical=false;');
  shader=shader.replace('zoneCut(poly,plane,tailMask);','if(tailMask==16u){'+inc('polygonCuts')+'}zoneCut(poly,plane,tailMask);');
  const sealedFold = shader.match(/if\(\(lamp==\d+ && mirror==\d+\)(?: \|\| \(lamp==\d+ && mirror==\d+\))*\)\{/);
  if (sealedFold) after(sealedFold[0], inc('blockedFoldedExpressions'));
  after(
    'var sum=area(l,p,k,&base);',
    shader.includes('zoneNode=lightingZone(')
      ? 'if(zoneNode<0){' + inc('unionEvaluations') + '}'
      : inc('unionEvaluations'),
  );
  after('else if(kind==3){', inc('glassInterfaceReconstructions'), false);
  after('for(var t=0;t<tree.x;){', inc('mediumTreeNodes'), false);
  after('for(var t=0;t<last;){','if(region<0){'+inc('mediumTreeNodes')+'}',false);
  after('if(offset<0){continue;}', inc('mediumTetrahedra'), false);
  after(
    'let proved=q.owner<0 && certified>=0;',
    'auditLastInterface=select(-1,i32(shapes[max(q.owner,0)].normal.w),q.owner>=0);',
    false,
  );
  after('let primary=q.owner<0 && hasViewProgram;', 'auditLastInterface=select(-1,i32(shapes[max(q.owner,0)].normal.w),q.owner>=0);', false);
  if(shader.includes('let paired=surfaceID.x!= -2 &&')){
    after('let surfaceID=interfacePair(filmUV,route);','if(surfaceID.x<0){'+inc('paneInterfaces')+'}'+(mode==='geometry'?'else{'+inc('preparedPaneComposites')+'}':''));
  }else if(shader.includes('let paired=surfaceID.x!= -2;')){
    after('let paired=surfaceID.x!= -2;', 'if(!paired){'+inc('paneInterfaces')+'}'+(mode==='geometry'?'else{'+inc('preparedPaneComposites')+'}':''));
  }else after('else if(kind==4){', inc('paneInterfaces'), false);
  after('let len=hi-lo;let x=k*len;', inc('scatteringChords'), false);
  if (shader.includes('fn spanZone(')) {
    shader = shader.replace(
      '->vec2f{' + inc('mediumRegionSpans') + 'return spanZone',
      '->vec2f{return spanZone',
    );
    if(shader.includes('fn selectedSpan(')){
      after('let specified=pair.x!= -100;', (shader.includes('var<private> activeFacetPair:')?'if(code<0 && !specified && activeFacetPair.x<0){':'if(code<0 && !specified){') + inc('mediumRegionSpans') + '}');
    }else after('code:i32)->vec2f{', (shader.includes('var<private> activeFacetPair:')?'if(code<0 && activeFacetPair.x<0){':'if(code<0){') + inc('mediumRegionSpans') + '}');
  }
  const medium = shader.match(/let last=select\(\d+,known\+1,known>=0\);/);
  if (medium)
    after(
      medium[0],
      'if(known>=0){' + inc('closedMediumExpressions') + '}else{' + inc('mediumSegments') + '}',
    );
  after(
    'fn firstRange(p:vec3f,d:vec3f,owner:i32,low:i32,high:i32)->Hit{',
    `if(owner<0){${inc('primaryHitSearches')}}else{${inc('secondaryHitSearches')}}`,
  );
  for (const [marker, name] of [
    [shader.includes('fn sampleSide(')?'footprints[gid.y*sampleSide()+gid.x]=':'footprints[gid.y*TILE_SIDE+gid.x]=', 'coveragePixels'],
    ['samples[addr]=vec4f(L/f32(count),', 'cameraSamples'],
    ['textureStore(destination,pixel,vec4f(L,1));', 'linearWrites'],
  ]) {
    if (!shader.includes(marker)) throw Error('Missing projection counter ' + name);
    shader = shader.replaceAll(marker, inc(name) + 'auditFlush(pixel);' + marker);
  }
  shader=shader.replace('samples[air]=vec4f(medium.S,','auditFlush(pixel);samples[air]=vec4f(medium.S,');
  shader=shader.replace('preparePaneAir(root,expr,pair,view.eye.xyz,d,at);','preparePaneAir(root,expr,pair,view.eye.xyz,d,at);auditFlush(pixel);');
  const counted = (
    shader +
    `
    ${mode==='receivers' ? `fn auditReceiver(id:i32,delta:vec3u){
      for(var k=0u;k<3u;k++){
        let address=${2*buckets*metrics.length}u+6u*u32(id)+2u*k;
        let old=atomicAdd(&auditTotals[address],delta[k]);
        if(old+delta[k]<old){atomicAdd(&auditTotals[address+1u],1u);}
      }
    }` : ''}
    var<private> auditOpticalPath:i32;
    fn auditValues()->vec3u{
      return vec3u(${[...clipOperations].map(k=>'auditWork['+index(k)+']').join('+')},
        ${[...searchOperations].map(k=>'auditWork['+index(k)+']').join('+')},auditWork[${index('paneFallbacks')}]);
    }
    fn auditCharge(path:i32,delta:vec3u){
      ${mode==='selected'?'if(path!='+selected+'){return;}':''}
      let i=${operations.length}+3*path;
      auditWork[i]+=delta.x;auditWork[i+1]+=delta.y;auditWork[i+2]+=delta.z;
    }
    var<private> auditLastInterface:i32;
    var<private> auditWork:array<u32,${metrics.length}>;
    @group(0) @binding(7) var<storage,read_write> auditTotals:array<atomic<u32>>;
    fn auditFlush(pixel:vec2u){
      let bucket=((pixel.y/16u)*131u+pixel.x/16u)%${buckets}u;
      for(var i=0u;i<${metrics.length}u;i++){
        let n=auditWork[i];if(n==0u){continue;}
        let k=2u*(bucket*${metrics.length}u+i);let prev=atomicAdd(&auditTotals[k],n);
        if(prev+n<prev){atomicAdd(&auditTotals[k+1u],1u);}
      }
    }`
  );
  if (!sharedLanes) return counted;
  if (metrics.length * 16 * 4 > 16384) throw Error('Optical counters exceed workgroup storage');
  // The counted projector only dispatches compute. Each lane owns its own
  // counters, including on early return. No barrier or inter-lane reduction.
  const computeEntry = /(@compute @workgroup_size\(4,(?:CAMERA_SAMPLE_Y|4)\) fn (?:classifyCameraPixel|camera(?:Terminal)?Samples|cameraTerminalMedium|cameraPaneMedium|cameraPaneSamples|writeCameraPixel)\()(@builtin\(global_invocation_id\) gid:vec3u\) ?\{)/g;
  if (!counted.includes('fn cameraTerminalSamples(')) throw Error('Workgroup audit needs 4 × 4 camera kernels');
  return counted.replace(/@fragment fn fs\([^]*?\n\}/, '')
    .replace(computeEntry, '$1@builtin(local_invocation_index) lane:u32,$2auditLane=lane;')
    .replace('var<private> auditWork:array<u32,'+metrics.length+'>;',
      'var<private> auditLane:u32;var<workgroup> auditLanes:array<u32,'+(16*metrics.length)+'>;')
    .replace(/auditWork\[([^\]]+)\]/g, 'auditLanes[16u*u32($1)+auditLane]');
}
export function projectionAudit(device, paths = 0, mode = 'scalar', shapes = 0) {
  const metrics = auditMetrics(paths, mode, shapes);
  const firstPair=buckets*metrics.length*2;
  const size = (firstPair+(mode==='pairs'?shapes*shapes*2:mode==='receivers'?6*(shapes+1):mode==='camera'?2*(shapes+1):mode==='dust'?12*(shapes+1):0))*4;
  const buffer = device.createBuffer({
    size,
    usage: GPUBufferUsage.STORAGE | GPUBufferUsage.COPY_SRC | GPUBufferUsage.COPY_DST,
  });
  const read = device.createBuffer({ size, usage: GPUBufferUsage.COPY_DST | GPUBufferUsage.MAP_READ });
  return {
    buffer,
    async take() {
      const e = device.createCommandEncoder();
      e.copyBufferToBuffer(buffer, 0, read, 0, size);
      e.clearBuffer(buffer);
      device.queue.submit([e.finish()]);
      await read.mapAsync(GPUMapMode.READ);
      const sums = metrics.map(() => 0),
        words = new Uint32Array(read.getMappedRange());
      for (let i = 0; i < firstPair; i += 2)
        sums[(i / 2) % metrics.length] += words[i] + 4294967296 * words[i + 1];
      const result=Object.fromEntries(metrics.map((k,i)=>[k,sums[i]]));
      for(let i=firstPair;i<words.length;i+=2){
        const pair=(i-firstPair)/2,n=words[i]+4294967296*words[i+1];
        if(mode==='dust'){if(n)result['dustFrom'+(Math.floor(pair/6)-1)+(pair%6>=3?'Prepared':'General')+'Medium'+pair%3]=n;}else if(mode==='camera'){result['fullHitFrom'+(pair-1)]=n;}else if(mode==='receivers'){
          result['receiver'+Math.floor(pair/3)+['ShadowClips','LightingBlockerSearches','GlassPathReconstructions'][pair%3]]=n;
        }else if(n)result['edgeOf'+Math.floor(pair/shapes)+'Against'+pair%shapes]=n;
      }
      read.unmap();return result;
    },
  };
}

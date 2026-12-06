import {prepareReceiverWindows} from './receiver-windows.js';
import {terminalFootprints} from './world-terminal-projection.js';
import {terminalSheetStacks} from './terminal-sheet-stack.js';
import {pairRegions,packPair} from './sphere-pair.js';
import {bindSilhouetteGeometry,silhouettePredicates} from './sphere-silhouette-predicate.js';
import {patchDirections} from './sphere-pencil-bounds.js';
import {exteriorDrawings} from './exterior-drawing.js';
import {sceneSphereApertures} from './scene-sphere-apertures.js';
import {prepareRegionTransport,fresnel} from './sphere-region-field.js';
import {donorExtinction} from './donor-extinction.js';
import {donorPages,donorWorkspace} from './donor-expression-store.js';
import {materialSegments} from './material-pages.js';
import {glazingRims} from './glazing-rim.js';
import {roundedLimbCoverage} from './rounded-limb-coverage.js';
import {refractedInterfaceRegions} from './refracted-interface-regions.js';
import {sheetEdgeCoverage} from './sheet-edge-coverage.js';
import {materialApertureField} from './material-aperture-field.js';
import {emitterProjection} from './emitter-projection.js';
import {dustRegionLookup} from './projected-dust-query.js';
import {projectedDustRegions} from './projected-dust-regions.js';
import {sphereDonorSections} from './dust-view-chart.js';
import {donorIncidences,meridianSide,meridianOrderSide} from './donor-incidence.js';
import {curvedViewRegions} from './curved-view-regions.js';
import {conformingMesh} from './conforming-regions.js';
import {shadowEventRegions} from './projected-shadow-events.js';
import {sceneGeometry,expressionStore,poseBasis,prepareEyeVisibility,unit,plus,minus,times,along,dot,reflect,nearestSurface} from './region-geometry.js';
import {apertureCompiler} from './region-apertures.js';
import {volumeCompiler} from './region-volume.js';

export {displacedMedia} from './packet-domains.js';
export function materialDrawing(apertures,volume,store,s,point,n,wo,face=-1){
  if(s.emissionOnly)return apertures.emissionProgram??=store.intern([[0,0,0,0]]);
  const key=!s.r?s.i*2+Number(dot(n,s.n)<0):-1,planar=!s.r && s.nd===1;
  if(planar && apertures.complete?.has(key))return apertures.complete.get(key);
  const windowDrawing=apertures.windowDrawings?.get(key);
  if(windowDrawing){
    const at=store.intern([windowDrawing]);apertures.complete?.set(key,at);return at;
  }
  const paths=[];let uniform=true;
  const terms=apertures.terms??apertures.paths.map((light,j)=>({light,j}));
  for(const {light:l,j} of terms){
    const field=apertures.region?.(s,n,j,face);let row;
    if(field!==undefined){
      if(field>=0){
        const mask=face&7,k=s.r<0 && face>=0 && (mask===3 || mask===5 || mask===6)?[0,1,2].find(k=>!(mask&(1<<k))):undefined;
        row=[-2-field,k===undefined?-1:-2-k,apertures.pageOrigin?.()/4096 || -1,j];
      }
    }else{
      uniform=false;
      const boundary=apertures.compile(point,n,s.i,j,wo);let air=-1,onward=-1;
      if(boundary>=0){
        const delta=minus(l.c,point),len=Math.hypot(...delta),ray=unit(delta);
        if(l.mirror){
          const hit=dot(l.mirror.n,minus(l.mirror.c,point))/dot(l.mirror.n,ray);
          air=volume(point,ray,hit,false);onward=volume(along(point,ray,hit),reflect(ray,l.mirror.n),len-hit,false);
        }else air=volume(point,ray,len,false);
        row=[boundary,air,onward,j];
      }
    }
    // A dark legacy leaf can contain a lit rounded end. Keep its source
    // term so the field can choose at the actual surface position.
    const override=planar && apertures.roundDrawing?.(s,n,j);
    if(override)row=[-1,-11,store.intern([row??[-1,-1,-1,j],override]),j];
    if(row)paths.push(row);
  }
  const program=store.references(paths);if(uniform && planar)apertures.complete?.set(key,program);
  return program;
}
export function prepareWholeRegionField(geo,bank,layout,displaced,cache={},work={},previous,domains){
  const shapes=cache.shapes??=sceneGeometry(geo,bank);
  if(!cache.regionTransport){
    bindSilhouetteGeometry(shapes,cache.authoredScene);
    cache.receiverWindows=prepareReceiverWindows(shapes,bank,layout,domains,work,cache.authoredScene,previous?.receiverWindows,cache.materialLimit);
    const installed=cache.materialApertures??={charts:new Map(),roots:new Map(),store:expressionStore()};
    const start=performance.now();cache.receiverWindows.publish(installed);
    work.receiverWindowPublishMs=performance.now()-start;
  }
  const field=cache.regionTransport??=prepareRegionTransport(shapes,bank,layout,displaced,work,previous,cache.sheetOrders?.chords,
    sceneSphereApertures(cache.authoredScene));
  field.receiverWindows=cache.receiverWindows;
  field.prepareForwardMaterials=()=>{
    if(field.forwardMaterials)return field.forwardMaterials;
    const start=performance.now(),counts={},store={charts:new Map(),roots:new Map(),store:expressionStore()};
    const windows=prepareReceiverWindows(shapes,bank,layout,domains,counts,cache.authoredScene,
      previous?.forwardMaterials?.windows,cache.materialLimit,true,cache.receiverWindows);
    if(previous?.forwardMaterials?.windows===windows){
      field.forwardMaterials={...previous.forwardMaterials,counts:{...counts,reusedForwardMaterialStore:true},ms:performance.now()-start};
      return field.forwardMaterials;
    }
    const published=windows.publish(store);
    if(!published)return;
    field.forwardMaterials={windows,store,...published,counts,ms:performance.now()-start};
    return field.forwardMaterials;
  };
  field.receiverDrawings=cache.receiverWindows?.publish(cache.materialApertures)?.drawings;
  for(const sphere of field.forwardSpheres.values())sphere.receiverSides=()=>{
    const material=sphere.preparedMaterials??cache.receiverWindows.publish(cache.materialApertures);
    return sphere.materialDirectory(material?.drawings,material?.partialDrawings);
  };
  return field;
}
// Keep the input raster order, including ties on a projected boundary. The
// material store selects the direct light and all shadows on these terminals.
export function wholeShadowRegions(rows,shapes,paths,basis,work,zones,cache){
  const complete=cache.sheetOrders?.materialFaces;
  if(!complete?.size)return shadowEventRegions(rows,shapes,paths,basis,work,zones,cache,true);
  const accepts=terminalFootprints(shapes,basis,complete,work,cache.regionTransport?.receiverDrawings),pending=[],results=new Map();
  for(const [i,r] of rows.entries()){
    if(r.primaryMaterialField || accepts(r)){
      work.worldMaterialShadowReads=(work.worldMaterialShadowReads??0)+1;
      results.set(i,[r]);
    }else pending.push({...r,shadowInput:i});
  }
  if(pending.length)for(const r of shadowEventRegions(pending,shapes,paths,basis,work,zones,cache,true)){
    let list=results.get(r.shadowInput);
    if(!list)results.set(r.shadowInput,list=[]);
    list.push(r);
  }
  return rows.flatMap((r,i)=>results.get(i)??[]);
}
export function wholeCurveRegions(raster,shapes,basis,work,extinction,transport,exterior,complete,prepared){
  if(!complete?.size)return refractedInterfaceRegions(curvedViewRegions(raster,shapes,basis,work,extinction,transport,exterior),shapes,basis,work,extinction,exterior);
  const accepts=terminalFootprints(shapes,basis,complete,work,prepared),pending=[],groups=raster.map((row,i)=>{
    if(accepts(row)){
      work.worldMaterialCurveBypasses=(work.worldMaterialCurveBypasses??0)+1;
      return [{...row,primaryMaterialField:true}];
    }
    pending.push({...row,curveInput:i});return [];
  });
  if(pending.length){
    const curves=curvedViewRegions(pending,shapes,basis,work,extinction,transport,exterior);
    for(const row of refractedInterfaceRegions(curves,shapes,basis,work,extinction,exterior))groups[row.curveInput].push(row);
  }
  return groups.flat();
}
export function installTerminalStacks(sphereIds,shapes,drawings,volume,store,fieldCache,work){
  const stackGeometry=fieldCache.stackGeometry??=new WeakMap(),stacks=new Map();
  if(drawings?.size){
    for(const id of sphereIds){
      const ball=shapes[id];
      const prepared=stackGeometry.get(ball)??terminalSheetStacks(ball,shapes,drawings,work);
      stackGeometry.set(ball,prepared);
      const live=[];
      for(const stack of prepared){
        const materials=stack.members.map((s,j)=>drawings.get(2*s.i+stack.sides[j]));
        if(materials.some(m=>!m))continue;
        const air=volume.stackChord(stack);if(air===undefined)continue;
        const nodes=materials.map((m,j)=>[stack.members[j].i,stack.sides[j],store.intern([m]),0]);
        const at=store.intern([[nodes.length,air,stack.back.i,0],...nodes]);
        live.push({...stack,at});
        work.preparedTerminalStacks=(work.preparedTerminalStacks??0)+1;
      }
      if(live.length)stacks.set(id,live);
    }
  }
  return stacks;
}
export function compileWholeView(geo,bank,layout,displaced,camera,aspect,raster,zones,domains,primary=raster,fieldCache={},residentMaterial=false){
  const start=performance.now(),shapes=fieldCache.shapes??=sceneGeometry(geo,bank),store=expressionStore(),basis=poseBasis(camera,aspect);
  prepareEyeVisibility(shapes,basis.p);
  const work={visibilitySearches:0,visibilityShapeTests:0,shadowClips:0,shadowIntervalClips:0,lightingBlockerSearches:0,lightingBlockerCandidates:0,
    glassPathReconstructions:0,dustPathReconstructions:0,dustBoxTests:0,dustTetrahedronTests:0,mediumIntervalConstructions:0,
    receiverApertureSplits:0,sharedEdgeVertices:0,shadowRegionSplits:0,apertureRegions:0,boundaryEdges:0,pathNodes:0,glassRegions:0,dustRegions:0,unresolvedCycles:0,maxLiveBranches:0};
  const transport=prepareWholeRegionField(geo,bank,layout,displaced,fieldCache,work,undefined,domains);
  store.put(0,0,0,0); // Directory for the four independently rasterized layers.
  const local=apertureCompiler(shapes,bank,layout,store,work,zones,domains,fieldCache),volume=volumeCompiler(shapes,bank,layout,store,work,displaced,fieldCache,true);
  const apertures=materialApertureField(shapes,bank,layout,store,work,zones,domains,fieldCache,local,displaced,residentMaterial?'paged':false);
  const exterior=exteriorDrawings(transport,shapes,store,apertures,
    (...args)=>materialDrawing(apertures,volume,store,...args),work);
  const stacks=installTerminalStacks(transport.spheres.keys(),shapes,apertures.windowDrawings,volume,store,fieldCache,work);
  exterior.stacks=stacks;
  const timings={},mark=performance.now();
  const extinction=new Map();
  for(let i=0;i<layout.mediumCount;i++){
    if(displaced.get(i)?.length)continue;
    const base=bank[4*(layout.mediumBase+i)],sigma=4*(base+2);
    const faces=bank[sigma+3],single=bank[4*base+3];
    const ids=single>=0?[single]:Array.from({length:faces},(_,j)=>bank[4*(bank[4*(base+1)+3]+j)]);
    if(ids.length && ids.every(id=>shapes[id]?.kind===3 && shapes[id].mediumIndex===i))
      extinction.set(i,Math.min(bank[sigma],bank[sigma+1],bank[sigma+2]));
  }
  const pair=transport.pair,pairStart=pair && performance.now();
  const domainsPair=pair && pairRegions(pair,basis,raster,work);
  const pairPreparation=pair && packPair(pair,transport,store,Boolean(domainsPair),basis);
  if(pair)work.pairPreparationMs=performance.now()-pairStart;
  if(domainsPair)raster=domainsPair.fallback;
  const curved=wholeCurveRegions(raster,shapes,basis,work,extinction,transport,exterior,fieldCache.sheetOrders?.materialFaces,transport.receiverDrawings);
  work.curveGlass=work.glassPathReconstructions;
  timings.curves=performance.now()-mark;const dustStart=performance.now();
  const dust=projectedDustRegions(bank,layout,basis,shapes,primary,raster,volume,store,work,curved,fieldCache);
  const dustAt=dustRegionLookup(dust);
  const incidences=donorIncidences(store,bank,work),commonExtinction=donorExtinction(store,work);
  const pages=donorPages(store,volume,work);
  const sphereSection=sphereDonorSections(basis,shapes,volume,store,work,incidences,donorWorkspace(volume,bank,store,work,pages));
  timings.dust=performance.now()-dustStart;const viewStart=performance.now();
  const drawings=new Map(),primaryDrawings=new Map(),rimAt=glazingRims(shapes);
  function trace(uv,guards,poly,donorDomain){
    const nodes=[],ancestors=[],mediumCells=[];
    const initial=unit(plus(along(basis.d,basis.r,uv[0]),times(basis.v,uv[1])));
    let directions;
    function edgePredicate(route,region){
      const ball=shapes[ancestors[0]?.id];
      if(!poly?.length || !ball || ball.r<=0 || ball.kind!==3)return -1;
      const prefix=ball.i+':',pane='/'+region.gate.i+':1';
      const reflection=route===prefix+'0'+pane,through=route===prefix+'1/'+prefix+'1'+pane;
      if(!reflection && !through)return -1;
      directions??=patchDirections(basis,poly);
      return silhouettePredicates(basis.p,initial,directions,ball,through,region.groups,shapes,store,work);
    }
    function visit(p,d,w,owner,layer,route,sample,incidence,orbit){
      if(!sample && !orbit)for(const stack of stacks.get(owner)??[]){
        if(stack.coversRay(p,d,work)){
          work.stackDrawingBindings=(work.stackDrawingBindings??0)+1;
          return {layer:3,row:[stack.back.i,-9,0,stack.at],branch:[-1,-1,0,0],children:[],registers:1,size:1};
        }
      }
      // The incident region is known before resolving a material position.
      // Every terminal in this exterior lies in vacuum. Its finite-end
      // fallback retains the named support selected at this witness.
      const supplied=!sample && !guards?.has(route) && exterior.from(owner,p,d);
      if(supplied){
        const operand=supplied.address(),h=supplied.region.read(p,d,work),body=shapes[h.id];
        const fallback=body?materialDrawing(apertures,volume,store,body,along(p,d,h.t),
          times(h.n,1-2*h.side),times(d,-1),h.face):-1;
        work.exteriorTerminalBindings=(work.exteriorTerminalBindings??0)+1;
        return {layer:3,row:[h.id,h.face,0,-1],branch:[-1,-1,h.side,fallback],
          exterior:operand,predicate:edgePredicate(route,supplied.region),children:[],registers:1,size:1};
      }
      let landing,h=sample?.h;
      if(orbit){
        orbit.advance();landing=orbit.exit();
        h={id:owner,t:incidence.length,face:-4,n:unit(minus(landing[0],shapes[owner].c)),side:1};
      }
      h??=transport.hit(p,d,owner,work)??nearestSurface(shapes,p,d,owner,work);
      let s=shapes[h.id];
      const rim=!sample && rimAt(s,p,d,h.t,owner);
      if(rim){s=rim.pane;h.id=s.i;h.face=-1;h.n=s.n;}
      const site=sample?.uv??uv;
      // All branches of a drawing project to the same film point. A grazing
      // witness has its own point and cannot share the primary cell lookup.
      let cell=-1;
      let air,T;
      const field=dust.field?.(route,s)??sphereSection(route,s,sample?undefined:poly,donorDomain);
      if(field===undefined && layer!==3){
        const index=Math.min(3,layer);
        cell=sample?dustAt[index](site):(mediumCells[index]??=dustAt[index](site));
      }
      if(field!==undefined){
        const page=pages.roots.get(field),arena=page?.store??store,common=page?.common??commonExtinction;
        let at=page?.at??field;
        while(at>=0){
          const single=common(at);
          if(single!==undefined){
            at=-2-single;work.sharedDonorExtinctionReads=(work.sharedDonorExtinctionReads??0)+1;break;
          }
          const a=arena.read(at,0),b=arena.read(at,1),c=arena.read(at,2);
          const mode=arena.read(at,3),k=(mode-2)%16,depth=mode>=18?0:h.t;
          const side=mode===35?meridianOrderSide(arena,a,b,c,p,d,h.t):mode===34?meridianSide(arena,shapes[a],b,p,d,h.t):mode===1?incidences.side(a,b,c,p,d,h.t):mode<2?a*site[0]+b*site[1]+c:
            a*(p[k%4]+depth*d[k%4])+b*(p[k>>2]+depth*d[k>>2])+c;
          at=arena.read(at+1,Number(side>=0));
        }
        air=-2-at;T=(page?.volume??volume).transmitPrepared(air,p,d,h.t);
        air=field>=0?-2-field:air;
      }else if(cell>=0 && store.read(cell,1)===h.id && (!layer || (layer>=4?store.read(cell,3)===layer-4:store.read(cell,2)===owner && store.read(cell,3)<0))){
        air=store.read(cell,0);T=volume.transmitPrepared(air,p,d,h.t);
        work.reusedDustExpressions=(work.reusedDustExpressions??0)+1;
      }else{
        const chord=h.facetEntry===owner && owner>=0 && !rim?
          volume.facetChord(owner,h.id,p,d,h.t,transport.facetField.charts.get(owner)):
          s && s.i===owner && h.face===-4?volume.interior(s,p,d,h.t):undefined;
        air=chord??volume(p,d,h.t,true);T=volume.transmission;
      }
      w=w.map((v,k)=>v*T[k]);
      if(air>=0)work.dustRegions++;
      const face=h.depthOwner===undefined?h.face:-16-store.intern([[h.depthOwner,h.depthFace,0,0]]);
      const node={layer,row:[h.id,face,0,air],branch:[-1,-1,h.side,-1],children:[],registers:1,size:1};
      if(!sample && guards?.has(route)){
        const supplied=exterior.from(owner,p,d);
        if(supplied){node.exterior=supplied.address();node.predicate=edgePredicate(route,supplied.region);}
      }
      if(!s)return node;
      const point=landing?.[0]??along(p,d,h.t),mat=s.mat;
      const outward=!s.r && (s.kind===1 || s.kind===3 || s.kind===4)?unit(h.n):h.n,n=times(outward,1-2*h.side);
      if(rim){
        const opaque=materialDrawing(apertures,volume,store,rim.wall,point,n,times(d,-1));
        const first=Math.min(rim.wall.i,rim.pane.i);
        node.row[1]=-6;node.branch[3]=-2-store.intern([[rim.wall.i,opaque,first,rim.edge]]);
        work.glazingRimDrawings=(work.glazingRimDrawings??0)+1;
      }
      if(s.kind!==1 && s.kind!==3 && s.kind!==4){
        node.branch[3]=materialDrawing(apertures,volume,store,s,point,n,times(d,-1),h.face);
        const guardsHere=!sample && guards?.get(route);
        if(guardsHere){
          const records=[];
          for(const edge of guardsHere){
            if(h.id!==edge.front.h.id && h.id!==edge.back.h.id)continue;
            const pair=[edge.front,edge.back].map(leg=>{
              const n=visit(leg.p,leg.d,w,owner,layer,route,leg);
              return store.intern([n.row,n.branch]);
            });
            records.push(edge.line,[...pair,0,0]);
          }
          if(records.length){
            const base=store.intern([node.row,node.branch]);
            node.row[1]=-7;node.row[3]=store.intern([[records.length/2,base,0,0],...records]);
            work.roundedLimbDrawings=(work.roundedLimbDrawings??0)+records.length/2;
          }
        }
        return node;
      }
      if(!orbit)work.glassPathReconstructions++;
      work.glassRegions++;
      // Only a repeated interface can close a cycle. Test the original
      // rounded coordinates lazily when an ancestor has the same owner.
      for(const prior of ancestors){
        if(prior.id!==h.id)continue;
        let equal=true;
        for(let k=0;k<3 && equal;k++)
          equal=Math.round(point[k]*1e8)===Math.round(prior.p[k]*1e8) &&
            Math.round(d[k]*1e8)===Math.round(prior.d[k]*1e8) &&
            Math.round(w[k]*1e8)===Math.round(prior.w[k]*1e8);
        if(equal){work.unresolvedCycles++;return node;}
      }
      ancestors.push({id:h.id,p:point,d,w});
      const reflected=orbit?.internal()??reflect(d,outward),cos=Math.max(0,Math.min(1,-dot(n,d))),eta=h.side?mat[3]:1/mat[3];
      let wr=w.map((v,k)=>v*mat[k]),wt=[0,0,0],transmitted=d,smallReflection=true;
      let entry,retained;
      if(s.kind!==1){
        const glass=transport.spheres.get(s.i);
        entry=glass && !h.side?glass.incidence(point,d,work,h.n,false):undefined;
        retained=h.face===-4 && (orbit || incidence?.c>.04)?incidence:undefined;
        if(retained)work.sharedSphereExitLaws=(work.sharedSphereExitLaws??0)+1;
        const ratio=s.kind===4?1/mat[3]:eta,sin2=ratio*ratio*(1-cos*cos);
        if(sin2>=1 && !orbit){wr=w;}else{
          const ct=entry?.ct??retained?.c??Math.sqrt(1-sin2);
          let R=entry?.R??retained?.R??fresnel(ratio,cos,ct);
          if(s.kind===4){const T=(1-R)/(1+R);R=1-T;wt=w.map((v,k)=>v*T*mat[k]);}
          else{wt=times(w,eta*eta*(1-R));transmitted=landing?.[1]??entry?.inside??along(times(d,eta),n,eta*cos-ct);}
          wr=times(w,R);smallReflection=s.kind===4?Math.max(...wr)<=Math.max(...wt):R<=1-R;
        }
      }
      const options=[[0,reflected,wr],[1,transmitted,wt]];
      if(!smallReflection)options.reverse();
      for(const [kind,ray,weight] of options){
        if(Math.max(...weight)<1e-5)continue;
        const next=route===null?null:(!route?'':route+'/')+s.i+':'+kind;
        const tag=next===null?undefined:dust.routes.get(next);
        const k=layer===0?1+kind:tag===undefined?3:4+tag;
        const nextOrbit=kind?(entry && transport.meridians.get(s.i)?.(entry,work)):orbit;
        node.children.push({kind,node:visit(point,ray,weight,h.id,k,next,undefined,kind?entry:retained,nextOrbit)});
      }
      ancestors.pop();
      node.size+=node.children.reduce((n,{node:child})=>n+child.size,0);
      node.registers=Math.max(1,...node.children.map(({node:child},i)=>child.registers+Number(i+1<node.children.length)));
      return node;
    }
    const root=visit(basis.p,initial,[1,1,1],-1,0,'');
    work.maxLiveBranches=Math.max(work.maxLiveBranches,root.registers);
    if(root.registers>20)throw Error('The drawing expression requires '+root.registers+' live branches');
    // Retain the field's order of radiance additions. The other branch's register stays live while the first subtree executes.
    function schedule(node,slot){
      node.row[2]=slot+32*node.layer;node.branch[2]+=2*(node.size-1);nodes.push(node);
      for(const [i,child] of node.children.entries()){
        const dest=slot+Number(i+1<node.children.length);node.branch[child.kind]=dest;
        schedule(child.node,dest);
      }
    }
    schedule(root,0);
    work.pathNodes+=nodes.length;
    let dustLayers=0;
    for(const n of nodes)if(n.layer!==3 && (n.row[3]>=-1 || n.row[1]===-7))dustLayers|=1<<Math.min(n.layer,3);
    const primary=shapes[root.row[0]],sheet=nodes.length===1 && primary && !primary.r &&
      primary.nd===1 && root.row[1]===-1 &&
      apertures.complete.get(primary.i*2+root.branch[2])===root.branch[3];
    const packed=[[nodes.length,root.row[0],dustLayers,Number(Boolean(sheet))]];
    for(let j=0;j<nodes.length;j+=4){
      const group=[0,0,0,0];
      for(let k=0;k<4 && j+k<nodes.length;k++){
        const n=nodes[j+k];if(n.exterior!==undefined){
          const fallback=store.intern([n.row,n.branch]);
          group[k]=store.intern([[n.row[0],-8,n.row[2],n.exterior],[fallback,n.predicate??-1,n.branch[2],0]]);
        }else group[k]=store.intern([n.row,n.branch]);
      }
      packed.push(group);
    }
    const drawing=store.intern(packed),owner=root.row[0];
    if(root.size===1 && owner>=0 && root.row[1]===-1 && root.row[3]<-1 &&
      !shapes[owner].contactLinks.length && apertures.complete.has(owner*2+root.branch[2]))
      primaryDrawings.set(owner,drawing);
    return drawing;
  }
  raster=wholeShadowRegions(curved,shapes,apertures.paths,basis,work,zones,fieldCache);
  if(domainsPair)raster.push(...domainsPair.shared.map(r=>({...r,pairShared:true})));
  work.shadowAndDustGlass=work.glassPathReconstructions-work.curveGlass;
  timings.visibility=performance.now()-viewStart;const expressionStart=performance.now();
  const regionKey=r=>r.program;
  const coverage=sheetEdgeCoverage(shapes,basis,store,work);
  const limbs=roundedLimbCoverage(shapes,basis,work);
  const primaryCounts={};
  for(const r of raster){
    if(r.pairShared){
      r.program=store.intern([[0,r.pairSky?pair.sky.i:pair.balls[0].i,0,0]]);
      drawings.set(r.program,r.program);continue;
    }
    const uv=r.poly.reduce((s,p)=>plus(s,p),[0,0]).map(v=>v/r.poly.length);
    let drawing=primaryDrawings.get(r.fixedOwner);
    if(drawing===undefined)drawing=trace(uv,limbs(r),r.poly,r.donorDomain);
    else work.sharedPrimaryDrawings=(work.sharedPrimaryDrawings??0)+1;
    r.program=coverage(r,drawing,trace);
    drawings.set(r.program,r.program);
    const owner=store.read(drawing,1);
    primaryCounts[owner]=(primaryCounts[owner]??0)+1;
  }
  work.regionsByPrimary=primaryCounts;
  work.drawingConstructionGlass=work.glassPathReconstructions-work.curveGlass-work.shadowAndDustGlass;
  timings.expressions=performance.now()-expressionStart;const meshStart=performance.now();
  const emitters=domainsPair?-1:emitterProjection(raster,apertures.paths,shapes,basis,store,work);
  store.data[2]=emitters;
  const mesh=conformingMesh(raster,drawings,regionKey,work);
  const layers=[mesh,...dust],indices=layers.map(layer=>{
    const lookup=new Map();
    for(let i=2;i<layer.length;i+=4){
      const addr=layer[i];if(!lookup.has(addr))lookup.set(addr,lookup.size);layer[i]=lookup.get(addr);
    }
    return [...lookup.keys()];
  });
  const slots=Math.max(...indices.map(a=>a.length));store.data[0]=store.data.length/4;
  for(let i=0;i<Math.max(...indices.slice(0,4).map(a=>a.length));i++)store.put(...indices.slice(0,4).map(a=>a[i]??-1));
  store.data[1]=indices[4].length?store.data.length/4:-1;
  for(let i=0;i<indices[4].length;i+=4)store.put(...[0,1,2,3].map(k=>indices[4][i+k]??-1));
  if(store.data.length/4>=2**24)throw Error('View exceeds exact float32 expression address range');
  timings.mesh=performance.now()-meshStart;
  const segments=materialSegments(fieldCache.materialApertures),last=segments.at(-1);
  const materialBytes=last.offset+last.words.byteLength;
  const pose=pages.pack();
  return {timings,layers,slots,pairPreparation,regionField:transport,regions:raster,material:residentMaterial?segments[0].words:null,materialSegments:segments,pose,
    get words(){
      if(pose.segments.length===1)return pose.segments[0].words;
      const words=new Float32Array(pose.bytes/4);
      for(const s of pose.segments)words.set(s.words,s.offset/4);
      return words;
    },stats:{...work,regionPolygons:raster.length,
    drawingPrograms:drawings.size,fieldMaterialBytes:materialBytes,materialPages:segments.length,expressionBytes:pose.bytes,layerPrograms:indices.map(a=>a.length),dustTriangleBytes:dust.reduce((n,a)=>n+a.byteLength,0),triangleBytes:4*mesh.length,ms:performance.now()-start}};
}

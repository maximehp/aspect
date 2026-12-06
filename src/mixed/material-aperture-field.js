import {materialPage} from './material-pages.js';
import {contourInstructions,contourInstruction} from './contour-instructions.js';
import {partitionReceiver as partition} from './receiver-partition.js';
import {sphericalApertureRegions} from './spherical-aperture-regions.js';
import {sourceExtinctionEdges} from './source-extinction-events.js';
import {convexApertureIncidences} from './convex-aperture-incidences.js';
import {refineSourceRegion} from './source-region-refinement.js';
import {sourceEdgeOrders} from './source-edge-orders.js';
import {orderedInterpolantRegions} from './ordered-interpolant-regions.js';
import {filmBounds,segmentLookup} from './film-segments.js';
import {cylindricalSourceRegions} from './cylindrical-source-regions.js';
import {sourceSheetEvents,shadowOverlapEvents,maskPairEvents} from './shadow-overlap-events.js';
import {enclosedPoint} from './glazed-enclosures.js';
// An opaque plane sees the same finite source at a material point from
// every camera path. Partition that plane at physical edge incidences and
// retain the source expression wherever its numerical contour agrees over
// the region. Unresolved cells prepare their aperture at the requested
// material position. The film never searches for a light or a blocker.
import {along,cross,dot,minus,times,plus,unit,expressionStore} from './region-geometry.js';
import {silhouetteProgramRegions} from './silhouette-program-regions.js';
import {materialPenumbrae} from './material-penumbra.js';
import {receiverShadowEvents} from './projected-shadow-events.js';
import {materialRegionOverlay} from './projected-material-regions.js';
import {volumeCompiler} from './region-volume.js';
import {planarSourceField,materialSourceCandidates} from './material-source-cones.js';
import {apertureCompiler} from './region-apertures.js';

// Material programs use local register indices alongside global expression
// addresses. Copy their reachable immutable operands into the active pose's
// address space. The field can then serve another pose without retaining its
// glass branches, dust layers or projected triangles.
function copyAperture(source,target,copyRegion,compactSelectors=false){
  const memo=new Map();
  const row=at=>[0,1,2,3].map(k=>source.read(at,k));
  function copy(at,type,body){
    const key=at*8+type;
    if(!memo.has(key))memo.set(key,body(row(at)));return memo.get(key);
  }
  const scalar=at=>copy(at,0,r=>target.intern([r]));
  const support=at=>copy(at,1,r=>{
    if([1,3].includes(r[0]))r[2]=scalar(r[2]);
    if([1,3,8,9].includes(r[0]))r[1]=scalar(r[1]);
    return target.intern([r]);
  });
  const list=(at,fn)=>{
    const n=source.read(at,0),out=[];
    for(let i=0;i<n;i++)out.push(fn(row(source.read(at+1+(i>>2),i%4))));
    return target.references(out,source.read(at,1),source.read(at,2));
  };
  const corner=at=>at>=0?support(at):-2-copy(-2-at,7,()=>target.intern(Array.from({length:4},(_,i)=>row(-2-at+i))));
  const point=at=>copy(at,2,r=>target.intern([[support(r[0]),corner(r[1]),corner(r[2]),0]]));
  const ends=at=>copy(at,3,r=>target.intern([[r[0]<0?-1:point(r[0]),r[1]<0?-1:point(r[1]),0,0]]));
  const piece=at=>copy(at,4,()=>{
    const rows=[];
    for(let i=0;i<source.read(at,0);i++){
      const r=row(contourInstruction(source.read,at,i));
      if(r[0]>=0)r[0]=support(r[0]);
      if(r[0]===-2 && r[3]<-1)r[3]=-2-point(-2-r[3]);
      rows.push(r);
    }
    return contourInstructions(target,rows);
  });
  const segment=r=>r[0]===-5?[-5,piece(r[1]),0,r[3]]:r[0]<-2?[r[0],corner(r[1]),corner(r[2]),r[3]?corner(r[3]):0]:
    [r[0]<0?r[0]:support(r[0]),corner(r[1]),corner(r[2]),r[3]<-1?-2-ends(-2-r[3]):r[3]];
  // An ordered silhouette selects a run using the sign of a named
  // interpolant. For a tree with a single lamp, store that lamp on the
  // group entry, one row per decision, and the terminal run in the link.
  // Inspect the operand types before writing anything to the retained arena.
  const lamps=new Map(),oldSelectors=new Map(),packedSelectors=new Map();
  function selectorLamp(at){
    if(lamps.has(at))return lamps.get(at);
    const mode=source.read(at,2),run=source.read(at+1,0);
    let lamp=-2;
    if(mode===-1 && run>=0 && source.read(run,1)===-2 &&
       source.read(at+1,1)===-1 && source.read(at+1,2)===0 && source.read(at+1,3)===0)lamp=-1;
    if(mode===6){
      const id=source.read(at+1,2),left=selectorLamp(source.read(at,0)),right=selectorLamp(source.read(at,1));
      if(id>=0 && (left===-1 || left===id) && (right===-1 || right===id))lamp=id;
    }
    lamps.set(at,lamp);return lamp;
  }
  function selector(at,packed){
    if(packed && at<0)return -2-transfer(-2-at);
    const cache=packed?packedSelectors:oldSelectors;
    if(cache.has(at))return cache.get(at);
    let out;
    if(!packed && source.read(at,2)<0)out=-2-transfer(source.read(at+1,0));
    else{
      const left=selector(source.read(at,0),packed),right=selector(source.read(at,1),packed);
      const operands=packed?at:at+1,lane=packed?2:0;
      const [code,axis]=transfer.predicate(source.read(operands,lane),source.read(operands,lane+1));
      out=target.intern([[left,right,code,axis]]);
    }
    cache.set(at,out);return out;
  }
  const transfer=at=>at<0?-1:copy(at,5,header=>header[1]===-8?
    target.intern(Array.from({length:source.read(at+2,0)+source.read(at+2,1)},(_,k)=>row(at+k))):list(at,r=>{
    if(header[1]===-4){return r[0]<0?r:[r[0],support(r[1]),corner(r[2]),corner(r[3])];}
    if(header[1]===-3){
      r[0]=copy(r[0],6,()=>list(r[0],e=>[support(e[0]),support(e[1]),support(e[2]),1]));
      return r;
    }
    if(header[1]===-1){r[0]=piece(r[0]);return r;}
    if(header[1]===-6){
      if(r[1]===2)r[0]=selector(r[0],true);
      else if(r[1]===1){
        const lamp=compactSelectors?selectorLamp(r[0]):-2;
        if(lamp>=0){r[0]=selector(r[0],false);r[1]=2;r[3]=lamp;}
        else{copyRegion??=copyMaterialPrograms(source,target);r[0]=copyRegion(r[0]);}
      }else r[0]=copy(r[0],6,()=>list(r[0],segment));
      return r;
    }
    return segment(r);
  }));
  transfer.predicate=(at,axis)=>[piece(at),axis<0?axis:support(axis)];
  return transfer;
}

function copyExtinction(from,to){
  const programs=new Map(),profiles=new Map(),cuts=new Map(),faces=new Map();
  const row=at=>[0,1,2,3].map(k=>from.read(at,k));
  function face(at){
    if(at<0)return at;
    if(!faces.has(at)){const f=row(at);faces.set(at,to.intern(f[0]===0?[f,row(at+1)]:[f]));}
    return faces.get(at);
  }
  function cut(at){
    if(at<0)return at;
    if(!cuts.has(at)){
      const words=[row(at)];
      for(let i=0;i<words[0][0];i++){const c=row(at+1+i);words.push([face(c[0]),face(c[1]),0,0]);}
      cuts.set(at,to.intern(words));
    }
    return cuts.get(at);
  }
  return at=>{
    if(at<0)return at;
    if(programs.has(at))return programs.get(at);
    const ex=from.read(at,1);
    if(!profiles.has(ex)){
      const words=[row(ex)];
      for(let i=0;i<words[0][0];i++){
        const s=row(ex+1+i);words.push([s[0],face(s[1]),face(s[2]),cut(s[3])]);
      }
      profiles.set(ex,to.intern(words));
    }
    const addr=to.intern([[0,profiles.get(ex),0,0]]);programs.set(at,addr);return addr;
  };
}

export function copyMaterialPrograms(source,store,compactSelectors=false){
  const transfer=copyAperture(source,store,copy,compactSelectors),extinction=copyExtinction(source,store),nodes=new Map();
  const read=i=>[0,1,2,3].map(k=>source.read(i,k));
  function copy(at){
    if(at<0 || nodes.has(at))return nodes.get(at)??at;
    const info=read(at),body=read(at+1);
    if(info[2]<0){
      body[0]=transfer(body[0]);
      body[1]=body[1]>=0 && source.read(body[1],1)===-8?transfer(body[1]):extinction(body[1]);
    }
    else{
      info[0]=copy(info[0]);info[1]=copy(info[1]);
      if(info[2]===6){[body[0],body[1]]=transfer.predicate(body[0],body[1]);}
      else if(info[2]>=3){body[0]=store.intern(Array.from({length:info[2]===5?3:7},(_,k)=>read(body[0]+k)));}
    }
    const addr=store.intern([info,body]);nodes.set(at,addr);return addr;
  }
  return copy;
}

export function materialApertureField(shapes,bank,layout,store,work,zones,domains,fieldCache,local,displaced,resident=false){
  const installed=fieldCache.materialApertures??={charts:new Map(),roots:new Map(),store:expressionStore()};
  const events=receiverShadowEvents(shapes,local.paths,work,fieldCache);
  const lamps=new Set(local.paths.filter(p=>!p.mirror).map(p=>p.lamp));
  const material=materialRegionOverlay(zones,local.paths,work);
  const copies=new Map();
  const terms=local.paths.map((light,j)=>({light,j})).filter(({light:l})=>
    !l.mirror || !domains?.folded.has(l.lamp.i+'/'+l.mirror.i));
  const complete=new Map(),flatPatches=installed.flatPatches??=new Map();
  let lastPage=0;
  const windows=fieldCache.receiverWindows;
  const published=resident && windows?.publish(installed),drawings=published?.drawings;
  return {...local,pageOrigin:()=>lastPage,terms,complete,windowDrawings:drawings,
    roundDrawing(s,n,j){return published?.roundDrawings?.get((s.i*layout.paths+j)*2+Number(dot(s.n,n)<0));},
    region(s,n,j,face=-1){
    const l=local.paths[j],mask=face&7;
    const cylindrical=s.r<0 && s.nd===1 && !l.mirror && face>=0 && (mask===3 || mask===5 || mask===6);
    const flat=s.r<0 && s.nd===1 && !l.mirror && face>=0 && (mask===1 || mask===2 || mask===4);
    if(!cylindrical && !flat && !planarSourceField(s,l))return;
    let patch;
    if(flat){
      const k=31-Math.clz32(mask),sign=face&(8<<k)?-1:1,axis=s.v[k];
      const normal=times(unit(axis),sign);
      if(dot(n,normal)<1-1e-12)return;
      const name=s.i+'/'+(face&63);
      if(!flatPatches.has(name)){
        // The packed axes reach the shader as float32. Its local plane is
        // dot(axis,p-center)=extent, so map back with the dual frame.
        const a=(k+1)%3,b=(k+2)%3;
        const dual=[0,1,2].map(i=>{
          const v=cross(s.v[(i+1)%3],s.v[(i+2)%3]);return times(v,1/dot(s.v[i],v));
        });
        const c=along(s.c,dual[k],sign*s.half[k]);
        const v=[[-1,-1],[1,-1],[1,1],[-1,1]].map(([u,v])=>along(along(c,dual[a],u*(s.half[a]+s.r)),dual[b],v*(s.half[b]+s.r)));
        flatPatches.set(name,{i:s.i,n:normal,v,c,vertices:v,
          lo:c.map((_,j)=>Math.min(...v.map(p=>p[j]))),hi:c.map((_,j)=>Math.max(...v.map(p=>p[j])))});
      }
      patch=flatPatches.get(name);n=patch.n;
    }
    const side=Number(dot(s.n,n)<0),key=flat?'f/'+s.i+'/'+(face&63)+'/'+j:cylindrical?'c/'+s.i+'/'+(face&63)+'/'+j:(s.i*layout.paths+j)*2+side;
    const window=windows?.terms.get(key);
    const location=window && resident && windows.publish(installed)?.locations.get(window);
    if(window && (!resident || location)){
      lastPage=location?.offset??0;
      work.receiverWindowBindings=(work.receiverWindowBindings??0)+1;
      return resident?location.address:windows.install(store,window);
    }
    if(!installed.roots.has(key)){
      // Source-edge and corner ties are ordered inside this chart. Give
      // every receiver/source pair the same instruction addresses regardless
      // of which hidden or visible material the caller requested first.
      const field={store:expressionStore(),charts:installed.charts};
      let compiler=apertureCompiler(shapes,bank,layout,field.store,work,zones,domains,fieldCache);
      let volume=volumeCompiler(shapes,bank,layout,field.store,work,displaced,fieldCache);
      let witnesses;
      function prepareSilhouettes(piece,world,point,at){
        const original=field.store.read(at+1,0);
        if(original<0 || field.store.read(original,1)!==-6)return at;
        // Adjacent sections share the installed tapes. Alternate silhouettes
        // examined during preparation have no lifetime beyond their section.
        if(!witnesses || witnesses.store.data.byteLength>8*1024*1024){
          const store=expressionStore();
          witnesses={store,compiler:apertureCompiler(shapes,bank,layout,store,work,zones,domains,fieldCache),
            install:copyAperture(store,field.store)};
          work.silhouetteWitnessArenas=(work.silhouetteWitnessArenas??0)+1;
        }
        const scratch=witnesses.store;
        const sample=(p,report)=>{
          const aperture=witnesses.compiler.compile(p,n,s.i,j,undefined,report);
          return scratch.intern([[0,0,-1,0],[aperture,-1,-1,j]]);
        };
        const first=sample(point);
        const root=silhouetteProgramRegions(scratch,piece,world,first,sample,l,work);
        work.peakSilhouetteWitnessBytes=Math.max(work.peakSilhouetteWitnessBytes??0,scratch.data.byteLength);
        if(root===first)return at;
        const start=field.store.data.byteLength;
        const selected=witnesses.install(scratch.read(root+1,0));
        work.retainedContourBytes=(work.retainedContourBytes??0)+field.store.data.byteLength-start;
        return put([0,0,-1,0],[selected,field.store.read(at+1,1),-1,j]);
      }

      const put=(a,b)=>field.store.intern([a,b]);
      let empty=put([0,0,-1,0],[-1,-1,-1,j]);
      const branch=(e,x,y,a,b)=>put([a,b,x,y],[e.u,e.v,e.c,0]);
      function sphereBranch(e,a,b){
        // Eliminate the ray, tangent frame and silhouette vertex
        // from each incidence. In the material coordinate O=C-P
        // the remaining factors are affine forms, squared lengths
        // and square roots. Store coefficients for both chart axes.
        const l=minus(e.q,e.s.c),g=minus(e.q2,e.q);
        const A=e.mode===3?l:cross(l,g),rows=[[...e.s.c,e.s.r],[...A,e.c],[...g,e.t]];
        for(const seed of [[1,0,0],[0,1,0]])
          rows.push([...cross(A,seed),dot(g,seed)],[...cross(g,seed),dot(A,seed)]);
        return put([a,b,e.mode,0],[field.store.intern(rows),0,0,0]);
      }
      function sample(p,normal,topology=false,report=topology?{topology:true}:undefined){
        const aperture=compiler.compile(p,normal,s.i,j,undefined,report);
        work.fieldSourceLeaves=(work.fieldSourceLeaves??0)+1;
        if(aperture<0)return {program:empty,signature:'empty'};
        const d=minus(l.c,p),len=Math.hypot(...d),air=volume(p,times(d,1/len),len,false);
        const program=put([0,0,-1,0],[aperture,air,-1,j]);
        return {program,signature:topology?(report.signature??aperture)+';'+air:undefined};
      }
      let root=empty;
      if(flat){
        const gate=l.gate;
        const sided=gate?Math.sign(dot(gate.n,minus(patch.c,gate.c))):0;
        const blocked=gate && sided && [...patch.v,...l.lamp.v].every(p=>sided*dot(gate.n,minus(p,gate.c))>1e-6);
        if(!blocked && dot(n,minus(l.c,patch.c))+Math.abs(dot(n,l.u))+Math.abs(dot(n,l.v))>0){
          const [candidates]=materialSourceCandidates(shapes,s.i,l,work);
          const possible=candidates.filter(b=>b!==s && b.vertices.some(q=>dot(n,minus(q,patch.c))>=-1e-7));
          const boundaries=[...shadowOverlapEvents(patch,possible,gate,l.lamp,work),...sourceSheetEvents(patch,l.lamp,possible,work),
            ...sourceExtinctionEdges(patch,[l.lamp],shapes,bank,layout,work)];
          const size=Math.hypot(...minus(patch.hi,patch.lo));
          root=partition(patch,boundaries).prepare(work,(sites,poly,world,x,y)=>
            refineSourceRegion(poly,world,p=>sample(p,n,true),sample(sites[0],n,true),(e,a,b)=>branch(e,x,y,a,b),size,work),branch);
        }
        work.roundedFlatSourceCharts=(work.roundedFlatSourceCharts??0)+1;
      }else if(cylindrical){
        root=cylindricalSourceRegions(s,face,l,(p,n)=>sample(p,n,true),branch,work);
      }else{
        const enclosed=!l.gate && domains?.boxes.get(l.lamp.i)?.some(box=>s.v.every(p=>enclosedPoint(box,p,n,s)));
        const reach=Math.abs(dot(n,l.u))+Math.abs(dot(n,l.v));
        if(!enclosed && dot(n,minus(l.c,s.c))+reach>0 && s.v.some(p=>dot(l.n,minus(l.c,p))<0)){
          const through=l.gate && Math.hypot(...minus(l.lamp.v[0],l.c))*Math.hypot(...minus(l.gate.c,s.c))<
            Math.hypot(...minus(l.gate.v[0],l.gate.c))*Math.hypot(...minus(l.c,s.c));
          const chart=through?'transmitted/'+key:l.gate?s.i:'bare/'+key;
          if(!field.charts.has(chart)){
            const boundaries=l.gate?[...events(s),...material.segments(s),...sourceExtinctionEdges(s,lamps,shapes,bank,layout,work)]:[];
            if(through){
              const [candidates]=materialSourceCandidates(shapes,s.i,l,work);
              for(const edge of shadowOverlapEvents(s,candidates,l.gate,l.lamp,work))boundaries.push(edge);
            }else if(!l.gate){
              const [candidates]=materialSourceCandidates(shapes,s.i,l,work);
              const positive=candidates.filter(b=>b.vertices.some(q=>dot(n,minus(q,s.c))>=-1e-7));
              const installed=materialRegionOverlay(zones,local.paths,work,(_s,path)=>path===local.paths[j]);
              boundaries.push(...installed.segments(s),...sourceExtinctionEdges(s,[l.lamp],shapes,bank,layout,work));
              for(const edge of shadowOverlapEvents(s,positive,null,l.lamp,work))boundaries.push(edge);
              for(const edge of sourceSheetEvents(s,l.lamp,positive,work))boundaries.push(edge);
            }
            field.charts.set(chart,partition(s,boundaries));
          }
          const incidences=new Map(),pairIncidences=new Map();
          let orders=sourceEdgeOrders(s,field.store,work,l);
          const penumbrae=through && l.arithmetic.round===Math.fround?
            materialPenumbrae(s,l,materialSourceCandidates(shapes,s.i,l,work)[0],bank,work):null;
          function section(sites,poly,world,x,y){
            const report=through?{topology:true}:l.gate?{sphereContacts:new Map(),maskContacts:new Map(),gateOrders:new Map()}:undefined,initial=sample(sites[0],n,through,report),center=initial.program;
            if(l.gate && !through){
              if(report.fullBlocker!==undefined || !report.partial?.length)return center;
              // An eye-facing hull face can change inside a material cell
              // even when its neighbours on the projected aperture do not.
              // Cut at the actual visibility threshold used by footprint().
              const edges=[],bounds=filmBounds(poly);
              for(const id of report.partial){
                const body=shapes[id];if(body.r>=0)continue;
                if(!incidences.has(id))incidences.set(id,convexApertureIncidences(s,body,l.lamp,l.gate,work,true));
                edges.push(...incidences.get(id)(bounds));
              }
              // Follow the finite edges that meet on an exposed contour.
              // Edges hidden by a third mask supply no such boundary.
              const endpoints=at=>[1,2].map(i=>[0,1,2].map(k=>field.store.read(field.store.read(at,i),k)));
              const contacts=new Map(report.maskContacts);
              // A sheet can cover an entire remote silhouette at the
              // witness and expose its edges elsewhere in the same cell.
              for(const sheet of report.partial.filter(id=>shapes[id].r===0)){
                for(const body of report.partial.filter(id=>shapes[id].r<0)){
                  contacts.set(body+'/'+sheet,{body,sheet});
                }
              }
              for(const [key,contact] of contacts){
                if(!pairIncidences.has(key)){
                  const {body,sheet,hullEdge,sheetEdge}=contact;
                  if(hullEdge!==undefined && contacts.has(body+'/'+sheet))continue;
                  const events=maskPairEvents(s,shapes[body],shapes[sheet],l.gate,l.lamp,work,
                    hullEdge===undefined?null:endpoints(hullEdge),sheetEdge===undefined?null:endpoints(sheetEdge));
                  pairIncidences.set(key,segmentLookup(events.map(ends=>({ends,
                    box:filmBounds(ends.slice(0,2).map(p=>[p[x],p[y]]))}))));
                }
                for(const e of pairIncidences.get(key)(bounds))edges.push(e.ends);
              }
              function curved(sub,points){
                const info=sub===sites?report:{sphereContacts:new Map(),gateOrders:new Map()};
                const first=sub===sites?center:sample(sub[0],n,false,info).program;
                const value=piece=>{
                  const mid=times(piece.reduce(plus,[0,0]),1/piece.length);
                  const at=piece===points?first:sample(world(mid),n).program;
                  return prepareSilhouettes(piece,world,piece===points?sub[0]:world(mid),at);
                };
                if(!info.sphereContacts.size)return info.gateOrders.size?orders(points,info.gateOrders,undefined,value):value(points);
                work.sphereMaskContactCells=(work.sphereMaskContactCells??0)+1;
                return sphericalApertureRegions(points,world,[],[],piece=>{
                  const local=piece===points?info:{gateOrders:new Map()};
                  const initial=piece===points?first:sample(world(times(piece.reduce(plus,[0,0]),1/piece.length)),n,false,local).program;
                  return local.gateOrders.size?orders(piece,local.gateOrders,initial,value):initial;
                },sphereBranch,work,info.sphereContacts);
              }
              if(!edges.length)return curved(sites,poly);
              return partition(s,edges,poly).prepare(work,curved,branch);
            }
            if(penumbrae && center!==empty && !report.partial?.length){
              const possible=penumbrae(poly);
              // A sheet at the receiver has zero occluding area. Other finite
              // sheets and rounded silhouettes keep their physical incidences.
              report.partial=possible.filter(i=>shapes[i].r || Math.abs(dot(s.n,shapes[i].n))!==1 ||
                dot(s.n,minus(shapes[i].c,s.c))!==0);
              if(report.partial.length)work.clearWitnessPenumbrae=(work.clearWitnessPenumbrae??0)+1;
            }
            const balls=(report?.partial??[]).map(id=>shapes[id]).filter(b=>b.r>0);
            if(shapes[report?.fullBlocker]?.r>0)balls.push(shapes[report.fullBlocker]);
            if(balls.length){
              work.sphericalSourceCells=(work.sphericalSourceCells??0)+1;
              const putBranch=(e,a,b)=>branch(e,x,y,a,b);
              return sphericalApertureRegions(poly,world,balls,l.lamp.v,points=>{
                const site=times(points.reduce(plus,[0,0]),1/points.length);
                const first=points===poly?initial:sample(world(site),n,true);
                return refineSourceRegion(points,world,p=>sample(p,n,true),first,putBranch,
                  Math.hypot(...minus(s.hi,s.lo)),work,{depth:6,steps:10});
              },sphereBranch,work);
            }
            if(!report?.partial?.length)return center;
            const bounds=filmBounds(poly),edges=[];
            for(const id of report.partial){
              if(!incidences.has(id))incidences.set(id,convexApertureIncidences(s,shapes[id],l.lamp,l.gate,work));
              edges.push(...incidences.get(id)(bounds));
            }
            // When two finite sheets meet, either silhouette can end at a
            // third edge on the gated source. Even after all individual
            // sheet incidences are split, their clipped intersection can
            // gain a corner in the interior of the receiver section.
            const joined=through && report.partial.some((id,i)=>{
              const a=shapes[id];if(a.r)return false;
              return report.partial.slice(0,i).some(other=>{
                const b=shapes[other];return !b.r && a.v.some(p=>b.v.some(q=>p.every((v,k)=>v===q[k])));
              });
            });
            function finish(sub,points){
              const singleHull=through && report.partial.length===1 && shapes[report.partial[0]].r<0 &&
                l.arithmetic.round===Math.fround;
              const packedOverlap=through && report.partial.length>1 && report.partial.length<=6 && l.arithmetic.round===Math.fround;
              if(!joined && !singleHull && !packedOverlap)return sub===sites?center:sample(sub[0],n).program;
              // Including the interpolant address distinguishes different
              // surviving ancestors with the same cyclic list of supports.
              const witness=p=>{const r=sample(p,n);return {p,program:r.program,signature:r.program};};
              const classify=singleHull || packedOverlap?orderedInterpolantRegions(field.store,l.lamp,p=>{
                const machineEvents=new Map();compiler.compile(p,n,s.i,j,undefined,{machineEvents});return machineEvents;
              },witness,work):undefined;
              function pieceDrawing(piece){
                const mid=piece===points?sub[0]:world(times(piece.reduce(plus,[0,0]),1/piece.length));
                return refineSourceRegion(piece,world,witness,witness(mid),(e,a,b)=>branch(e,x,y,a,b),
                  Math.hypot(...minus(s.hi,s.lo)),work,{depth:5,steps:9,classify});
              }
              if(!singleHull)return pieceDrawing(points);
              const info={interpolantOrders:new Map()};
              compiler.compile(sub[0],n,s.i,j,undefined,info);
              return orders(points,info.interpolantOrders,undefined,pieceDrawing);
            }
            if(!edges.length)return finish(sites,poly);
            return partition(s,edges,poly).prepare(work,finish,branch);
          }
          // Only the chosen contour programs survive their physical
          // receiver section. Unused source witnesses and their temporary
          // clipping histories can be released between sections.
          const retained=expressionStore(),retainedEmpty=retained.intern([[0,0,-1,0],[-1,-1,-1,j]]);
          let retain=copyMaterialPrograms(field.store,retained,true);
          root=field.charts.get(chart).prepare(work,(...args)=>{
            if(field.store.data.byteLength>24*1024*1024){
              field.store=expressionStore();
              compiler=apertureCompiler(shapes,bank,layout,field.store,work,zones,domains,fieldCache);
              volume=volumeCompiler(shapes,bank,layout,field.store,work,displaced,fieldCache);
              empty=put([0,0,-1,0],[-1,-1,-1,j]);witnesses=undefined;
              orders=sourceEdgeOrders(s,field.store,work,l);pairIncidences.clear();
              retain=copyMaterialPrograms(field.store,retained,true);
              work.receiverWitnessArenas=(work.receiverWitnessArenas??0)+1;
            }
            const at=section(...args);
            work.peakReceiverWitnessBytes=Math.max(work.peakReceiverWitnessBytes??0,field.store.data.byteLength);
            return retain(at);
          },(e,x,y,a,b)=>retained.intern([[a,b,x,y],[e.u,e.v,e.c,0]]));
          field.store=retained;empty=retainedEmpty;
        }
      }
      const page=resident==='paged' && root!==empty?materialPage(installed,field.store.data.byteLength):{offset:0,store:installed.store};
      const install=copyMaterialPrograms(field.store,page.store);
      installed.roots.set(key,root===empty?-1:install(root));
      if(page.offset)(installed.pageOrigins??=new Map()).set(key,page.offset);
      work.peakMaterialChartBytes=Math.max(work.peakMaterialChartBytes??0,field.store.data.byteLength);
      work.preparedMaterialSources=(work.preparedMaterialSources??0)+1;
    }
    work.fieldApertureReads=(work.fieldApertureReads??0)+1;
    lastPage=installed.pageOrigins?.get(key)??0;
    const address=installed.roots.get(key);
    if(resident || address<0)return address;
    if(!copies.has(lastPage)){
      const source=lastPage?installed.pages.find(p=>p.offset===lastPage).store:installed.store;
      copies.set(lastPage,copyMaterialPrograms(source,store));
    }
    const copy=copies.get(lastPage);lastPage=0;
    return copy(address);
  }};
}

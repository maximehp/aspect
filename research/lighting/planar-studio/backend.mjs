// Offline one-leg assembly, collective settlement, then a fixed coefficient expression.
// No camera, reference image or surface name enters the compiler.
import {mkdtempSync, mkdirSync, writeFileSync, readFileSync, rmSync} from 'node:fs';
import {spawnSync} from 'node:child_process';
import {tmpdir} from 'node:os';
import {join} from 'node:path';
import {fileURLToPath} from 'node:url';
import {compileIncidence,bindIncidence,obstructed,mutuallyObstructed} from '../../../src/optical-incidence.js';
import {chordBlockers} from '../../../src/optical-reachability.js';
import {enrich,quadraticCurvedCharts} from './enrich.mjs';
import {conformContacts} from './contact-charts.mjs';
import {bindCornerBlends} from './corner-blend.mjs';
import {illuminatedCornerCharts} from './illuminated-corner-charts.mjs';
import {sourceTailCharts} from './source-tail-charts.mjs';
import {prepareDrive} from './drive.mjs';
import {distantSheetTransport} from './distant-sheet-transport.mjs';
import {donorFamilyCharts,facingStripCharts} from './donor-family-charts.mjs';
import {world,buildCharts,indexCharts,position,supply,add,scale} from './charts.mjs';
import {dot,cross,unit} from '../../../src/cpu-geometry.js';

export {bind} from './field.mjs';
import {terms,bind} from './field.mjs';
import {researchWork} from './work-counts.mjs';
function frame(n){const a=unit(cross(Math.abs(n[0])<.8?[1,0,0]:[0,1,0],n));return [a,cross(n,a)];}
function rotation(i,seed){let x=Math.imul(i+seed+1,0x9e3779b1);x^=x>>>16;x=Math.imul(x,0x85ebca6b);return (x>>>0)/4294967296;}
export function flight(w,locate,p,n,owner,count,seed,receive,horizon=false) {
 researchWork.oneLegIntegrations++;
 const [a,b]=frame(n),offset=rotation(seed,7801);
 for(let s=0;s<count;s++){
   const a0=(s+.5)/count,t=horizon?1-a0*a0:a0,phi=2*Math.PI*((s*.6180339887498949+offset)%1),r=Math.sqrt(t);
   const d=add(add(scale(n,Math.sqrt(1-t)),a,r*Math.cos(phi)),b,r*Math.sin(phi));
   const [id,length,f]=w.trace(p,d,owner);
   if(id<0)continue;
   const q=add(p,d,length),m=dot(f.normal,d)<0?f.normal:scale(f.normal,-1);
   const ch=locate(id,q,m);if(ch)receive(id,q,m,ch,horizon?2*a0:1);
 }
}
// A finite elongated donor ends at a fixed coordinate on a parallel chart
// axis. Resolve that end on nearby sheets before forming the coupled matrix.
function donorEndCharts(w,c){
 if(!c.bounds||c.dead||c.axes)return [c];
 const f=w.faces[c.owner],axes=[f.axisU,f.axisV],lengths=axes.map(a=>Math.hypot(...a));
 const edges=[c.bounds.slice(0,2),c.bounds.slice(2)];
 for(const s of w.shapes){
   if(!s.axes)continue;
   const long=s.halfSize.indexOf(Math.max(...s.halfSize)),span=s.halfSize[long];
   if(s.halfSize.some((z,k)=>k!==long&&z===span))continue;
   const axis=axes.findIndex((v,k)=>Math.abs(dot(s.axes[long],v))>=lengths[k]*(1-8*Number.EPSILON));
   if(axis<0)continue;
   const d=s.center.map((v,k)=>v-f.center[k]),h=dot(d,f.normal)*c.sign;
   const normalRadius=s.axes.reduce((r,a,k)=>r+(s.halfSize[k]-s.radius)*Math.abs(dot(a,f.normal)),s.radius);
   if(h+normalRadius<=0)continue;
   const uv=[dot(d,f.dualU),dot(d,f.dualV)],off=1-axis,side=edges[off];
   const gap=Math.hypot(h,Math.max(0,side[0]-uv[off],uv[off]-side[1])*lengths[off]);
   if(gap>=span)continue;
   const e=edges[axis];
   for(const sign of [-1,1]){
     const x=uv[axis]+sign*span/lengths[axis];
     if(x>e[0]&&x<e[1]&&!e.some(v=>Math.abs(x-v)<64*Number.EPSILON))e.push(x);
   }
 }
 if(edges.every(e=>e.length===2))return [c];
 edges.forEach(e=>e.sort((a,b)=>a-b));
 return edges[0].slice(1).flatMap((r,i)=>edges[1].slice(1).map((t,j)=>({...c,bounds:[edges[0][i],r,edges[1][j],t]})));
}
const chartIdentity=c=>JSON.stringify([c.owner,c.sign,c.axes,c.signs,c.bounds,c.localBounds,c.degree,c.dead,c.uvQuad]);
export function gradedCharts(w,o,rowSeeds=null){
 const desc=buildCharts(w,o);
 if(o.finiteDonorEnds && !o.stableDonorEnds)desc.charts=desc.charts.flatMap(c=>donorEndCharts(w,c));
 // Extra subdivisions are dimensionless in each live surface's material coordinates.
 if(o.split>1)desc.charts=desc.charts.flatMap(c=>{
  if(!c.bounds||c.dead)return [c];const [l,r,b,t]=c.bounds;
  const nu=Math.max(1,Math.ceil((r-l)*o.split/2-1e-9)),nv=Math.max(1,Math.ceil((t-b)*o.split/2-1e-9));
  return Array.from({length:nu*nv},(_,k)=>{const i=Math.floor(k/nv),j=k%nv;return {...c,bounds:[l+(r-l)*i/nu,l+(r-l)*(i+1)/nu,b+(t-b)*j/nv,b+(t-b)*(j+1)/nv]};});
 });
 if(o.graded){
   desc.charts=desc.charts.flatMap(c=>{
     if(c.dead)return [c];
     const s=w.shapes[c.owner];
     if(s.axes){
       const lens=c.free.map(k=>s.halfSize[k]-s.radius),unit=Math.max(.2,Math.min(...s.halfSize)*3);
       const nu=Math.min(5,Math.max(1,Math.ceil((lens[0]??0)/unit))),nv=Math.min(5,Math.max(1,Math.ceil((lens[1]??0)/unit)));
       return Array.from({length:nu*nv},(_,k)=>{const i=Math.floor(k/nv),j=k%nv;return {...c,localBounds:[-1+2*i/nu,-1+2*(i+1)/nu,-1+2*j/nv,-1+2*(j+1)/nv]};});
     }
     // Subdivide where the projected point source changes on a shorter length than the chart.
     const f=w.faces[c.owner],d=(o.gradingLightPosition??w.room.lightPosition).map((x,k)=>x-f.center[k]),height=Math.abs(dot(d,f.normal));
     const coords=[dot(d,f.dualU),dot(d,f.dualV)],edges=[c.bounds.slice(0,2),c.bounds.slice(2)];
     for(let k=0;k<2;k++){const size=Math.hypot(...[s.axisU,s.axisV][k]),z=height/size,lo=edges[k][0],hi=edges[k][1];
       if(z>0&&z<(hi-lo)*.6)for(const ratio of [-2,0,2]){const x=coords[k]+ratio*z;if(x>lo+.02*(hi-lo)&&x<hi-.02*(hi-lo))edges[k].push(x);}
       edges[k].sort((a,b)=>a-b);}
     const cells=[];for(let i=1;i<edges[0].length;i++)for(let j=1;j<edges[1].length;j++)
       cells.push({...c,bounds:[edges[0][i-1],edges[0][i],edges[1][j-1],edges[1][j]]});
     return cells;
   });
 }
 // Isolate quadrature rotation from the physical change of chart boundaries.
 // The trial and every new cell are exactly the finite-end construction above.
 if(o.familyLayers)desc.charts=desc.charts.flatMap(donorFamilyCharts(w,o.inwardEnds));
 if(o.matchUnchangedRays&&rowSeeds){
   const base=gradedCharts(w,{...o,matchUnchangedRays:false,finiteDonorEnds:o.familyLayers&&o.finiteDonorEnds,familyLayers:false,stripEnds:false,stripWidths:false,illuminatedCorners:false,sourceTails:false});
   const key=chartIdentity;
   const starts=new Map();let row=0;
   for(const c of base.charts){starts.set(key(c),row);if(!c.dead)row+=(c.degree+1)**2;}
   for(const c of desc.charts){const start=starts.get(key(c));if(start!==undefined)rowSeeds.set(c,start);}
 }
 if(o.stableDonorEnds){
   let baseRow=0;
   desc.charts=desc.charts.flatMap(c=>{
     const cells=donorEndCharts(w,c),original=baseRow;
     if(!c.dead)baseRow+=(c.degree+1)**2;
     for(const cell of cells){
       if(cell===c){rowSeeds?.set(cell,original);continue;}
       // Unchanged receivers retain their original rays. A new child gets a
       // repeatable rotation in material coordinates, independent of row order.
       let hash=2166136261;
       for(const ch of JSON.stringify([cell.owner,cell.sign,cell.bounds]))hash=Math.imul(hash^ch.charCodeAt(0),16777619);
       rowSeeds?.set(cell,(hash>>>0)%0x40000000);
     }
     return cells;
   });
 }
 if(o.stripEnds||o.stripWidths){
   const subdivide=facingStripCharts(w,o.stripEnds,o.stripWidths,desc.charts);
   let offset=0;
   desc.charts=desc.charts.flatMap(c=>{
     const previous=rowSeeds?.get(c)??offset, children=subdivide(c);
     if(!c.dead)offset+=(c.degree+1)**2;
     if(children.length===1)rowSeeds?.set(children[0],previous);
     return children;
   });
 }
 if(o.inwardEnds && o.preserveReceiverRays && rowSeeds){
   const priorSeeds=new WeakMap();
   const previous=gradedCharts(w,{...o,inwardEnds:false,preserveReceiverRays:false,illuminatedCorners:false,sourceTails:false},priorSeeds);
   const identity=chartIdentity;
   let at=0;const starts=new Map();
   for(const c of previous.charts){
     starts.set(identity(c),priorSeeds.get(c)??at);
     if(!c.dead)at+=(c.degree+1)**2;
   }
   for(const c of desc.charts){const seed=starts.get(identity(c));if(seed!==undefined)rowSeeds.set(c,seed);}
 }
 if(o.sourceTails){
   const split=sourceTailCharts(w,o.gradingLightPosition??w.room.lightPosition);
   let at=0;
   desc.charts=desc.charts.flatMap(c=>{
     const seed=rowSeeds?.get(c)??at;
     if(!c.dead)at+=(c.degree+1)**2;
     const cells=split(c);
     if(cells.length===1)rowSeeds?.set(c,seed);
     return cells;
   });
 }
 if(o.illuminatedCorners){
   const overlays=o.illuminatedCorners==='blend'?[]:null;
   const split=illuminatedCornerCharts(w,o.gradingLightPosition??w.room.lightPosition,overlays);
   let at=0;
   desc.charts=desc.charts.flatMap((c,parent)=>{
     const seed=rowSeeds?.get(c)??at,children=split(c,parent);
     if(!c.dead)at+=(c.degree+1)**2;
     if(children.length===1)rowSeeds?.set(c,seed);
     return children;
   });
   if(overlays)desc.charts.push(...overlays);
 }
 return desc;
}
export function compile(room,config={},priorPacket=null,sourceMeasure=null,reuseChartSelection=false){
 return compileSystem(room,config,priorPacket,sourceMeasure,null,reuseChartSelection);
}
// The registered geometry owns its temporary system until its external factor
// has read the files. Ordinary compile always returns a settled field.
export function registerTransport(room,config,registration,priorPacket=null){
 return compileSystem(room,config,priorPacket,null,registration);
}
function compileSystem(room,config,priorPacket,sourceMeasure,registration,reuseChartSelection=false){
 researchWork.compilations++;
 const o={degree:2,solidDegree:1,directions:256,features:true,rims:false,split:1,seed:6031,...config};
 if(!Number.isInteger(o.directions)||o.directions<1||!Number.isInteger(o.degree)||o.degree<0||!Number.isInteger(o.solidDegree)||o.solidDegree<0||!Number.isInteger(o.split)||o.split<1)throw Error('Invalid compiler order');
 const start=performance.now(),w=world(room);
 if((o.sourceMeasure??null)!==(sourceMeasure?.name??null))throw Error('Missing registered source integration rule');
 const rowSeeds=new WeakMap(),desc=gradedCharts(w,o,rowSeeds);
 let enrichment=null;
 if(priorPacket){
   if(JSON.stringify(priorPacket.room)!==JSON.stringify(room))throw Error('Refinement seed describes a different scene');
   if(priorPacket.charts.some(c=>c.cornerParent!==undefined))throw Error('Subdivision of a corner overlay requires re-binding its parent');
   if(o.balancedAudit&&!o.balance)throw Error('Balanced defect probes require a balanced source drive');
   let selected;
   if(reuseChartSelection || registration?.reuseChartSelection){
     if(JSON.stringify(priorPacket.options)!==JSON.stringify(o))throw Error('Retained chart selection used different preparation options');
     selected=priorPacket.charts;
     enrichment={reusedChartSelection:true,sourceRank:priorPacket.coeff.length/3,probeCount:0};
   }else if(o.distantSheetOrder && !priorPacket.options.distantSheetOrder){
     selected=priorPacket.charts;
     enrichment={sourceRank:priorPacket.coeff.length/3,criterion:'same charts with finite distant donor transport'};
   }else if(o.sheetContactBasis && !priorPacket.options.sheetContactBasis){
     const result=conformContacts(w,priorPacket,true);
     const original=new Set(priorPacket.charts);
     const seeds=new Map(desc.charts.map(c=>[chartIdentity(c),rowSeeds.get(c)]));
     selected=result.charts.map(c=>{
       const {receiverSeed,...child}=c;
       return original.has(c)?{...c,receiverSeed:receiverSeed??seeds.get(chartIdentity(c))??c.off}:child;
     });
     enrichment={contactSplits:result.contactSplits,endpointSplits:result.endpointSplits,
       criterion:'finite intersections of authored sheets',sourceRank:priorPacket.coeff.length/3};
   }else if(o.quadraticCurves){
     const result=quadraticCurvedCharts(w,priorPacket,bind(priorPacket),o.quadraticCurves);
     selected=result.charts;
     enrichment={raised:result.raised,eligible:result.eligible,criterion:result.criterion,basePreparationMs:priorPacket.stats?.preparationMs??null};
   }else{
     const old=bind(priorPacket),dirs=o.auditDirections??384;
     const drive=o.balancedAudit?prepareDrive(w,priorPacket,dirs,o.flatPairDrive):null;
     const result=enrich(w,priorPacket,old,flight,o.enrichFraction??.18,dirs,drive);
     selected=result.charts;
     enrichment={splits:result.splits,probeCount:result.probes,criterion:result.criterion,basePreparationMs:priorPacket.stats?.preparationMs??null};
   }
   const seeds=new Map(desc.charts.map(c=>[chartIdentity(c),rowSeeds.get(c)]));
   desc.charts=selected.map((c,i)=>{
     const copy={...c};
     if(o.quadraticCurves && enrichment?.raised!==undefined){
       const old=priorPacket.charts[i];
       copy.receiverSeed=old.receiverSeed??seeds.get(chartIdentity(old))??old.off;
     }
     const seed=copy.receiverSeed??seeds.get(chartIdentity(c));
     if(o.preserveReceiverRays && seed!==undefined)rowSeeds.set(copy,seed);
     return copy;
   });
 }
 let N=0;for(const c of desc.charts){c.off=N;if(!c.dead)N+=(c.degree+1)**2;}
 const countFor=c=>c.axes?o.directions:(o.sheetDirections??o.directions);
 if(o.sheetDirections!==undefined&&(!Number.isSafeInteger(o.sheetDirections)||o.sheetDirections<1||o.hybrid||sourceMeasure))throw Error('Invalid planar registration rule');
 const setupDirections=desc.charts.reduce((z,c)=>c.dead?z:z+(c.degree+1)**2*countFor(c),0);
 registration?.start?.(N,o.directions,setupDirections);
 const locate=indexCharts(w,desc),drives=new Map();
 for(const n of new Set(desc.charts.filter(c=>!c.dead).map(countFor)))
   drives.set(n,sourceMeasure?sourceMeasure.prepare(w,desc,o):o.balance?prepareDrive(w,desc,n,o.flatPairDrive):null);
 if(o.distantSheetOrder && (o.hybrid||o.illuminatedCorners||!Number.isSafeInteger(o.distantSheetOrder)||o.distantSheetOrder<2))throw Error('Unsupported finite-donor registration');
 const distant=o.distantSheetOrder?distantSheetTransport(w,locate,o.distantSheetOrder,o.independentDonor??null):null;
 const setup=performance.now()-start;
 const links=[],near=w.shapes.map(()=>new Set());
 if(o.hybrid){
   const exact=compileIncidence(w.shapes);
   for(let i=0;i<w.faces.length;i++)for(let j=0;j<i;j++){
     const a=w.faces[i],b=w.faces[j],gap=Math.abs(dot(a.normal,b.center.map((x,k)=>x-a.center[k])));
     if(Math.abs(dot(a.normal,b.normal))<1-1e-12||!(gap>1e-10&&gap<.3*Math.min(Math.hypot(...a.axisU),Math.hypot(...a.axisV),Math.hypot(...b.axisU),Math.hypot(...b.axisV))))continue;
     const blockers=chordBlockers(exact,i,j);if(blockers.some(h=>w.shapes[h].axes))continue;
     links.push([i,j,blockers],[j,i,blockers]);near[i].add(j);near[j].add(i);
   }
 }
 const samples={receiver:[],uv:[],side:[],sampled:[]};
 const ptr=[0],columns=[],values=[],rhs=[],rho=[],V=[],starts=[];
 const blend=o.illuminatedCorners==='blend'?bindCornerBlends(desc.charts):null,changedBasis=[];
 let row=0;
 for(const c of desc.charts)if(!c.dead){
   const count=countFor(c),makeDrive=drives.get(count);
   const m=c.degree+1,node=Array.from({length:m},(_,i)=>Math.cos((i+.5)*Math.PI/m));
   for(const u of node)for(const v of node){
     const seed=o.seed+(rowSeeds.get(c)??c.off)+(row-c.off);
     const [p,n]=position(w,c,u,v),acc=new Map(),directRule=makeDrive?.(c.owner,p,n,seed);
     const component=registration?.sourceOwner===undefined?null:{owner:registration.sourceOwner,sum:[0,0,0]};
     const drive=directRule?directRule.area(component):[0,0,0];let localMass=0;
     const finite=distant?.(c.owner,p,n,count,acc);
     registration?.node?.(c.owner,p,n,seed,count);
     flight(w,locate,p,n,c.owner,count,seed,(id,q,n,[g,x,y],weight)=>{
       registration?.hit?.(id,q,n,weight);
       const f=supply(w,id,q,n);
       if(directRule?.adjust){const rgb=directRule.adjust(id,q,n,f);for(let k=0;k<3;k++)drive[k]+=weight*rgb[k];}
       else{const mass=directRule?directRule.angular(id,q,n):1;for(let k=0;k<3;k++)drive[k]+=weight*mass*f[k];
         if(component && id===component.owner)for(let k=0;k<3;k++)component.sum[k]+=weight*mass*f[k];}
       if(finite?.has(id))return;
       if(near[c.owner].has(id)){localMass+=weight;return;}
       const patch=blend?.(g,x,y);
       if(patch){acc.set(patch[0],(acc.get(patch[0])??0)+weight*patch[1]);weight*=1-patch[1];}
       const b=terms(g.degree,x,y);for(let j=0;j<b.length;j++){const h=g.off+j;acc.set(h,(acc.get(h)??0)+weight*b[j]);}
     },o.horizon);
     if(component)registration.donorRow(c.owner,component.sum.map(v=>v/count));
     for(const [h,v] of acc){columns.push(h);values.push(v/count);}
     if(o.hybrid){const f=w.faces[c.owner];samples.receiver.push(c.owner);samples.side.push(c.sign??0);samples.sampled.push(localMass/count);
       const d=p.map((x,k)=>x-w.shapes[c.owner].center[k]);samples.uv.push(f?[dot(d,f.dualU),dot(d,f.dualV)]:[0,0]);}
     ptr.push(columns.length);rhs.push(...drive.map(a=>a/count));rho.push(...w.shapes[c.owner].color);
     const local=terms(c.degree,u,v);
     if(blend){
       const hit=c.cornerParent===undefined?[c,u,v]:locate(c.owner,p,n);
       if(!hit)throw Error('Missing corner receiver');
       const [parent,s,t]=hit,patch=blend(parent,s,t);
       if(patch){
         const entries=new Map(local.map((v,k)=>[c.off+k,-v]));
         terms(parent.degree,s,t).forEach((v,k)=>entries.set(parent.off+k,(entries.get(parent.off+k)??0)+(1-patch[1])*v));
         entries.set(patch[0],(entries.get(patch[0])??0)+patch[1]);
         for(const [column,value] of entries)if(value)changedBasis.push([row,column,value]);
       }else if(c.cornerParent!==undefined)throw Error('Corner receiver outside its continuous support');
     }
     starts.push(c.off);V.push(local);row++;
   }
 }
 const assembled=performance.now(),dir=mkdtempSync(join(tmpdir(),'aspect-operator-'));let coeff,solver,retained=false;
 try{
   const write=(name,Type,x)=>writeFileSync(join(dir,name),Buffer.from(new Type(x).buffer));
   write('ptr',Int32Array,ptr);write('columns',Int32Array,columns);write('values',Float64Array,values);write('rhs',Float64Array,rhs);write('rho',Float64Array,rho);
   writeFileSync(join(dir,'basis.json'),JSON.stringify([starts,V]));
   writeFileSync(join(dir,'limit.json'),JSON.stringify({positive:Boolean(o.positive),...(changedBasis.length && {changedBasis}),charts:desc.charts.filter(c=>!c.dead).map(c=>[c.off,c.degree])}));
   if(o.hybrid)writeFileSync(join(dir,'links.json'),JSON.stringify({...samples,links,shapes:w.shapes,charts:desc.charts,lamp:w.room.lightPosition}));
   if(registration){
     if(o.hybrid)throw Error('Registered hybrid response requires its analytical link factor');
     retained=true;
     return {dir,geometry:w,packet:{...desc,room,options:o},stats:{unknownsPerChannel:N,setupDirections,geometryMs:setup,assemblyMs:assembled-start-setup,...(enrichment&&{enrichment})}};
   }
   const p=spawnSync(process.env.ASPECT_RESEARCH_PYTHON??'python3',[fileURLToPath(new URL('solve.py',import.meta.url)),dir],{encoding:'utf8',env:{...process.env,OPENBLAS_NUM_THREADS:'1',VECLIB_MAXIMUM_THREADS:'1'}});
   if(p.status!==0)throw Error(p.stderr||p.error?.message||'Collective solve failed');
   solver=JSON.parse(p.stdout);researchWork.equilibriumSolves+=solver.directSolvesPerChannel.reduce((a,b)=>a+b,0);const raw=readFileSync(join(dir,'coeff'));coeff=Array.from(new Float64Array(raw.buffer,raw.byteOffset,raw.length/8));
 }finally{if(!retained)rmSync(dir,{recursive:true,force:true});}
 return {...desc,room,coeff,options:o,stats:{enrichment,unknownsPerChannel:N,charts:desc.charts.length,nonzeros:columns.length,coefficientBytes:coeff.length*8,
   preparationMs:performance.now()-start,geometryMs:setup,assemblyMs:assembled-start-setup,setupDirections,jsPeakRSSBytes:process.resourceUsage().maxRSS*1024,solver}};
}

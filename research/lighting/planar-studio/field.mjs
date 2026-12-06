import {readContactIncident} from './contact-incident.mjs';
import {bindSupportIndex} from '../secret-validation/contact-support-index.mjs';
import {bindStrictEdges,strictEdgeRead} from '../secret-validation/footprint-edge-trace.mjs';
import {bernsteinTerms} from './positive-matte.mjs';
import {bindCornerBlends} from './corner-blend.mjs';
import {bindMaterialProfiles} from './wall-study/material-profiles.mjs';
import {bindJointSplines} from './wall-study/joint-spline-field.mjs';
import {bindFreeSurface} from './wall-study/free-surface.mjs';
import {bindSheetConditional} from './wall-study/sheet-conditional.mjs';
import {bindLocalRadiance} from './wall-study/local-radiance.mjs';
import {bindPilotResponse} from './wall-study/pilot-response.mjs';
import {bindScreenResponse} from './wall-study/screen-response.mjs';
import {bindRelativeResponse} from './wall-study/relative-response.mjs';
import {bindDonorSheets} from './wall-study/donor-sheet.mjs';
import {bindSheetBridges} from './wall-study/sheet-bridge.mjs';
import {bindPlaneBounds} from './wall-study/compiled-plane-bound.mjs';
import {bindAbsoluteConic} from './wall-study/absolute-conic.mjs';
import {bindContrastWave} from './wall-study/contrast-wave.mjs';
import {bindPairedConic} from './wall-study/paired-conic.mjs';
import {bindReconnected} from './wall-study/reconnected-field.mjs';
import {bindCurvedSectors} from './wall-study/curved-sectors.mjs';
import {responseAt} from './wall-study/published-response.mjs';
import {bindEndFields} from './wall-study/end-illumination.mjs';
// Prepared continuous radiance and its use as an emitter. This module never imports the compiler.
import {bindSurfaceSpectrum,regularPolynomial} from './wall-study/surface-spectrum.mjs';
import {bindFiberFields} from './wall-study/fiber-material.mjs';
import {bindTraceContinuations} from './wall-study/trace-continuation.mjs';
import {bindPrismFields} from './wall-study/prism-field.mjs';
import {bindMutualStrips} from './wall-study/mutual-strip-field.mjs';
import {bindRadialReturns} from './wall-study/radial-return.mjs';
import {bindFiniteSources} from './wall-study/finite-source.mjs';
import {bindDonorApertures} from './wall-study/donor-aperture.mjs';
import {bindRimAngles} from './wall-study/rim-angle.mjs';
import {bindEdgeAngles} from './wall-study/edge-angle-field.mjs';
import {bindCurvedWedges} from './wall-study/curved-wedge-field.mjs';
import {bindNormalResponses} from './wall-study/normal-response.mjs';
import {bindApertureMoments} from './wall-study/aperture-moments.mjs';
import {bindRibbons} from './wall-study/edge-ribbon.mjs';
import {bindLimbProfiles} from './wall-study/limb-profile.mjs';
import {bindPorts} from './wall-study/ports.mjs';
import {bindConditional} from './wall-study/conditional.mjs';
import {bindCaps} from './wall-study/cap-field.mjs';
import {bindTensors} from './wall-study/tensor.mjs';
import {bindShapes} from './wall-study/aperture-shape.mjs';
import {bindOverlaps} from './wall-study/overlap.mjs';
import {bindMeans} from './normal-study/box-mean.mjs';
import {world,indexCharts,supply,position} from './charts.mjs';
import {dot} from '../../../src/cpu-geometry.js';
import {compileIncidence,bindIncidence,obstructed,mutuallyObstructed} from '../../../src/optical-incidence.js';
export function basis(p,x) {const a=[1];if(p)a.push(x);for(let i=2;i<=p;i++)a.push(2*x*a[i-1]-a[i-2]);return a;}
export function terms(p,u,v){const a=basis(p,u),b=basis(p,v);return a.flatMap(x=>b.map(y=>x*y));}
export function bind(packet){
 const w=world(packet.room),indexed=indexCharts(w,packet),coeff=packet.coeff;
 const support=packet.contactSupport,locate=support?bindSupportIndex(support.index,packet,{w,locate:indexed}):indexed;
 const evaluateTerms=packet.kind==='positive-bernstein-matte'?bernsteinTerms:terms;
 const cornerBlend=packet.options?.illuminatedCorners==='blend'?bindCornerBlends(packet.charts):null;
 const geometry=compileIncidence(w.shapes),lamp=bindIncidence(geometry,w.room.lightPosition);
 const blocked=(id,p)=>obstructed(lamp,p,id);
 const stencil=packet.boxMeans?.length?bindMeans(packet):null;
 const overlaps=bindOverlaps(packet),shapes=bindShapes(packet),tensors=bindTensors(packet),caps=bindCaps(packet),conditional=bindConditional(packet),ports=bindPorts(packet),limb=bindLimbProfiles(packet),ribbons=bindRibbons(packet,w,position),affine=bindApertureMoments(packet),normalResponse=bindNormalResponses(packet),wedges=bindCurvedWedges(packet,w,position),edgeAngle=bindEdgeAngles(packet,w,position),rimAngle=bindRimAngles(packet,w,position),remote=bindDonorApertures(packet,w),finiteSource=bindFiniteSources(packet),radial=bindRadialReturns(packet),strip=bindMutualStrips(packet,w,position),prisms=bindPrismFields(packet,w,position),continued=bindTraceContinuations(packet,w,position),fibers=bindFiberFields(packet,w,position),spectrum=bindSurfaceSpectrum(packet,w,position),ends=bindEndFields(packet,w,position);
 const jointSplines=bindJointSplines(packet),materialProfiles=bindMaterialProfiles(packet);
 const freeSurface=bindFreeSurface(packet),freePolynomial=freeSurface?regularPolynomial(packet):null;
 const sheetConditional=bindSheetConditional(packet,w),localRadiance=bindLocalRadiance(packet),pilotResponse=bindPilotResponse(packet);
 const relativeResponse=bindRelativeResponse(packet),screenResponse=bindScreenResponse(packet,w,position);
 const bridge=bindSheetBridges(packet),donorSheets=bindDonorSheets(packet);
 const reconnected=bindReconnected(packet,w,position);
 const planeBounds=bindPlaneBounds(packet,w,position);
 const absoluteConic=bindAbsoluteConic(packet,w,position);
 const contrastWave=bindContrastWave(packet),dilationWave=packet.dilationWaves?.length?bindContrastWave({contrastWaves:packet.dilationWaves}):null;
 const pairedConic=bindPairedConic(packet,w,position);
 const differentialCone=bindCurvedSectors(packet,w,position);
 const remainder=packet.shadowRemainder?.length?bindMutualStrips({mutualStrips:packet.shadowRemainder},w,position):null;
 const responseOwners=new Set(packet.charts.filter(c=>c.publishedResponse).map(c=>c.owner));
 function finish(c,u,v,rgb,parts){
  let delta,modified;
  if(freeSurface&&freeSurface(c,u,v)!==1){const raw=freePolynomial(c,u,v);modified=freeSurface(c,u,v,raw);for(let k=0;k<3;k++)rgb[k]+=modified[k]-raw[k];}

  if(responseOwners.has(c.owner)){delta=responseAt(parts??[[c,basis(c.degree,u),basis(c.degree,v),1]]);rgb=rgb.map((z,k)=>z-delta[k]);}
  if(spectrum)rgb=spectrum(c,u,v,rgb,delta,modified);if(fibers)rgb=fibers(c,u,v,rgb);if(ends)rgb=ends(c,u,v,rgb);
  if(delta)rgb=rgb.map((z,k)=>z+delta[k]);
  if(remainder){const add=remainder(c,u,v);if(add)for(let k=0;k<3;k++)rgb[k]+=add[k];}
  if(differentialCone){const add=differentialCone(c,u,v);if(add)for(let k=0;k<3;k++)rgb[k]+=add[k];}
  if(pairedConic){const add=pairedConic(c,u,v);if(add)for(let k=0;k<3;k++)rgb[k]+=add[k];}
  if(contrastWave){const add=contrastWave(c,u,v);if(add)for(let k=0;k<3;k++)rgb[k]+=add[k];}
  if(dilationWave){const add=dilationWave(c,u,v);if(add)for(let k=0;k<3;k++)rgb[k]+=add[k];}
  if(absoluteConic)rgb=absoluteConic(c,u,v,rgb);
  if(reconnected)rgb=reconnected(c,u,v,rgb);
  if(bridge)rgb=bridge(c,u,v,rgb);
  if(donorSheets)rgb=donorSheets(c,u,v,rgb);
  if(planeBounds)rgb=planeBounds(c,u,v,rgb);
  if(relativeResponse){const gain=relativeResponse(c,u,v);if(gain!==1)rgb=rgb.map(z=>z*gain);}
  if(pilotResponse){const gain=pilotResponse(c,u,v);if(gain!==1)rgb=rgb.map(z=>z*gain);}
  if(localRadiance)rgb=localRadiance(c,u,v,rgb);
  if(sheetConditional)rgb=sheetConditional(c,u,v,rgb);
  if(screenResponse)rgb=screenResponse(c,u,v,rgb);
  if(jointSplines)rgb=jointSplines(c,u,v,rgb);
  return materialProfiles?materialProfiles(c,u,v,rgb):rgb;
 }
 function reflected(hit){
   if(!hit)return [0,0,0];
   const [c,u,v]=hit,parts=overlaps?.(c,u,v)??stencil?.(c,u,v),rgb=shapes?shapes(c,u,v,parts):[0,0,0];
   if(continued){const add=continued(c,u,v);if(add)for(let k=0;k<3;k++)rgb[k]+=add[k];}
  if(prisms){const add=prisms(c,u,v);if(add)for(let k=0;k<3;k++)rgb[k]+=add[k];}
  if(strip){const add=strip(c,u,v);if(add)for(let k=0;k<3;k++)rgb[k]+=add[k];}
  if(radial){const add=radial(c,u,v);if(add)for(let k=0;k<3;k++)rgb[k]+=add[k];}
   if(finiteSource&&!c.axes){const add=finiteSource(c.owner,c.sign,position(w,c,u,v)[0]);if(add)for(let k=0;k<3;k++)rgb[k]+=add[k];}
   if(remote){const add=remote(c,u,v,parts);if(add)for(let k=0;k<3;k++)rgb[k]+=add[k];}
   if(rimAngle&&c.rimAngleId!=null){const add=rimAngle(c,u,v);if(add)for(let k=0;k<3;k++)rgb[k]+=add[k];}
   if(edgeAngle){const add=edgeAngle(c,u,v);if(add)for(let k=0;k<3;k++)rgb[k]+=add[k];}
   if(wedges){const add=wedges(c,u,v);if(add)for(let k=0;k<3;k++)rgb[k]+=add[k];}
   if(normalResponse&&c.normalResponseId!=null){const add=normalResponse(c,u,v);for(let k=0;k<3;k++)rgb[k]+=add[k];}
   if(affine){const add=affine(c,u,v,parts);if(add)for(let k=0;k<3;k++)rgb[k]+=add[k];}
   if(ribbons){const add=ribbons(c,u,v);if(add)for(let k=0;k<3;k++)rgb[k]+=add[k];}
   if(limb){const add=limb(c,u,v);if(add)for(let k=0;k<3;k++)rgb[k]+=add[k];}
   if(ports){const add=ports(c,u,v,parts);if(add)for(let k=0;k<3;k++)rgb[k]+=add[k];}
   if(conditional){const add=conditional(c,u,v);if(add)for(let k=0;k<3;k++)rgb[k]+=add[k];}
   if(caps){const v0=caps(c,u,v,parts);if(v0)for(let k=0;k<3;k++)rgb[k]+=v0[k];}
   if(tensors){const v0=tensors(c,u,v);if(v0)for(let k=0;k<3;k++)rgb[k]+=v0[k];}
   if(parts){for(const [g,U,V,weight] of parts){let t=3*g.off;for(const x of U)for(const y of V){const q=weight*x*y;for(let k=0;k<3;k++)rgb[k]+=q*coeff[t++];}}return finish(c,u,v,rgb,parts);}
   const b=evaluateTerms(c.degree,u,v);
   for(let j=0;j<b.length;j++)for(let k=0;k<3;k++)rgb[k]+=b[j]*coeff[3*(c.off+j)+k];
   const corner=cornerBlend?.(c,u,v);
   if(corner)for(let k=0;k<3;k++)rgb[k]=(1-corner[1])*rgb[k]+corner[1]*coeff[3*corner[0]+k];
   return finish(c,u,v,rgb);
 }
 const bulk=(i,p,n)=>reflected(locate(i,p,n));
 const edge=support?.edges.length?bindStrictEdges(w,support.edges):null;
 const boundary=edge?strictEdgeRead(edge,w,bulk,(i,p,n)=>{
   const v=bulk(i,p,n);return supply(w,i,p,n,blocked).map((x,k)=>x+v[k]);
 },null,support.polynomial):bulk;
 const incident=new Map((packet.incident??[]).map(l=>[2*l.owner+Number(l.sign<0),l]));
 const incidentAt=(i,p,n)=>{
   const face=w.faces[i],law=face&&incident.get(2*i+Number(dot(n,face.normal)<0));
   return law&&readContactIncident(law,p,n);
 };
 const indirect=incident.size?(i,p,n)=>{
   const v=incidentAt(i,p,n);
   return v?v.value.map((z,k)=>Math.max(0,z)*w.shapes[i].color[k]):boundary(i,p,n);
 }:boundary;
 function value(i,p,n){const ch=locate(i,p,n);if(!ch&&(!incident.size||!incidentAt(i,p,n)))return [0,0,0];const a=supply(w,i,p,n,blocked),b=edge?indirect(i,p,n):reflected(ch);return a.map((v,k)=>v+b[k]);}
 function density(receiver,source){
   const {owner:i,p,n}=receiver,{owner:j,p:q,n:m}=source,d=q.map((x,k)=>x-p[k]),r=dot(d,d);
   const h=dot(n,d),g=-dot(m,d);
   if(i===j||h<=0||g<=0||mutuallyObstructed(geometry,i,p,j,q))return [0,0,0];
   const L=value(j,q,m);return L.map((v,k)=>v*w.shapes[i].color[k]*h*g/(Math.PI*r*r));
 }
 return {w,indirect,value,density,locate,reflected};
}

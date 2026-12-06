// Integrate quantized levels of the *physical donor supply* by finite unions
// of analytic contours. All levels use one common origin and height per donor
// plane, so a mathematical subdivision cannot move a contour.
import {dot,sub,unit,cross} from '../../../../src/cpu-geometry.js';
import {screenFrame} from './screened-donor.mjs';
import {visiblePlanarDomains} from './planar-partition.mjs';
import {squaredRange} from './native-planar-flight.mjs';
import {projectedOpening,planeProjection} from './projected-shadow.mjs';
import {sphereCells} from './crossing-sphere-shadow.mjs';
import {conicFlux} from './conic-flux-primitive.mjs';
import {fusedSupply,poleLaw} from './fused-planar-source.mjs';
import {nestedAperture} from './nested-aperture.mjs';
import {pack,classify} from './projected-lamp-supply.mjs';
const add=(a,b)=>a.map((x,k)=>x+b[k]),zero=[0,0,0];
function levelDisk(s,c,projection){
 const v=s.nl,beta=c**(1/3),u=s.u,w=cross(v,u);
 return {projection,axis:v,alpha:Math.acos(beta),containsLocal:d=>dot(d,v)>=beta,
  arcs:[{v,a:u,b:w,c:beta,s:Math.sqrt((1-beta)*(1+beta)),l:0,r:2*Math.PI}]};
}
export function prepareSourceLevels(room,geometry,{nested=true,algebraic=false,splitSpheres=false,anchor=false,fusedClear=false,only,leg='both'}={}){
 const L=room.lightPosition,faces=geometry.faces,frames=faces.map(screenFrame),lamps=pack(room,L,-1,faces.length);
 const supplies=faces.map((f,i)=>{
  if(only!==undefined&&i!==only)return null;
  const gap=dot(sub(L,f.center),f.normal),h=Math.abs(gap);if(!h||!room.lampRGB.some(x=>x>0))return null;
  const nl=f.normal.map(x=>-Math.sign(gap)*x),lit=visiblePlanarDomains(frames,L,nl)(i).map(P=>P.map(q=>add(q,L)));
  return {f,h,nl,lit,u:unit(f.axisU),lamp:leg==='clear'?[[],[]]:classify(lamps,f,L)};
 });
 return (p,n,id,donor,subdivisions,measure)=>{
  const s=supplies[donor],zeroes=subdivisions.map(()=>[0,0]);
  if(!s||id===donor||dot(sub(p,s.f.center),s.nl)>=0)return zeroes;
  const hp=dot(sub(s.f.center,p),s.f.normal),foot=p.map((v,k)=>v+hp*s.f.normal[k]),physicalAnchor=(s.h/Math.hypot(...sub(foot,L)))**3;
  const proj=planeProjection(s.f,L,p),eye=leg==='both'?classify(pack(room,p,id,faces.length),s.f,p):[[],[]];
  const first=[...eye[0],...s.lamp[0].map(a=>({...a,projection:proj}))],extra=[...eye[1],...s.lamp[1].map(a=>({...a,projection:proj}))];
  const result=zeroes,lp=sub(L,p),partials=[...eye[1].map(mask=>({eye:p,mask})),...s.lamp[1].map(mask=>({eye:L,mask:{...mask,projection:proj}}))];
  const seen=visiblePlanarDomains(frames,p,n,id)(donor,s.lit.map(P=>P.map(q=>sub(q,p))));
  for(const poly of seen){
   const cells=splitSpheres?sphereCells(poly,first,partials,s.f,p):{pieces:[{P:poly,first}],rest:extra};
   for(const {P,first:active}of cells.pieces){
   const masks=cells.rest.length?[[...active,...cells.rest],active]:[active];
   const Q=P.map(z=>sub(z,lp)),[lo,hi]=squaredRange(Q,zero,s.f.normal),max=Math.min(1,(s.h/Math.sqrt(lo))**3),min=Math.min(max,(s.h/Math.sqrt(hi))**3);
   if(!(max>0&&min>0))continue;
   for(const [m,mask]of masks.entries()){
    const domain=nested?nestedAperture(P,n,mask,algebraic?conicFlux:undefined):null,full=domain?.full??projectedOpening(P,n,mask).mass;if(full<2e-15)continue;
   if(measure){measure[m]+=full;if(masks.length===1)measure[1]+=full;}
    if(fusedClear&&domain?.clear){
    const eyeRange=squaredRange(P,zero,s.f.normal),law=poleLaw(eyeRange[0]/hi,eyeRange[1]/lo,1,14);
    const v=fusedSupply(P.map(z=>add(z,p)),s.f,p,n,L,law);
    for(const entry of result){entry[m]+=v;if(masks.length===1)entry[1]+=v;}
    continue;
   }
   const memo=new Map();
    function cap(c){
     if(!memo.has(c)){
      const disk=levelDisk(s,c,proj);
      memo.set(c,domain?domain.cap(disk):Math.min(full,Math.max(0,full-projectedOpening(P,n,[...mask,disk]).mass)));
     }return memo.get(c);
    }
    for(const [j,N]of subdivisions.entries()){
     const q=2**(-1/N),origin=anchor?physicalAnchor/Math.sqrt(q):1;
     const far=Math.floor(-N*Math.log2(min/origin)),near=Math.floor(-N*Math.log2(max/origin));
     let value=origin*2**(-(far+.5)/N)*full;
     for(let k=near+1;k<=far;k++){const c=origin*2**(-k/N);if(c<1)value+=(1-q)/Math.sqrt(q)*c*cap(c);}
     result[j][m]+=value/(s.h*s.h);if(masks.length===1)result[j][1]+=value/(s.h*s.h);
    }
   }
  }
  }
  return result;
 };
}

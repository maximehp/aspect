// A single material integration weighs both legs on their *common* aperture.
// Gaussian integration is only over the auxiliary Feynman parameter. The frozen
// expression uses a fixed number of precomputed poles and analytic edge terms.
import {readFileSync} from 'node:fs';
import {dot,sub} from '../../../../src/cpu-geometry.js';
import {fusedSupply} from './fused-planar-source.mjs';
import {portalParts} from './portal-shadow-modes.mjs';
import {distanceRatio} from './distance-ratio.mjs';
import {coneArea} from './spherical-triangle-area.mjs';
import {moments} from './screened-donor.mjs';
import {quadraticEmission} from './planar-gradient.mjs';
const table=JSON.parse(readFileSync(new URL('positive-jacobi-poles.json',import.meta.url)));
export function gaussianPoles(low,high,count){
 if(!(0<low&&high>=low&&table[count]))throw RangeError('Unsupported ratio or order');
 const sigma=Math.exp((Math.log(low)+Math.log(high))/2);
 return {poles:table[count].map(([t,weight])=>{
   const a=t/sigma,b=1-t,d=a+b;return {u:a/d,v:b/d,w:weight/(sigma*sigma*d**3.5)};
 })};
}
export function jointPortalWeights(s,p){
 const mu=[0,0,0,0,0],n=s.normal,D=s.donor,L=s.lamp,light=sub(L,p);
 portalParts(s,p,P=>{
   const A=moments(P,n,true);
   if(!(A[0]>1e-15))return;
   mu[0]+=A[0];mu[3]+=dot(A.slice(1),D.normal);mu[4]+=dot(A.slice(1),n);
   if(s.emitter){
     const rgb=quadraticEmission([P],D,p,n,s.emission);mu[1]+=rgb[0]-rgb[2];mu[2]+=(rgb[0]+rgb[1]+rgb[2])/3;
   }else{
     mu[1]+=coneArea(P.map(q=>sub(q,light)))/(2*Math.PI);
     const [lo,hi]=distanceRatio(P,light,D.normal);if(!(lo>0&&hi>=lo))return;
     const law=gaussianPoles(lo,hi,s.order??8);
     mu[2]+=fusedSupply(P.map(q=>q.map((v,k)=>v+p[k])),D,p,n,L,law);
   }
 });return mu;
}


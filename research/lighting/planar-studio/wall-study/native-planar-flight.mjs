// Finite first-return terms supplied by the authored planar emitters and by
// direct point-light illumination on native sheets. A bounding box of a true
// fillet is used only to enclose the source and receiver visibility integrals.
import {cross,dot,unit,sub} from '../../../../src/cpu-geometry.js';
import {screenFrame,clip} from './screened-donor.mjs';
import {visiblePlanarDomains} from './planar-partition.mjs';
import {quadraticPolygon,quadraticEmission} from './planar-gradient.mjs';
const add=(a,b)=>a.map((x,i)=>x+b[i]);
function boxFaces(s,how){
 const half=how==='outer'?s.halfSize:s.halfSize.map(x=>x-(1-1/Math.sqrt(3))*s.radius);
 const faces=[];
 for(let i=0;i<3;i++)for(const sign of [-1,1]){
  const j=(i+1)%3,k=(i+2)%3,center=s.center.map((x,k)=>x+sign*half[i]*s.axes[i][k]);
  faces.push(screenFrame({center,normal:s.axes[i],axisU:s.axes[j].map(x=>half[j]*x),axisV:s.axes[k].map(x=>half[k]*x)}));
 }return faces;
}
export function squaredRange(poly,L,m){
 const q=poly.map(p=>sub(p,L)),h=dot(q[0],m),sgn=[];
 let low=Infinity,high=0;
 for(const [i,a]of q.entries()){
  const b=q[(i+1)%q.length],e=sub(b,a),len=dot(e,e),t=len?Math.max(0,Math.min(1,-dot(a,e)/len)):0,closest=a.map((x,k)=>x+t*e[k]);
  low=Math.min(low,dot(closest,closest));high=Math.max(high,dot(a,a));sgn.push(dot(cross(a,b),m));
 }
 if(sgn.every(x=>x>=0)||sgn.every(x=>x<=0))low=h*h;
 return [low,high];
}
export function distanceBounds(poly,f,U,V,n,source){
 const mu=quadraticPolygon(poly,n,f.normal,U),mass=mu[0];
 if(mass<1e-16)return [0,0];
 const [lo,hi]=squaredRange(poly,source,f.normal),z=dot(poly[0],f.normal)-dot(source,f.normal),u=dot(source,U),v=dot(source,V);
 const mean=Math.max(lo,Math.min(hi,z*z+u*u+v*v+(mu[3]+mu[5]-2*u*mu[1]-2*v*mu[2])/mass));
 const lower=mass/mean**1.5,upper=hi-lo>Math.max(1e-14,4e-14*hi)?mass*((hi-mean)/lo**1.5+(mean-lo)/hi**1.5)/(hi-lo):lower;
 return [lower,Math.max(lower,upper)];
}
export function splitSource(poly,f,light,ratio,budget=10){
 if(poly.length<3)return [];
 const [lo,hi]=squaredRange(poly,light,f.normal);
 if(!budget||hi<=ratio*lo)return [poly];
 const U=unit(f.axisU),V=cross(f.normal,U);
 const candidates=[U,V].map(axis=>{const pts=poly.map(p=>dot(p,axis)),l=Math.min(...pts),r=Math.max(...pts);return {axis,mid:(l+r)/2,length:r-l};});
 const {axis,mid}=candidates.sort((a,b)=>b.length-a.length)[0];
 return [clip(poly,axis,mid),clip(poly,axis.map(x=>-x),-mid)].flatMap(p=>splitSource(p,f,light,ratio,budget-1));
}
export function preparePlanarSupply(room,geometry,how='outer',ratio=1.35){
 const faces=geometry.faces,light=room.lightPosition,frames=faces.map((f,owner)=>({...screenFrame(f),owner}));
 if(how!=='planar')for(const [j,box]of room.roundedBoxes.entries())frames.push(...boxFaces(box,how).map(f=>({...f,owner:faces.length+j})));
 const donors=faces.map((f,i)=>{
  const h=dot(sub(light,f.center),f.normal),sign=Math.sign(h),U=unit(f.axisU);
  let lit=[];
  if(h&&room.lampRGB.some(x=>x>0)&&f.color.some(x=>x>0)){
   const atLamp=visiblePlanarDomains(frames,light,f.normal.map(x=>-sign*x));
   lit=atLamp(i).flatMap(poly=>splitSource(poly.map(p=>add(p,light)),f,light,ratio));
  }
  return {i,f,h,U,V:cross(f.normal,U),lit};
 });
 return {cells:donors.map(z=>z.lit.length),at(p,n,skip){
  const visible=visiblePlanarDomains(frames,p,n,skip),relativeLight=sub(light,p),out=[];
  for(const {i,f,h,U,V,lit} of donors){
   if(i===skip||Math.abs(dot(sub(p,f.center),f.normal))<2e-13)continue;
   const e=f.emission?.length?quadraticEmission(visible(i),f,p,n,f.emission):[0,0,0];
   let l=0,r=0;
   if(lit.length&&h*dot(sub(p,f.center),f.normal)>0){
    for(const q of visible(i,lit.map(poly=>poly.map(a=>sub(a,p))))){
     const [a,b]=distanceBounds(q,f,U,V,n,relativeLight);l+=a;r+=b;
    }
   }
   out.push({i,emission:e,low:e.map((v,k)=>v+f.color[k]*room.lampRGB[k]*Math.abs(h)*l),high:e.map((v,k)=>v+f.color[k]*room.lampRGB[k]*Math.abs(h)*r)});
  }return out;
 }};
}

// The SAME two-leg unobstructed set is measured in receiving and illuminating
// cosine coordinates. Source distance and receiver geometry bound its flux.
import {weightedLamp} from './weighted-projective-flux.mjs';
import {dot,cross,unit,sub} from '../../../../src/cpu-geometry.js';
import {screenFrame,moments} from './screened-donor.mjs';import {visiblePlanarDomains} from './planar-partition.mjs';import {squaredRange,distanceBounds,splitSource} from './native-planar-flight.mjs';import {projectedOpening,nativeShadow,planeProjection,atEye} from './projected-shadow.mjs';
const add=(a,b)=>a.map((x,k)=>x+b[k]),neg=a=>a.map(x=>-x),zero=[0,0,0];
export function classify(solids,f,p){
 const h=dot(sub(f.center,p),f.normal),sg=Math.sign(h),F=[],P=[];
 for(const g of solids){
  const s=g.shape,m=sg*dot(sub(s.center,p),f.normal),w=s.radius+s.axes.reduce((v,a,j)=>v+Math.abs(dot(a,f.normal))*(s.halfSize[j]-s.radius),0);
  if(m+w<=0||m-w>=Math.abs(h))continue;(m+w<=Math.abs(h)?F:P).push(g);
 }return [F,P];
}
export const pack=(room,p,skip,count)=>room.roundedBoxes.flatMap((shape,j)=>j+count===skip?[]:[{shape,...nativeShadow(shape,p)}]);
function interval(mass,full,low,high,clear){
 const l=Math.max(0,mass[0]),u=Math.min(full,mass[1]);return [Math.max(0,l*low,clear[0]-(full-l)*high),Math.min(u*high,clear[1]-(full-u)*low,clear[1])];
}
function actualMass(poly,n,[front,partial],weighted=[]){
 const evalSet=shadows=>{const value=weighted.map(()=>0),geom=projectedOpening(poly,n,shadows,weighted.length?(P,l,r,sign)=>{for(let j=0;j<weighted.length;j++)value[j]+=sign*weighted[j](P,l,r);}:null);return {geom,value};};
 const hi=evalSet(front),lo=partial.length?evalSet([...front,...partial]):hi;
 return Object.assign([Math.max(0,lo.geom.mass-lo.geom.error),hi.geom.mass+hi.geom.error],{weighted:weighted.map((_,j)=>[lo.value[j],hi.value[j]])});
}
export function prepareProjectedLamp(room,geo,{ratio=1.8,orders=[]}={}){
 const faces=geo.faces,frames=faces.map(screenFrame),L=room.lightPosition,lamps=pack(room,L,-1,faces.length),D=faces.map((f,i)=>{
  const h=dot(sub(L,f.center),f.normal),nl=f.normal.map(x=>-Math.sign(h)*x);if(!h||!room.lampRGB.some(x=>x>0))return null;
  const lit=visiblePlanarDomains(frames,L,nl)(i).flatMap(q=>splitSource(q.map(x=>add(x,L)),f,L,ratio));
  return {f,i,h,nl,lit,lamp:classify(lamps,f,L),u:unit(f.axisU),v:cross(f.normal,unit(f.axisU))};
 });
 return (p,n,id,only)=>{
  const eye=pack(room,p,id,faces.length),view=visiblePlanarDomains(frames,p,n,id),source=sub(L,p),rows=[];
  for(const s of D){
   if(!s||s.i===id||only!==undefined&&only!==s.i)continue;const {f,i,h,nl,u,v,lit,lamp}=s,hx=dot(sub(p,f.center),f.normal);if(h*hx<=0||Math.abs(hx)<4e-13)continue;
   const pe=planeProjection(f,L,p),pl=planeProjection(f,p,L),eyeShape=classify(eye,f,p),receiving=lamp.map((a,j)=>[...eyeShape[j],...a.map(x=>({...x,projection:pe}))]),illuminating=eyeShape.map((a,j)=>[...lamp[j],...a.map(x=>({...x,projection:pl}))]),lo=[0,0],hi=[0,0];let pieces=0,reversal=0,mid=0;const weighted=orders.map(order=>weightedLamp(f,p,n,L,order)),flux=orders.map(()=>[0,0]);
   for(const P of view(i,lit.map(Q=>Q.map(x=>sub(x,p))))){
    const Q=P.map(x=>sub(x,source)),F=moments(P,n,false)[0],FL=moments(Q,nl,false)[0];if(Math.min(F,FL)<2e-15)continue;
    const sourceD=squaredRange(Q,zero,f.normal),eyeD=squaredRange(P,zero,f.normal),cos=P.map(q=>Math.max(0,dot(q,n))),clear=distanceBounds(P,f,u,v,n,source).map(x=>Math.abs(h)*x);
    const a=actualMass(P,n,receiving,weighted),b=actualMass(Q,nl,illuminating);
    const R=interval(a,F,Math.abs(h)/sourceD[1]**1.5,Math.abs(h)/sourceD[0]**1.5,clear);
    const extra=Math.abs(hx/h);
    const S=interval(b,FL,extra*Math.sqrt(sourceD[0])*Math.min(...cos)/eyeD[1]**2,extra*Math.sqrt(sourceD[1])*Math.max(...cos)/eyeD[0]**2,clear);
    for(let j=0;j<orders.length;j++){flux[j][0]+=a.weighted[j][0];flux[j][1]+=a.weighted[j][1];}
    const lower=Math.max(R[0],S[0]),upper=Math.min(R[1],S[1]);reversal=Math.max(reversal,lower-upper);lo[0]+=lower;hi[0]+=upper;pieces++;
    // The full-polygon mean is a control for nearly completely visible cells.
    mid+=Math.max(lower,Math.min(upper,clear[0]*.5*(a[0]+a[1])/F));
   }
   rows.push({i,pieces,reversal,weighted:flux.map(v=>v.map(x=>f.color.map((c,k)=>c*room.lampRGB[k]*x))),lo:f.color.map((v,k)=>v*room.lampRGB[k]*lo[0]),hi:f.color.map((v,k)=>v*room.lampRGB[k]*hi[0]),mid:f.color.map((v,k)=>v*room.lampRGB[k]*mid)});
  }return rows;
 };
}

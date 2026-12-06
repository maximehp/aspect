// Conditional illumination from a real finite donor. The lamp-only loss and
// additional receiver-leg loss partition the shadow, including overlapping
// silhouettes. The additional two mass functions carry reflected donor light.
import {referenceGeometry} from '../../../../scripts/reference-geometry.mjs';
import {prepareSourceLevels} from './source-level-aperture.mjs';import {prepareCurvedEmitter} from './curved-emitter-supply.mjs';
const cache=new WeakMap();
export function bindRoundedDrive(s){
 const {room:R,owner,donor,normal,levels=4}=s,G=referenceGeometry(R),E={...R,roundedBoxes:[]};
 if(s.emitter){
  const constant={faces:G.faces.map((f,i)=>({...f,emission:i===donor?[{powers:[0,0,0],rgb:[1,1,1]}]:[]}))};
  const fields=[prepareCurvedEmitter(R,G),prepareCurvedEmitter(E,G),prepareCurvedEmitter(R,constant),prepareCurvedEmitter(E,constant)];
  return p=>{const [a,b,m,z]=fields.map(field=>field(p,normal,owner).find(q=>q.i===donor).mid),mean=v=>(v[0]+v[1]+v[2])/3;return [mean(b),0,mean(a)-mean(b),z[0],m[0]-z[0]];};
 }
 const fields=['clear','lamp','both'].map(leg=>prepareSourceLevels(R,G,{algebraic:true,splitSpheres:true,anchor:true,fusedClear:true,only:donor,leg}));
 return p=>{
  const vals=fields.map(calc=>{const mass=[0,0],f=calc(p,normal,owner,donor,[levels],mass)[0];return [(.5*f[0]+.5*f[1]),(.5*mass[0]+.5*mass[1])];});
  const [a,b,c]=vals;return [a[0],b[0]-a[0],c[0]-b[0],a[1],c[1]-a[1]];
 };
}
export function roundedDrive(s,p){
 let f=cache.get(s);if(!f){f=bindRoundedDrive(s);cache.set(s,f);}return f(p);
}

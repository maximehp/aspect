// Balance the cosine measure and an area proposal over physically possible luminous footprints.
// This changes the setup integral only. Curved emitters retain their actual circular/spherical charts.
import {visibleAperture, obstacleFaces, at} from '../../../src/angular-aperture.js';
import {dot,sub} from '../../../src/cpu-geometry.js';
import {position,supply,scale} from './charts.mjs';
import {flatPairDrive} from './flat-pair-drive.mjs';
const pi=Math.PI;
const whole=[[[-1,-1],[1,-1],[1,1],[-1,1]]];
const frac=x=>x-Math.floor(x);
function radical(i,base){let f=1/base,v=0;while(i){v+=(i%base)*f;i=Math.floor(i/base);f/=base;}return v;}
function pick(a,v){let l=0,h=a.length-1;while(l<h){const m=(l+h)>>1;if(a[m].end<=v)l=m+1;else h=m;}return a[l];}
export function prepareDrive(w,desc,N,flatPairs=false){
 const objects=obstacleFaces(w.shapes);
 const pairDrive=flatPairs?flatPairDrive(w,objects,flatPairs):null;
 const sites=Array.from({length:N},(_,i)=>[radical(i+1,2),radical(i+1,3),radical(i+1,5),radical(i+1,7)]);
 const emitter=w.shapes.map((s,id)=>{
  let area=0;const pieces=[];
  const add=(a,g)=>{if(a>1e-17){area+=a;pieces.push({...g,end:area});}};
  const glowing=s.emission?.some(t=>t.rgb.some(x=>x!==0));
  if(!glowing&&(!w.room.lampRGB.some(x=>x>0)||!s.color.some(x=>x>0)))return null;
  if(s.axes){
   const h=s.halfSize.map(v=>v-s.radius);
   for(const ch of desc.charts.filter(c=>c.owner===id)){
    const a=ch.axes.length===1?4*h[ch.free[0]]*h[ch.free[1]]:ch.axes.length===2?pi*h[ch.free[0]]*s.radius:pi/2*s.radius*s.radius;
    const b=ch.localBounds;add(b?a*(b[1]-b[0])*(b[3]-b[2])/4:a,{ch});
   }
  }else{
   const polygons=glowing?whole:visibleAperture(objects,w.room.lightPosition,id,-1,s,undefined,'inner');
   for(const poly of polygons)for(let i=1;i+1<poly.length;i++){
    const a=poly[0],b=poly[i],c=poly[i+1];add(.5*Math.abs((b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]))*w.faces[id].jacobian,{a,b,c});
   }
  }
  return area?{id,area,pieces,glowing,side:s.axes?0:Math.sign(dot(w.faces[id].normal,sub(w.room.lightPosition,s.center)))}:null;
 });
 return function row(owner,p,n,seed){
  const control=pairDrive?.(owner,p,n,N);
  const pdf=w.shapes.map(()=>0),weights=[];let total=0;
  for(const e of emitter)if(e&&e.id!==owner){
   const s=w.shapes[e.id],v=sub(p,s.center);
   if(!s.axes&&!e.glowing&&dot(v,w.faces[e.id].normal)*e.side<=0)continue;
   // Weight by a softened center-distance estimate; the balance uses the actual PDF.
   const a=e.area/(dot(v,v)+e.area/pi);
   weights.push({e,end:total+=a});pdf[e.id]=a/e.area;
  }
  if(!total)return {angular:()=>1,area:()=>[0,0,0]};
  for(let i=0;i<pdf.length;i++)pdf[i]/=total;
  function weight(id,q,m){
   if(control?.covered(id,q,m))return 0;
   const d=sub(q,p),r2=dot(d,d),k=Math.max(0,dot(n,d))*Math.max(0,-dot(m,d))/(pi*r2*r2);
   return k===0?0:k/(k+pdf[id]);
  }
  const shifts=[.754877666,.569840291,.438447187,.318309886].map(x=>frac((seed+1)*x));
  return {angular:weight,area:(component=null)=>{
    const sum=control?control.flux.map(v=>N*v):[0,0,0];
    const analytic=component && control?.donation(component.owner);
    if(analytic)for(let k=0;k<3;k++)component.sum[k]+=N*analytic[k];
    for(const v of sites){
      const [a,b,c,d]=v.map((x,k)=>frac(x+shifts[k]));const e=pick(weights,a*total).e;
      const g=pick(e.pieces,b*e.area),s=w.shapes[e.id];let q,m;
      if(s.axes){[q,m]=position(w,g.ch,2*c-1,2*d-1);if(dot(m,sub(p,q))<=0)continue;}
      else {const t=Math.sqrt(c),uv=g.a.map((x,k)=>x*(1-t)+t*((1-d)*g.b[k]+d*g.c[k]));q=at(s,...uv);
        const f=w.faces[e.id];m=dot(f.normal,sub(p,q))>=0?f.normal:scale(f.normal,-1);}
      const wgt=weight(e.id,q,m);if(wgt<=0||w.trace(p,sub(q,p),owner,true))continue;
      const F=supply(w,e.id,q,m);for(let k=0;k<3;k++)sum[k]+=wgt*F[k];
      if(component && e.id===component.owner)for(let k=0;k<3;k++)component.sum[k]+=wgt*F[k];
    }
    return sum;
  }};
 };
}

// Factor the finite angular lobe space once. Coordinates retain the original spatial Bernstein polynomials.
import {quadraticLobes} from '../planar-studio/wall-study/angular-quadratic.mjs';
import {partitionMass,screenFrame} from '../planar-studio/wall-study/screened-donor.mjs';
import {position} from '../planar-studio/charts.mjs';
import {compileParallelScreens} from './parallel-screen-sectors.mjs';

const key=c=>[c.owner,...c.axes,...c.signs].join('/');
const lobe=(m,o)=>o===2?quadraticLobes(m):o?m.slice(1,4).flatMap(v=>[(m[0]+v)/6,(m[0]-v)/6]):[m[0]];
const count=o=>o===2?10:o?4:1;
function sector(f){
 const n=count(f.angular),transform=Array.from({length:n},(_,k)=>lobe(Array.from({length:n},(_,i)=>Number(i===k)),f.angular));
 const width=transform[0].length,blocks=(1+f.du)*(1+f.dv)*(1+f.de),coeff=new Float64Array(blocks*n*3);
 if(f.coeff.length!==blocks*width*3)throw Error('Incompatible Bernstein or angular coordinates');
 for(let i=0;i<blocks;i++)for(let m=0;m<n;m++)for(let j=0;j<width;j++){
  const weight=transform[m][j];if(weight===0)continue;
  for(let k=0;k<3;k++)coeff[(i*n+m)*3+k]+=weight*f.coeff[(i*width+j)*3+k];
 }
 return {du:f.du,dv:f.dv,de:f.de,h:f.h,angular:f.angular,n,coeff};
}
function sectors(s){
 if(s.sectors)return s.sectors.map(sector);
 const size=(s.degree+1)**2*(s.angular===2?21:s.angular?6:1)*3;
 if(s.coeff.length!==3*size)throw Error('Incorrect conditional material field length');
 return [0,1,2].map(i=>sector({du:s.degree,dv:s.degree,de:0,h:0,angular:s.angular,coeff:s.coeff.slice(i*size,(i+1)*size)}));
}
function bern(x,n){
 if(n===0)return [1];if(n===1)return [1-x,x];if(n===2)return [(1-x)**2,2*x*(1-x),x*x];
 const a=Array(n+1).fill(0);a[0]=1;
 for(let j=1;j<=n;j++){for(let k=j;k>0;k--)a[k]=(1-x)*a[k]+x*a[k-1];a[0]*=1-x;}
 return a;
}
export function compiledContributions(material,u,v,moments){
 const sum=[0,0,0];
 for(let s=0;s<material.length;s++){
  const f=material[s],m=moments[s],A=bern((1+u)/2,f.du),B=bern((1+v)/2,f.dv);
  const eta=f.de&&f.h?Math.log1p(Math.max(0,moments[1][0])/f.h)/Math.log1p(1/f.h):0,E=bern(eta,f.de);
  let j=0;
  for(const a of A)for(const b of B){const ab=a*b;for(const e of E){
   const w=ab*e;
   for(let i=0;i<f.n;i++){
    const z=w*m[i];sum[0]+=z*f.coeff[j++];sum[1]+=z*f.coeff[j++];sum[2]+=z*f.coeff[j++];
   }
  }}
 }
 return sum;
}

export function compileScreenCharts(P,faces){
 if(P.materialProfiles?.length||P.jointSplines?.length)throw Error('Another transformation follows the conditional angular field');
 const active=new Map(),relations=new Map(),byChart=new Map();
 let packedBytes=0,sourceBytes=0;
 for(const s of P.screenResponses??[]){
  const pair=[s.screen,s.donor].join('/');
  if(!relations.has(pair))relations.set(pair,compileParallelScreens(faces[s.screen],faces[s.donor]));
  const field=sectors(s),spec={s,field,geometry:relations.get(pair)};
  packedBytes+=field.reduce((n,q)=>n+q.coeff.byteLength,0);sourceBytes+=s.sectors?s.sectors.reduce((n,q)=>n+q.coeff.length*8,0):s.coeff.length*8;
  const k=key(s);if(!active.has(k))active.set(k,[]);active.get(k).push(spec);
 }
 for(const c of P.charts)if(c.axes&&!c.dead){
  const b=c.localBounds??[-1,1,-1,1],spec=active.get(key(c))?.find(({s})=>b.every((x,k)=>k%2?x<=s.bounds[k]+1e-12:x>=s.bounds[k]-1e-12));
  if(spec)byChart.set(c,spec);
 }
 return {charts:byChart,stats:{source_coeff_bytes:sourceBytes,compiled_coeff_bytes:packedBytes,charts:byChart.size,relations:relations.size,aligned:[...relations.values()].filter(Boolean).length}};
}
export function bindCompiledScreens(P,F){
 const {charts:byChart,stats}=compileScreenCharts(P,F.w.faces),parentRead=F.reflected,frames=F.w.faces.map(screenFrame);
 function read(hit){
  const spec=hit&&byChart.get(hit[0]);if(!spec)return parentRead(hit);
  const [c,u,v]=hit,{s,field,geometry}=spec,b=c.localBounds??[-1,1,-1,1],z=s.bounds;
  const U=(b[0]+b[1]+u*(b[1]-b[0])-z[0]-z[1])/(z[1]-z[0]),V=(b[2]+b[3]+v*(b[3]-b[2])-z[2]-z[3])/(z[3]-z[2]);
  const [p,n]=position(F.w,c,u,v),M=geometry?geometry(p,n,s.angular):partitionMass(frames[s.screen],frames[s.donor],p,n,s.angular);
  return compiledContributions(field,U,V,M);
 }
 return {read,charts:byChart,stats};
}

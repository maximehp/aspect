// Research-only numerical integration of the reconstructed mathematical trial.
import {readFileSync,writeFileSync} from 'node:fs';
import {join} from 'node:path';
import {buildRoom,START_CAMERA} from '../src/room.js';
import {sceneGeometry} from '../src/cpu-geometry.js';
import {referenceGeometry,dot,advance,scale} from './reference-geometry.mjs';
import {independentSheets} from '../research/lighting/independent-sheets.js';
import {sceneHash,studioStudies} from './studio-response-file.mjs';
const [file,dir,count]=process.argv.slice(2),samples=Number(count),room=buildRoom(studioStudies.find(([s])=>s==='studio')[1]),pose=sceneGeometry(room),g=referenceGeometry(room);
const graph=JSON.parse(readFileSync(file)).find(x=>x.name==='studio'),star=JSON.parse(readFileSync(join(dir,'field.json'))),record=JSON.parse(readFileSync('benchmarks/studio-response.json'));
if(graph.sceneHash!==sceneHash(room)||pose.shapes.some(s=>s.emission?.length))throw Error('Expected fixed-lamp reference pose');
const trials=[undefined,...pose.shapes.filter(s=>s.axes).map(s=>s.id)].map(peer=>{
  const group=independentSheets(graph.traces,peer),eliminated=pose.shapes.map(s=>[-1,1].map(side=>s.id===peer||group.eliminated.some(t=>t.receiver===s.id&&t.side===side)));
  return {peer:peer??null,eliminated,pixels:0,sums:Array.from({length:8},()=>[0,0,0]),image:new Float64Array(record.width*record.height*3)};
});
const ports=pose.shapes.map(s=>[-1,1].map(side=>star.ports.findIndex(([owner,dir])=>s.id===owner&&side===dir)));
const iside=x=>x>0?1:0;
function scattered(id,side,point){
 const j=ports[pose.authoredToSurface[id]][iside(side)],out=[0,0,0];
 if(j<0)return out;
 const p=star.frame.map((a,k)=>(dot(a,point)-star.center[k])/star.scale);
 if(j===0){
    const [a,b]=p.slice(1),den=Math.PI*(1+a*a+b*b)**(star.degree+2);
    for(const f of star.hub){
      if(!f.bounds.every(([l,r],k)=>p[k+1]>=l&&p[k+1]<=r)||(f.axis&&p[f.axis]===f.d))continue;
      f.exps.forEach(([i,j],h)=>{const z=a**i*b**j/den;for(let k=0;k<3;k++)out[k]+=f.weights[k][h]*z;});
    }
 }else{
   const f=star.members[j-1],[a,b]=f.dims.map(k=>p[k]),H=1+f.d*f.d+a*a+b*b;
   f.features.forEach(([i,j,h],l)=>{const z=a**i*b**j/H**h;for(let k=0;k<3;k++)out[k]+=z*f.weights[k][l];});
 }
 return out;
}
function incident(id,hit,sign,p,seed,sampleCount){
 const sums=Array.from({length:8},()=>[0,0,0]);
 let x=(seed^0xf395A2B1)>>>0||1;
 const rnd=()=>{x^=x<<13;x^=x>>>17;x^=x<<5;return ((x>>>0)+.5)/4294967296;};
 for(let j=0;j<sampleCount;j++){
   const t=rnd(),a=2*Math.PI*rnd(),r=Math.sqrt(t),z=sign*Math.sqrt(1-t),u=r*Math.cos(a),v=r*Math.sin(a);
   const d=hit.normal.map((x,k)=>x*z+u*hit.tangent[k]+v*hit.bitangent[k]);
   const [i,dt,face]=g.trace(p,d,id);if(i<0)continue;
   const y=advance(p,d,dt),side=dot(face.normal,d)<0?1:-1,ell=room.lightPosition.map((v,k)=>v-y[k]),h=side*dot(ell,face.normal);
   const gain=h>0&&!g.trace(y,ell,i,true)?h/dot(ell,ell)**1.5:0;
   const H=scattered(i,side,y);
   for(let k=0;k<3;k++)sums[j%8][k]+=hit.color[k]*(face.color[k]*room.lampRGB[k]*gain+H[k]);
 }
 return sums.map(v=>v.map(x=>x*8/sampleCount));
}
function mean(rows){return rows[0].map((_,k)=>rows.reduce((s,v)=>s+v[k],0)/rows.length);}
function se(rows){const avg=mean(rows);return avg.map((x,k)=>Math.sqrt(rows.reduce((s,r)=>s+(r[k]-x)**2,0)/(rows.length*(rows.length-1))));}
if(samples%8)throw Error('Eight independent groups required');
const c=START_CAMERA,{height,width}=record,sx=Math.sin(c.yaw),cx=Math.cos(c.yaw),sy=Math.sin(c.pitch),cy=Math.cos(c.pitch),step=2*Math.tan(c.fov/2)/height;
const U=scale([cx,0,sx],step),V=scale([-sx*sy,cy,cx*sy],step);
const initialMean=[0,0,0];
for(let i=0;i<width*height;i++){
 const d=advance(advance([sx*cy,sy,-cx*cy],U,i%width+.5-width/2),V,height/2-(i/width|0)-.5);
 const [id,t,hit]=g.trace(c.position,d,-1);if(id<0)continue;
 const p=advance(c.position,d,t),sign=dot(hit.normal,d)<0?1:-1,owner=pose.authoredToSurface[id],s=iside(sign);
 const H=scattered(id,sign,p);H.forEach((v,k)=>initialMean[k]+=v/(width*height));let direct=null;
 for(const trial of trials){
   let rows;
   if(trial.eliminated[owner][s]){direct??=incident(id,hit,sign,p,i+1027,samples);rows=direct;trial.pixels++;}
   else rows=Array(8).fill(H);
   trial.image.set(mean(rows),3*i);
   rows.forEach((a,j)=>a.forEach((v,k)=>trial.sums[j][k]+=v/(width*height)));
 }
}
const paperRef=JSON.parse(readFileSync('benchmarks/studio-residual.json'))[0].paper;
const id=room.rectangles.findIndex(s=>s.id==='print-paper'),paper=g.faces[id],sign=dot(paper.normal,[0,0,-1])>0?1:-1;
const paperSamples=524288,values=incident(id,paper,sign,paperRef.p,0x10115,paperSamples),result=[];
trials.forEach((trial,i)=>{
 const restored=trial.eliminated[pose.authoredToSurface[id]][iside(sign)];
 writeFileSync(join(dir,'rgb-'+i),Buffer.from(trial.image.buffer));
 result.push({nativeEliminated:trial.peer,restoredPixels:trial.pixels,imageMeanSE:se(trial.sums),
   paperBack:restored?mean(values):scattered(id,sign,paperRef.p),paperBackSE:restored?se(values):[0,0,0],paperRestored:restored});
});
console.log(JSON.stringify({sceneHash:graph.sceneHash,trials:result,width,height,initialMean,paperSamples,paperReference:paperRef.settledReference,paperReferenceSE:paperRef.standardError}));

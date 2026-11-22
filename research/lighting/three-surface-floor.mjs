// Verification only. Original scene, fixed +24 degree slat and point lamp.
// Compare nearest-hit cosine paths with native rectangular surface-equation
// rows parameterized by projected solid angle. Couple floor-on/off per sample.
import { buildRoom } from '../../src/room.js';
import { referenceGeometry, dot, advance } from '../../scripts/reference-geometry.mjs';

const room = buildRoom({slats:1});
const {faces,trace}=referenceGeometry(room);
const ids=['print-paper','north-wall','floor'].map(id=>faces.findIndex(f=>f.id===id));
const [paper,wall,floor]=ids;
const samples=Number(process.argv[2]||120000);
const mode=process.argv[3]||'hit';
if (!['hit','row'].includes(mode)) throw Error('method');
let state=mode==='hit'?728361:952970;
function random(){
  // Mulberry32, independent seeds for the two estimators.
  let t=state=(state+0x6d2b79f5)>>>0;
  t=Math.imul(t^(t>>>15),t|1);
  t^=t+Math.imul(t^(t>>>7),t|61);
  return ((t^(t>>>14))>>>0)/4294967296;
}
function row(p,d,skip){
  // Sum the three area rows by changing variables dA -> dOmega. Opaque
  // visibility selects at most one term. Segment tests include all black bodies.
  for(const i of ids){
    if(i===skip) continue;
    const f=faces[i], den=dot(f.normal,d);
    if(!den) continue;
    const t=dot(f.normal,f.center.map((v,k)=>v-p[k]))/den;
    if(t<=0) continue;
    const step=d.map(v=>t*v);
    const local=p.map((v,k)=>v+step[k]-f.center[k]);
    if(Math.abs(dot(local,f.dualU))>1 || Math.abs(dot(local,f.dualV))>1) continue;
    if(!trace(p,step,skip,true)) return [i,t];
  }
  return [-1,0];
}
const targets=[
  ['hidden_corner',paper,[-.609,.961,-4.36],-1],
  ['hidden_center',paper,[.25,1.94,-4.36],-1],
  ['wall',wall,[-.65,.92,-4.4],1],
  ['floor',floor,[-.55,0,-4.38],-1],
  ['projected_region',paper,null,-1],
];
const result={method:mode,samples,seed:state,units:'linear RGB; projected region is an integral',observations:{}};
const started=performance.now();
for(const [name,initial,fixed,side] of targets){
  const sums=new Float64Array(9), squares=new Float64Array(9);
  const t=performance.now();
  for(let it=0;it<samples;it++){
    let p=fixed || [-.61+.08*random(),.96+.08*random(),-4.36];
    const camera=fixed?1:.08**2*(.02/(.02*Math.sqrt(1-.005**2)+.005*(p[0]-.25)))**3;
    let face=initial,sign=side, seenFloor=false, throughput=[1,1,1];
    const sample=new Float64Array(9);
    for(;;){
      const f=faces[face];
      seenFloor ||=face===floor;
      for(let k=0;k<3;k++) throughput[k]*=f.color[k];
      const l=room.lightPosition.map((v,k)=>v-p[k]);
      const rr=dot(l,l),c=sign*dot(l,f.normal);
      if(c>0 && !trace(p,l,face,true)){
        for(let k=0;k<3;k++){
          const a=throughput[k]*room.lampRGB[k]*camera*c/(rr*Math.sqrt(rr));
          sample[k]+=a;
          sample[(seenFloor?6:3)+k]+=a;
        }
      }
      // Continuous Russian roulette; every finite length has positive support.
      const survive=Math.max(...f.color);
      if(random()>=survive) break;
      throughput=throughput.map(v=>v/survive);
      const a=random(),az=2*Math.PI*random(),u=Math.sqrt(a)*Math.cos(az),
         v=Math.sqrt(a)*Math.sin(az),w=sign*Math.sqrt(1-a);
      const d=f.normal.map((n,k)=>w*n+u*f.tangent[k]+v*f.bitangent[k]);
      const [i,dist]=mode==='hit'?trace(p,d,face):row(p,d,face);
      if(!ids.includes(i)) break;
      p=advance(p,d,dist);
      face=i;
      sign=dot(d,faces[i].normal)<0?1:-1;
    }
    for(let k=0;k<9;k++){sums[k]+=sample[k]; squares[k]+=sample[k]**2;}
  }
  const mean=Array.from(sums,v=>v/samples);
  const se=Array.from(squares,(v,k)=>Math.sqrt(Math.max(0,v/samples-mean[k]**2)/(samples-1)));
  result.observations[name]={on:mean.slice(0,3),off:mean.slice(3,6),delta:mean.slice(6),
    se_on:se.slice(0,3),se_off:se.slice(3,6),se_delta:se.slice(6),seconds:(performance.now()-t)/1000};
}
result.seconds=(performance.now()-started)/1000;
result.max_rss_kib=process.resourceUsage().maxRSS;
console.log(JSON.stringify(result,null,2));

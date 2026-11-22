// Exact whole-room linear observable of the settled field, including escape.
// Independent candidate imbalance is read from the same signed boundary study.
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
import {studioStudies,sceneHash} from './studio-response-file.mjs';
import {buildRoom} from '../src/room.js';
import {sceneGeometry} from '../src/cpu-geometry.js';
import {sheetChart} from '../src/sheet-geometry.js';
import {exact,addQ,subQ,mulQ,divQ,crossQ,absQ,roundedNumber} from '../src/authored-scalar.js';
import {certifyInterceptedDirections,solidAngleValue} from '../research/lighting/lamp-solid-angle.js';
const zero=exact(0),one=exact(1);
function emissionPower(room){
  const total=[zero,zero,zero];
  for(const s of room.shapes){
    if(!s.emission?.length)continue;
    assert(!s.axes);
    const {center,axisU,axisV}=sheetChart(s);
    const nonzero=crossQ(axisU,axisV).filter(x=>x.n);assert.equal(nonzero.length,1);
    const jac=absQ(nonzero[0]);
    for(const t of s.emission){
      let poly=[[0,0,one]];
      for(const [k,power] of t.powers.entries())for(let i=0;i<power;i++){
        const shift=subQ(center[k],exact(s.center[k]));
        poly=poly.flatMap(([u,v,c])=>[[u,v,mulQ(c,shift)],[u+1,v,mulQ(c,axisU[k])],[u,v+1,mulQ(c,axisV[k])]]).filter(x=>x[2].n);
      }
      const area=poly.reduce((v,[a,b,c])=>a%2||b%2?v:addQ(v,divQ(mulQ(exact(8),mulQ(jac,c)),exact((a+1)*(b+1)))),zero);
      for(let k=0;k<3;k++)total[k]=addQ(total[k],mulQ(area,exact(t.rgb[k])));
    }
  }
  return total;
}
const signed=JSON.parse(readFileSync('benchmarks/studio-residual.json'));
const expressions={},studies=[];
const json=x=>JSON.stringify(x,(_,v)=>typeof v==='bigint'?String(v):v);
for(const [i,[study,edits]] of studioStudies.entries()){
  const scene=buildRoom(edits),pose=sceneGeometry(scene),s=certifyInterceptedDirections(pose),record=signed[i];
  assert.equal(record.paper.referenceSceneHash,sceneHash(scene));
  assert(s.complete);
  const terms=s.terms,emission=emissionPower(pose);
  const hash=createHash('sha256').update(json(terms)).digest('hex');expressions[hash]=terms;
  const omega=solidAngleValue(terms),settled=pose.lampRGB.map((I,k)=>solidAngleValue(terms,exact(I),emission[k]));
  const N=record.signedIntegratedResidual.samples;
  const defect=[],se=[];
  assert(record.integratedResidualByOwner.reduce((v,r)=>v+r.hits,0)===N);
  for(let k=0;k<3;k++){
    let mean=0,second=0;
    for(const r of record.integratedResidualByOwner){
      const rho=pose.shapes.find(s=>s.id===r.id).color[k];assert(rho>0);
      mean+=r.mean[k]/rho;
      second+=((N-1)*r.se[k]**2+r.mean[k]**2)/rho**2;
    }
    defect[k]=mean;se[k]=Math.sqrt((second-mean**2)/(N-1));
  }
  assert(defect.every((x,k)=>x>5*se[k]));
  studies.push({study,sceneHash:sceneHash(scene),clearCones:s.clearCones,angularTerms:terms.length,
    angularExpression:hash,interceptedSteradians:omega,emitted:emission.map(roundedNumber),
    lamp:pose.lampRGB,settledAbsorbedPlusEscaped:settled,comparisonAbsorbedPlusEscaped:settled.map((x,k)=>x-defect[k]),
    comparisonDeficit:defect,standardError:se,independentBoundarySamples:N});
}
console.log(JSON.stringify(JSON.parse(json({scope:'Exact settled total of surface absorption and escape. The comparison estimate uses its signed per-owner residuals. Neither observable determines a local brightness.',expressions,studies})),null,2));

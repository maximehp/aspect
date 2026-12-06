import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {gunzipSync} from 'node:zlib';
import {measure} from './measure-pool-release.mjs';
import {createPoolEcho} from '../src/fluid/pool-echo.js';
import {createPoolRelease} from '../src/fluid/pool-release.js';

const file=name=>new URL('../benchmarks/'+name,import.meta.url);
const base=file('pool-wave-operator.bin.gz'), operator=file('pool-release-operator.bin.gz');
function table(csv){
  const [header,...lines]=csv.trim().split('\n'), names=header.split(',');
  return lines.map(line=>Object.fromEntries(line.split(',').map((value,i)=>[names[i],Number(value)])));
}
if(!process.argv[2]) throw Error('Pass the regenerated pool-release-traces.csv.gz (see FLUID.md)');
const sample=table(gunzipSync(readFileSync(process.argv[2])).toString());
const result=measure({base,operator}), driven=table(result.csv);
const quiet=table(measure({base,operator,quiet:true}).csv);
assert.ok(result.peakImpulseError<1e-7);
assert.ok(quiet.every(row=>Object.entries(row).every(([k,x])=>k==='time' || x===0)));
let paddle=0,cork=0,roll=0,error=0,signal=0;
for(let i=0;i<sample.length;i++){
  const a=driven[3*i+2],r=sample[i];
  assert.ok(Math.abs(a.time-r.time_s)<1e-8);
  if(r.time_s===.36)assert.ok(Math.abs(a.paddle_x-.1)<1e-12);
  if(r.time_s>.72 && r.time_s<=6.6)assert.ok(Math.abs(a.paddle_x)+Math.abs(a.paddle_roll)<1e-10);
  if(r.time_s<=6.6)continue;
  const dist=keys=>Math.hypot(...keys.map(k=>a[k]-r['reference_'+k]));
  paddle=Math.max(paddle,dist(['paddle_x','paddle_y']));
  cork=Math.max(cork,dist(['cork_x','cork_y','cork_z']));
  roll=Math.max(roll,dist(['paddle_roll']));
  const torque=(a.torque+driven[3*i+1].torque+driven[3*i].torque)/3;
  error+=(torque-r.reference_torque)**2;signal+=r.reference_torque**2;
}
assert.ok(paddle<.0001 && cork<.001 && roll<.0001 && Math.sqrt(error/signal)<.05);
assert.ok(Math.max(...driven.map(x=>Math.abs(x.cork_z)))>.001);

// Start the cork with lateral impulse in still fluid. Its motion must change
// the surface through the reciprocal coupling even with a stationary paddle.
function unpack(path){const b=gunzipSync(readFileSync(path));return b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength);}
const model=createPoolRelease(createPoolEcho(unpack(base)),unpack(operator));
const state=model.initial(),m=model.geometry.modes.length;
state.data[2*m+11]=.001;
const after=model.step(state,.01,0);
assert.ok(after.data[2*m+9]>0 && after.data.subarray(0,m).some(v=>Math.abs(v)>1e-10));
console.log({maxPaddleErrorMm:paddle*1000,maxCorkErrorMm:cork*1000,maxRollErrorMrad:roll*1000,
  releaseTorqueRelativeRms:Math.sqrt(error/signal),quiet:'stationary',corkImpulse:'radiated waves'});

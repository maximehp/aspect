// Matched velocity observations of the exact forced family in FLUID.md.
// The layer baseline also uses x symmetry and an exact departure in y.
import assert from 'node:assert/strict';
import { performance } from 'node:perf_hooks';

const layers = 4096, ticks = 120, h = 1 / 60;
const U = (y,z) => Math.sin(y + .2*Math.cos(z)) + .25*Math.cos(3*y-z);
const V = z => Math.cos(2*z) + .3*Math.sin(5*z);
const H = z => Math.sin(z) - .4*Math.cos(3*z);
const heights = Float64Array.from({length:layers}, (_,i) => i * 2*Math.PI / layers);
const inputs = Float64Array.from({length:ticks}, (_,i) => Math.sin(i/9) + .5*Math.cos(i/13));

function observers(count) {
  const layer = new Uint16Array(count*ticks), y = new Float64Array(count*ticks);
  let seed = 51;
  for (let i=0;i<layer.length;i++) {
    seed = (Math.imul(1664525,seed) + 1013904223) >>> 0;
    layer[i] = Math.floor(seed * (layers / 2**32));
    seed = (Math.imul(1664525,seed) + 1013904223) >>> 0;
    y[i] = seed * (2*Math.PI / 2**32);
  }
  return {count,layer,y};
}

function replay(kind, probes, output) {
  const eager = kind === 'layers';
  const speed = kind === 'moments' ? null : heights.map(V);
  const forcing = kind === 'moments' ? null : heights.map(H);
  const displacement = eager ? new Float64Array(layers) : null;
  let t=0, J=0, K=0, p=0;
  for (const a of inputs) {
    const impulse = h*a, travel = .5*h*impulse;
    if (eager) {
      for (let i=0;i<layers;i++) {
        displacement[i] += h*speed[i] + travel*forcing[i];
        speed[i] += impulse*forcing[i];
      }
    } else {
      K += h*J + travel;
      J += impulse;
    }
    t += h;
    for (const end=p+probes.count;p<end;p++) {
      const i=probes.layer[p], z=heights[i];
      let v, d;
      if (eager) {
        v=speed[i]; d=displacement[i];
      } else {
        const base=speed ? speed[i] : V(z), drive=forcing ? forcing[i] : H(z);
        v=base+J*drive; d=t*base+K*drive;
      }
      output[2*p]=U(probes.y[p]-d,z);
      output[2*p+1]=v;
    }
  }
  // Make the unobserved replay's final state observable as well.
  return eager ? displacement[0] : t*V(0)+K*H(0);
}

const kinds=['moments','cached','layers'];
for (const count of [0,64,layers]) {
  const probes=observers(count);
  const output=new Float64Array(2*probes.layer.length), reference=new Float64Array(output.length);
  const check=replay('layers',probes,reference);
  let maxError=0;
  for (const kind of kinds) {
    assert.ok(Math.abs(replay(kind,probes,output)-check)<1e-12);
    for (let i=0;i<output.length;i++) maxError=Math.max(maxError,Math.abs(output[i]-reference[i]));
  }
  assert.ok(maxError<1e-12);
  const times=kinds.map(()=>[]);
  // Rotate the order and include profile table setup in each fresh replay.
  for (let repeat=0;repeat<12;repeat++) for (let j=0;j<kinds.length;j++) {
    const i=(repeat+j)%kinds.length, start=performance.now();
    const witness=replay(kinds[i],probes,output);
    const ms=performance.now()-start;
    assert.ok(Math.abs(witness-check)<1e-12);
    if (repeat>=3) times[i].push(ms);
  }
  console.log(JSON.stringify({layers,ticks,queriesPerTick:count,maxError,
    medianReplayMs:Object.fromEntries(kinds.map((name,i)=>[name,times[i].sort((a,b)=>a-b)[4]]))}));
}

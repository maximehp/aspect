// Both paths evaluate the same second time polynomial of the same 3D
// material and incoming fields. Times include preparation for a fresh field.
import assert from 'node:assert/strict';
import { performance } from 'node:perf_hooks';
import { capillaryLocal } from '../src/water/capillary-local.js';
import { prepareCapillarySeries } from '../src/water/capillary-series.js';

const material = { vapor: 1, liquid: 3, kappa: .1, A: 1 };
const lengths = Array(3).fill(2*Math.PI);
const modes = [
  {k:[1,1,0], a:[.12,.03,-.12,.09], b:[0,.14,.03,.06]},
  {k:[0,1,1], a:[0,.08,-.04,.21], b:[-.05,.06,-.11,-.04]},
  {k:[1,0,1], a:[.09,-.03,.11,.02], b:[.04,.07,.19,-.06]},
];
const mean = [2.45,.16,-.19,.12], h=.001;
const setup = {...material, lengths, order:2,
  density:{mean:mean[0],modes:modes.map(({k,a,b})=>({k,cos:a[0],sin:b[0]}))},
  velocity:{mean:mean.slice(1),modes:modes.map(({k,a,b})=>({k,cos:a.slice(1),sin:b.slice(1)}))},
};
const probes=Array.from({length:64},(_,i)=>[.021+i*.07,.33+i*.031,.15-i*.055]);
function expanded(count) {
  const field=prepareCapillarySeries(setup);
  return probes.slice(0,count).map(p=>{
    const {density,velocity}=field.sample(p,h);
    return [density,...velocity];
  });
}

// Evaluate each incoming wave's phase once per probe. Local derivatives
// reuse those phases and never synthesize the nonlinearly generated modes.
function observe(p) {
  const phases = modes.map(({k})=>{
    const angle=k.reduce((s,v,i)=>s+v*p[i],0);
    return [Math.cos(angle),Math.sin(angle)];
  });
  let reads=0;
  function derivative(component, dx, dy, dz) {
    reads++;
    const n=dx+dy+dz;
    let value=n===0 ? mean[component] : 0;
    for (const [j,{k,a,b}] of modes.entries()) {
      const amplitude=k[0]**dx*k[1]**dy*k[2]**dz;
      if (!amplitude) continue;
      const [c,s]=phases[j];
      const v=n%2 ? b[component]*c-a[component]*s : a[component]*c+b[component]*s;
      value+=amplitude*(n%4<2 ? v : -v);
    }
    return value;
  }
  const q=capillaryLocal(material,derivative);
  return {result:q.value.map((x,i)=>x+h*(q.first[i]+.5*h*q.second[i])), reads};
}
const local=count=>probes.slice(0,count).map(p=>observe(p).result);
function medianMs(fn, count) {
  for (let i=0;i<5;i++) fn(count);
  const elapsed=[];
  for (let i=0;i<21;i++) {
    const start=performance.now();
    fn(count);
    elapsed.push(performance.now()-start);
  }
  elapsed.sort((a,b)=>a-b);
  return elapsed[10];
}
const globalValues=expanded(64), localValues=local(64);
const maxDifference=Math.max(...localValues.flatMap((v,j)=>v.map((x,i)=>Math.abs(x-globalValues[j][i]))));
assert.ok(maxDifference<1e-12,String(maxDifference));
for (const count of [1,8,64]) console.log({
  probes:count, localMs:medianMs(local,count), expandedMs:medianMs(expanded,count),
});
console.log({derivativeReadsPerPoint:observe(probes[0]).reads, maxDifference,
  expandedCounts:prepareCapillarySeries(setup).counts});

// Even three initially smooth density waves at rest generate modes in
// three independent directions. Expose budget exhaustion on the same input.
const growth={lengths,vapor:.3,liquid:1.7,A:.8,kappa:.01,
  density:{mean:1.25,modes:[
    {k:[1,0,0],cos:.07}, {k:[0,1,0],cos:.06}, {k:[0,0,1],cos:.05},
  ]}};
const sixth=prepareCapillarySeries({...growth,order:6}).counts;
assert.throws(()=>prepareCapillarySeries({...growth,order:7}),/product budget exhausted/);
console.log({sixthOrderProducts:sixth.modeProducts, sixthOrderWavevectors:sixth.wavevectors,
  seventhOrderExceeded:2_000_000});

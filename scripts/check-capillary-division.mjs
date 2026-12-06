import assert from 'node:assert/strict';
import {readFileSync,writeFileSync} from 'node:fs';
import {capillaryTransform} from '../src/fluid/capillary-transform.js';
import {densityPlane,phaseComponents} from '../src/fluid/capillary-section.js';
import {bridge,box,material,lobeImpulse,axialGap} from '../water-study/capillary-bridge.js';

if(!process.argv[2]) throw Error('Pass the regenerated bridge reference JSON (see FLUID.md)');
const reference=JSON.parse(readFileSync(process.argv[2]));
const ref=reference.at(-1), levels=[1.998,2,2.002];
function trial(degree,h){
  const start=performance.now(),model=capillaryTransform({degree,lengths:box,material});
  const still=model.initial({mean:2.4});
  assert.equal(model.step(still,1e8).field,still.field);assert.equal(model.orderedProducts,0);
  let s=model.initial(bridge),crossing;
  const original=model.inventory(s),initialCounts=phaseComponents(model,s,32,levels);
  let massError=0,maxMomentumError=0,ticks=0,tickMs=0;
  function advance(old){
    const t=performance.now(),next=model.step(old,h);tickMs+=performance.now()-t;ticks++;
    const m=model.inventory(next);massError=Math.max(massError,Math.abs(m.mass-original.mass));return next;
  }
  for(let j=0;j<Math.round(.12/h);j++){
    const next=advance(s),a=model.sample(s,[0,0,0]).density,b=model.sample(next,[0,0,0]).density;
    if(a>=2 && b<2)crossing=s.time+h*(a-2)/(a-b);
    s=next;
  }
  const split=s, splitInventory=model.inventory(s);
  const counts=phaseComponents(model,s,32,levels),cut=densityPlane(model,s,0,0,64),seam=densityPlane(model,s,0,-Math.PI,64);
  const gap=axialGap(model,s),kicked=model.impulse(s,lobeImpulse()),external=model.inventory(kicked);
  assert.deepEqual(initialCounts,[1,1,1]);assert.deepEqual(counts,[2,2,2]);
  assert.ok(cut.upperBound<levels[0] && seam.upperBound<levels[0]);
  assert.ok([1,-1].every(sign=>model.sample(s,[sign*Math.PI/2,0,0]).density>levels.at(-1)));
  let control=s;s=kicked;
  for(let j=0;j<Math.round(.04/h);j++){
    s=advance(s);control=advance(control);
    const inventory=model.inventory(s);
    maxMomentumError=Math.max(maxMomentumError,...inventory.momentum.map((x,i)=>Math.abs(x-external.momentum[i])));
  }
  const kickResponse=sign=>{
    const p=[sign*Math.PI/2,0,0];return model.sample(s,p).velocity[1]-model.sample(control,p).velocity[1];
  };
  const delta=[.14,-.33,.07],p=[-.5,.12,.88];
  const a=model.sample(model.step(model.translate(split,delta),h),p.map((x,i)=>x+delta[i]));
  const b=model.sample(model.step(split,h),p);
  assert.ok(Math.max(Math.abs(a.density-b.density),...a.velocity.map((x,i)=>Math.abs(x-b.velocity[i])))<1e-11);
  let simplification,reversal;
  if(degree===9 && h===.004){
    let reverse=model.reverseFlow(split);
    for(let j=0;j<30;j++)reverse=model.step(reverse,h);
    const initial=model.initial(bridge);
    const densityResidual=model.waves.reduce((sum,_,p)=>sum+Math.hypot(
      reverse.field[4*p]-initial.field[4*p],reverse.field[4*p+1]-initial.field[4*p+1]),0);
    reversal={time:reverse.time,counts:phaseComponents(model,reverse,32,levels),densityResidual};
    assert.deepEqual(reversal.counts,[1,1,1]);assert.ok(densityResidual<1e-7);
    const saved=model.compact(kicked,.001,.001),restored=model.restore(saved);
    const before=model.inventory(kicked),rebuilt=model.inventory(restored);
    assert.ok(Math.abs(before.mass-rebuilt.mass)<1e-12 &&
      Math.hypot(...before.momentum.map((v,i)=>v-rebuilt.momentum[i]))<1e-10);
    assert.ok(cut.upperBound+saved.densityBound<levels[0] && seam.upperBound+saved.densityBound<levels[0]);
    let later=restored;
    for(let j=0;j<10;j++)later=model.step(later,h);
    const nextGap=axialGap(model,later),nextVy=model.sample(later,[Math.PI/2,0,0]).velocity[1];
    const gapError=Math.abs(nextGap-axialGap(model,s)),speedError=Math.abs(nextVy-model.sample(s,[Math.PI/2,0,0]).velocity[1]);
    assert.deepEqual(phaseComponents(model,later,32,levels),[2,2,2]);
    assert.ok(gapError<.005 && speedError<.001);
    // Nonzero uniform drift checks the momentum correction on an asymmetric
    // state and tests translation covariance over two different time partitions.
    const rebuiltFinal=model.restore(model.compact(s,.01,.01));
    assert.ok(Math.hypot(...model.inventory(s).momentum.map((v,i)=>v-model.inventory(rebuiltFinal).momentum[i]))<1e-10);
    const boosted={...split,boost:[.2,-.1,.02]},one=model.step(boosted,h);
    const two=model.step(model.step(boosted,.3*h),.7*h);
    const q=[.23,.56,-.36],oneProbe=model.sample(one,q),twoProbe=model.sample(two,q);
    const partitionError=Math.max(Math.abs(oneProbe.density-twoProbe.density),...oneProbe.velocity.map((v,i)=>Math.abs(v-twoProbe.velocity[i])));
    assert.ok(partitionError<1e-7);
    simplification={initialPairs:model.compact(model.initial(bridge)).ids.length,exactPairs:model.compact(kicked).ids.length,
      savedPairs:saved.ids.length,termBytes:saved.terms.byteLength+saved.ids.byteLength,densityBound:saved.densityBound,
      speedBound:saved.speedBound,nextGapError:gapError,nextVyError:speedError,partitionProbeError:partitionError};
  }
  const afterCounts=phaseComponents(model,s,32,levels);
  assert.deepEqual(afterCounts,[2,2,2]);assert.ok(massError<1e-10 && maxMomentumError<1e-8);
  return {degree,h,crossing,gap,afterGap:axialGap(model,s),initialCounts,counts,afterCounts,
    cutUpper:cut.upperBound,periodicSeamUpper:seam.upperBound,rightVy:kickResponse(1),leftVy:kickResponse(-1),
    initialActive:original.active,splitActive:splitInventory.active,afterActive:model.inventory(s).active,
    mass:original.mass,massError,externalMomentumY:external.momentum[1],maxMomentumError,
    coefficientBytes:model.coefficientBytes,simplification,reversal,interactionTableBytes:model.orderedProducts*24+4*(model.waves.length+1),orderedProducts:model.orderedProducts,meanTickMs:tickMs/ticks,elapsedMs:performance.now()-start};
}
const runs=[trial(5,.004),trial(7,.004),trial(9,.004),trial(9,.002),trial(11,.004)];
const best=runs.at(-1),shipping=runs[2];
for(const run of [shipping,best]){
  assert.ok(Math.abs(run.crossing-ref.crossing)<.0005);
  assert.ok(Math.abs(run.gap-ref.split.gap)<.005);
  assert.ok(Math.abs(run.rightVy-ref.after.right_vy)<.001);
  assert.ok(Math.abs(run.leftVy-ref.after.left_vy)<.0001);
}
assert.ok(Math.abs(runs[2].gap-runs[3].gap)<1e-7 && Math.abs(runs[2].rightVy-runs[3].rightVy)<1e-7);
if(process.argv[3])writeFileSync(process.argv[3],JSON.stringify({units:'synthetic model units',thresholds:levels,runs},null,2)+'\n');
console.log(JSON.stringify(runs,null,2));

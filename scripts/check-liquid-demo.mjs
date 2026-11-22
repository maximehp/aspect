import assert from 'node:assert/strict';
import { SheetPair, aperture, impact, opening } from '../water-study/contact-law.js';

const a = new SheetPair(), b = new SheetPair();
let gapDifference = 0, speedDifference = 0, balanceError = 0;
for (let i = 0; i < 400; i++) {
  const target = -0.012 + 0.095 * (1 + Math.sin(i*6.2891 + i*i*0.119)) / 2;
  for (const pair of [a,b]) {
    pair.pull(target);
    if (i % 4 === 0) pair.tap();
    if (i === 3 || i === 256) pair.stir();
  }
  const dt = 0.02 + (i % 17)*0.039;
  a.advance(dt);
  for (let part=0; part<31; part++) b.advance(dt/31);
  gapDifference = Math.max(gapDifference, Math.abs(a.h-b.h));
  speedDifference = Math.max(speedDifference, Math.abs(a.v-b.v));
  balanceError = Math.max(balanceError, Math.abs(a.energy()+a.impactLoss-a.appliedWork-a.initialEnergy));
  assert.ok(a.h >= 0 && b.h >= 0);
}
console.log({ gapDifference, speedDifference, balanceError });
assert.ok(gapDifference < 1e-10 && speedDifference < 1e-8 && balanceError < 1e-8);

const pair = new SheetPair();
pair.pull(-0.005);
pair.advance(0.5);
assert.equal(pair.h,0);
assert.equal(pair.reaction(),183);
assert.ok(pair.impactImpulse > 0);
pair.stir();
pair.advance(0.75);
assert.equal(pair.h,0);
assert.equal(pair.shearTravel,0.015);
pair.pull(0.055);
pair.advance(0.1);
assert.ok(pair.h > 0 && pair.v > 0 && pair.reaction() === 0);

for (const n of [2,4,6]) {
  const t = 0.008, speed = 0.085, f = impact(t,n,speed);
  assert.equal(f.gap(f.a),0);
  assert.ok(f.gap(f.a*1.1)>0);
  assert.ok(Math.abs(impact(-t,n,speed).gap(0)-t*speed)<1e-15);
  let force = 0;
  for (let i=0;i<1000;i++) {
    const angle=(i+0.5)*Math.PI/2000, r=f.a*Math.sin(angle);
    force+=2*Math.PI*r*f.pressure(r)*f.a*Math.cos(angle)*Math.PI/2000;
  }
  assert.ok(Math.abs(force-f.force)<1e-6*f.force);
}
const f=opening(0.128,90);
let volume=0;
for(let i=0;i<1000;i++) {
  const r=(i+0.5)*aperture/1000;
  volume+=2*Math.PI*r*f.gap(r)*aperture/1000;
  assert.ok(f.pressure(r)>=0 && f.gap(r)*f.pressure(r)===0);
}
assert.ok(Math.abs(volume-f.volume)<2e-6*f.volume);
console.log('Contact, release, pressure integration and void volume passed.');

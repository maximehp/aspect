import assert from 'node:assert/strict';
import { buildRoom } from '../src/room.js';
import { compileVolumeLaw, createVolumeMaterial } from '../src/water/volume-law.js';

const close = (a, b) => assert.ok(Math.abs(a - b) < 2e-13, `${a} versus ${b}`);
const seat = buildRoom().rectangles.filter(r => r.id.startsWith('bench-seat-'));
const [x, top, z] = seat.find(r => r.id.endsWith('-top')).center;
const center = [x, top + 1 / 16, z];
const axes = [[1 / 8, 0, 0], [0, 1 / 16, 0], [0, 0, 1 / 8]];
const waterShell = axes.flatMap((axis, i) => [-1, 1].map(sign => ({
  center: center.map((v, j) => v + sign * axis[j]),
  axisU: axes[(i + 1) % 3],
  axisV: axes[(i + 2) % 3]
})));

const velocity = [0, -1, 0];
const setup = {
  water: [{id: 'water', rectangles: waterShell, velocity}],
  solids: [{id: 'seat', parts: [{rectangles: seat}]}],
  gravity: [0, 0, 0], density: 1, radius: .25, relaxationTime: Infinity
};
const step = 1 / 256;
const law = compileVolumeLaw(setup);
close(law.volumes.get('seat'), 2.20 * .12 * .65);
close(law.volumes.get('water'), 1 / 128);
const impact = law.project(step);
assert.equal(impact.status, 'projected', impact.reason);
close(impact.responses.get('water').normalImpulse[1], 1 / 256);
close(impact.responses.get('seat').normalImpulse[1], -1 / 256);

// Independently indexed water. Split the actual seat's top along its center
// line, reverse all the submitted faces and discard their original names.
const indexed = {
  vertices: [[-1,-1,-1],[1,-1,-1],[1,1,-1],[-1,1,-1],[-1,-1,1],[1,-1,1],[1,1,1],[-1,1,1]]
    .map(p => center.map((v, i) => v + axes[i][i] * p[i])),
  faces: [[0,3,2,1],[4,5,6,7],[0,1,5,4],[3,7,6,2],[0,4,7,3],[1,2,6,5]]
};
const subdivided = seat.flatMap(r => {
  if (!r.id.endsWith('-top')) return [r];
  const axisU = r.axisU.map(v => v / 2);
  return [-1, 1].map(sign => ({...r, axisU, center: r.center.map((v, i) => v + sign * axisU[i])}));
});
const equivalent = {
  ...setup,
  water: [{id: 'water', regions: [{parts: [indexed], velocity}]}],
  solids: [{id: 'seat', rectangles: subdivided.reverse().map(r => ({...r, id: 'panel'}))}]
};
const carriedImpulses = [];
for (const input of [setup, equivalent]) {
  const clock = createVolumeMaterial(input);
  const first = clock.advance(step);
  assert.equal(first.status, 'advanced', first.reason);
  const impulse = first.events[0].projection.responses.get('seat').normalImpulse[1];
  assert.ok(impulse < 0);
  carriedImpulses.push(impulse);
  const restored = createVolumeMaterial(clock.snapshot());
  for (const material of [clock, restored]) {
    const second = material.advance(step);
    assert.equal(second.status, 'advanced', second.reason);
  }
  assert.deepEqual(restored.snapshot(), clock.snapshot());
}
close(carriedImpulses[0], carriedImpulses[1]);

// Region-local coordinates follow the owner pose exactly once, including after
// changing that pose in a replacement definition. The original authoring is reusable.
const posed = {
  ...setup, solids: [],
  water: [{id: 'water', center: [3,2,1], axes: [[0,0,-1],[0,1,0],[1,0,0]],
    regions: [{rectangles: waterShell, velocity: [1,0,0]}]}]
};
const clock = createVolumeMaterial(posed);
const point = [3 + z, 2 + center[1], 1 - x];
assert.deepEqual(clock.velocityAt(point), [1,0,0]);
const moved = clock.advance(.5);
assert.equal(moved.status, 'advanced', moved.reason);
assert.equal(clock.velocityAt(point), null);
assert.deepEqual(clock.velocityAt([point[0] + .5, point[1], point[2]]), [1,0,0]);
posed.water[0].center[0] += 1;
assert.equal(compileVolumeLaw(posed).velocityAt(point), null);
assert.equal(posed.water[0].regions[0].rectangles, waterShell);
assert.equal(setup.solids[0].parts[0].rectangles, seat);

for (const part of [{rectangles: seat.slice(1)}, {rectangles: [...seat, ...seat]},
  {rectangles: seat, vertices: indexed.vertices, faces: indexed.faces},
  {rectangles: [buildRoom().roundedBoxes[0]]}]) {
  assert.throws(() => compileVolumeLaw({...setup, solids: [{id: 'bad', parts: [part]}]}), RangeError);
}
assert.throws(() => createVolumeMaterial({...setup, water: [{id:'bad', rectangles: waterShell, regions: []}]}), RangeError);
console.log({seatVolume: law.volumes.get('seat'), frozenImpulse: impact.responses.get('seat').normalImpulse[1],
  carriedImpulses, restored: true});

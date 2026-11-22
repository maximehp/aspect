import assert from 'node:assert/strict';
import { dielectric, emitterField, medium, transportBetween } from '../src/optical-operations.js';
import { roundedBox } from '../src/rounded-box.js';
import { createVolumeMaterial } from '../src/water/volume-law.js';

function slab(left, right) {
  return {
    vertices: [[left,0,-1], [right,0,-1], [right,1,-1], [left,1,-1],
      [left,0,1], [right,0,1], [right,1,1], [left,1,1]],
    faces: [[0,3,2,1], [4,5,6,7], [0,1,5,4], [3,7,6,2], [0,4,7,3], [1,2,6,5]],
  };
}

let largestError = 0;
function close(actual, expected) {
  const error = Math.abs(actual - expected);
  assert.ok(error < 2e-12, `${actual} vs ${expected}`);
  largestError = Math.max(largestError, error);
}
function closeVector(actual, expected) {
  assert.equal(actual.length, expected.length);
  expected.forEach((v, i) => close(actual[i], v));
}

const setup = { gravity: [0,0,0], density: 1, radius: .5, relaxationTime: Infinity };
const water = createVolumeMaterial({ ...setup, water: [
  { id: 'left', parts: [slab(0,1)], velocity: [-8,1,0] },
  { id: 'right', parts: [slab(2,4)], velocity: [-8,1,0] },
] });
const absorption = [.2,.4,1], incident = [1,2,3];
const material = medium({ absorption, scattering: [0,0,0] });
const region = { geometry: water, material };
const start = [-2,.5,0], end = [6,.5,0];
const transmitted = (length) => incident.map((v, i) => v * Math.exp(-absorption[i] * length));
const beam = (a, b) => transportBetween([region], a, b, incident);
closeVector(beam(start, end), transmitted(3));
closeVector(beam(end, start), transmitted(3));
closeVector(beam([.25,.5,0], [2.25,.5,0]), transmitted(1));
closeVector(beam([1.25,.5,0], [1.75,.5,0]), incident);

// A rounded absorbing/scattering volume overlaps part of each wet span and
// the intervening air. On each constant layer the transport ODE is elementary.
const axes = [[1,0,0], [0,1,0], [0,0,1]];
const scatter = .7, ambient = [5,7,9];
const fog = {
  geometry: roundedBox('fog', [1.5,.5,0], axes, [1,.25,.25], .05),
  material: medium({ scattering: [scatter,scatter,scatter], absorption: [0,0,0] }),
};
const source = { uniform: (weight) => ambient.map(v => 4 * Math.PI * v * weight([0,1,0])) };
const layers = [[.5, true, false], [.5, true, true], [1, false, true],
  [.5, true, true], [1.5, true, false]];
function layersToLight(layers) {
  return layers.reduce((light, [length, wet, foggy]) => light.map((v, i) => {
    const ext = (wet ? absorption[i] : 0) + (foggy ? scatter : 0);
    const transmission = Math.exp(-ext * length);
    return v * transmission + (foggy ? scatter * ambient[i] / ext * (1 - transmission) : 0);
  }), incident);
}
closeVector(transportBetween([region, fog], start, end, incident, source), layersToLight(layers));
closeVector(transportBetween([fog, region], end, start, incident, source), layersToLight([...layers].reverse()));

const [crossing] = water.occupiedIntervals(start, end);
const normalReflectance = ((4/3 - 1) / (4/3 + 1)) ** 2;
for (const normal of [crossing.entryNormal, crossing.exitNormal]) {
  const effect = dielectric([1,0,0], normal, 1, 4/3);
  close(effect.R, normalReflectance);
  close(effect.R + effect.T, 1);
  closeVector(effect.transmitted, [1,0,0]);
}
const theta = Math.PI/3, rising = [Math.sin(theta), Math.cos(theta), 0];
const below = [.5,.95,0], above = below.map((v, i) => v + rising[i] * .25);
const [exiting] = water.occupiedIntervals(below, above);
assert.equal(exiting.entryNormal, null);
closeVector(exiting.exitNormal, [0,1,0]);
const tir = dielectric(rising, exiting.exitNormal, 1, 4/3);
assert.equal(tir.transmitted, null);
close(tir.R, 1);
closeVector(tir.reflected, [rising[0], -rising[1], 0]);

// Use one bound field through the clock advance. Afterward both volumes are
// farther upstream than the original directional-light extent.
const directional = emitterField({ media: [region], emitters: [{ direction: [1,0,0], irradiance: incident }] });
const point = emitterField({ media: [region], emitters: [{ position: start, intensity: incident }] });
closeVector(point(end, () => 1), transmitted(3).map(v => v / 64));
closeVector(directional(end, () => 1), transmitted(3));
const movedEnd = [6,1.5,0];
closeVector(directional(movedEnd, () => 1), incident);
const advance = water.advance(1);
assert.equal(advance.status, 'advanced', advance.reason);
closeVector(directional(movedEnd, () => 1), transmitted(3));
closeVector(directional(end, () => 1), incident);
const restart = createVolumeMaterial(water.snapshot());
const reverseField = emitterField({ media: [{ geometry: restart, material }],
  emitters: [{ direction: [-1,0,0], irradiance: incident }] });
closeVector(reverseField([-12,1.5,0], () => 1), transmitted(3));

// Transport x -> x + y³ for one second. A vertical ray at x = 1 + 1/8
// enters at y = 1/2 through x = 1 + y³ and exits at the flat top y = 1.
const curve = createVolumeMaterial({ ...setup, water: [{ id: 'shear', parts: [slab(0,1)],
  shear: { origin: [0,0,0], coordinate: [0,1,0], velocity: [[0,0,0],[0,0,0],[0,0,0],[1,0,0]] },
}] });
const curvedRegion = [{ geometry: curve, material }];
const bottom = [1.125,-1,0], top = [1.125,2,0];
closeVector(transportBetween(curvedRegion, bottom, top, incident), incident);
const shearStep = curve.advance(1);
assert.equal(shearStep.status, 'advanced', shearStep.reason);
closeVector(transportBetween(curvedRegion, bottom, top, incident), transmitted(.5));
const [curvedHit] = curve.occupiedIntervals(bottom, top);
closeVector(curvedHit.entryNormal, [.8,-.6,0]);
closeVector(curvedHit.exitNormal, [0,1,0]);
const refraction = dielectric([0,1,0], curvedHit.entryNormal, 1, 4/3);
const tangent = [.6,.8,0];
close(refraction.transmitted.reduce((s, v, i) => s + v * tangent[i], 0), .8 / (4/3));
close(refraction.R + refraction.T, 1);
console.log({ separatedWetLength: 3, curvedWetLength: .5, normalReflectance, largestError });

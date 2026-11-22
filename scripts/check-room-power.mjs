// Independent forward transport. At each physical encounter absorption and
// remaining throughput telescope to the power intercepted from the point lamp.
import assert from 'node:assert/strict';
import { buildRoom } from '../src/room.js';
import { sceneGeometry } from '../src/cpu-geometry.js';
import { compilePhysicalField, physicalTrace, evaluatePhysical } from '../research/lighting/physical-field.js';
import { referenceGeometry, dot, advance, scale } from './reference-geometry.mjs';
const N = 262144,
  room = buildRoom({ slats: 1 }),
  field = compilePhysicalField(sceneGeometry(room)),
  { trace } = referenceGeometry(room);
let state = 8347619;
function rand() {
  state ^= state << 13;
  state ^= state >>> 17;
  state ^= state << 5;
  return ((state >>> 0) + 0.5) / 2 ** 32;
}
let hits = 0,
  remaining = 0;
const absorb = [0, 0, 0],
  escape = [0, 0, 0],
  heatSquares = [0, 0, 0];
for (let i = 0; i < N; i++) {
  const z = 2 * rand() - 1,
    theta = 2 * Math.PI * rand(),
    s = Math.sqrt(1 - z * z);
  let d = [s * Math.cos(theta), s * Math.sin(theta), z],
    p = room.lightPosition,
    skip = -1;
  const w = [1, 1, 1],
    absorbed = [0, 0, 0];
  for (let order = 0; ; order++) {
    const [id, t, face] = trace(p, d, skip);
    if (id < 0) {
      if (order) for (let k = 0; k < 3; k++) escape[k] += w[k];
      break;
    }
    if (!order) hits++;
    p = advance(p, d, t);
    skip = id;
    for (let k = 0; k < 3; k++) {
      absorbed[k] += w[k] * (1 - face.color[k]);
      w[k] *= face.color[k];
    }
    if (Math.max(...w) < 1e-10) {
      remaining += Math.max(...w);
      break;
    }
    const sign = dot(face.normal, d) < 0 ? 1 : -1,
      u = rand(),
      a = 2 * Math.PI * rand();
    d = advance(
      advance(scale(face.tangent, Math.sqrt(u) * Math.cos(a)), face.bitangent, Math.sqrt(u) * Math.sin(a)),
      face.normal,
      sign * Math.sqrt(1 - u),
    );
  }
  for (let k = 0; k < 3; k++) {
    absorb[k] += absorbed[k];
    heatSquares[k] += absorbed[k] ** 2;
  }
}
const scalePower = room.lampRGB.map((v) => (4 * Math.PI * v) / N),
  power = field.power[field.topology.exterior],
  p = hits / N,
  steradians = 4 * Math.PI * p,
  se = 4 * Math.PI * Math.sqrt((p * (1 - p)) / (N - 1));
assert(steradians >= power.lampSteradians[0] - 5 * se && steradians <= power.lampSteradians[1] + 5 * se);
const absorbed = absorb.map((v, k) => v * scalePower[k]),
  escaped = escape.map((v, k) => v * scalePower[k]),
  fraction = absorbed.map((v, k) => v + escaped[k]);
assert(fraction.every((v, k) => Math.abs(v - hits * scalePower[k]) < 1e-7));
const ceiling = compilePhysicalField(sceneGeometry(buildRoom({ slats: 1, illumination: 'ceiling' })));
const ce = ceiling.power[ceiling.topology.exterior],
  area = 2 * 6.8 * 8.9;
const authored = [0.42, 0.3, 0.38].map((v, k) => area * (v + ([0.003, 0.004, 0.002][k] * 4.45 ** 2) / 3));
assert(ce.input.every((rgb) => rgb.every((v, k) => Math.abs(v - authored[k]) < 1e-11)));
// Illuminate both enclosed legs with a varying floor source. Even though
// the pointwise solution varies, the whole-room compiler eliminates every
// reflection in its area integral when the chamber's albedo is uniform.
const edited = structuredClone(room),
  rho = [0.5, 0.625, 0.75];
edited.lampRGB = [0, 0, 0];
for (const s of [...edited.rectangles, ...edited.roundedBoxes]) s.color = rho;
edited.rectangles[0].emission = [
  { powers: [0, 0, 0], rgb: [0.4, 0.4, 0.4] },
  { powers: [1, 0, 0], rgb: [0.03, 0.03, 0.03] },
  { powers: [0, 0, 2], rgb: [0.01, 0.01, 0.01] },
];
const litField = compilePhysicalField(sceneGeometry(edited)),
  oracle = referenceGeometry(edited);
const sealed = [];
for (const prefix of ['bench-left-leg', 'bench-right-leg']) {
  const walls = edited.rectangles.filter((s) => s.id.startsWith(prefix)),
    left = walls.find((s) => s.id.endsWith('left')),
    right = walls.find((s) => s.id.endsWith('right')),
    front = walls.find((s) => s.id.endsWith('front')),
    back = walls.find((s) => s.id.endsWith('back'));
  const center = [
    (left.center[0] + right.center[0]) / 2,
    left.center[1],
    (front.center[2] + back.center[2]) / 2,
  ];
  const size = [right.center[0] - left.center[0], 2 * left.center[1], front.center[2] - back.center[2]];
  const areas = size.map((_, i) => size[(i + 1) % 3] * size[(i + 2) % 3]),
    area = 2 * areas.reduce((a, b) => a + b, 0);
  const floor = [center[0], 0, center[2]],
    id = physicalTrace(litField, 0, floor, [0, 1, 0])[0];
  const equilibrium = litField.power[id].integratedEquilibrium;
  const mean = equilibrium.map((q) => q.outgoing[0] / area);
  const expected =
    areas[1] *
    (0.4 + 0.03 * center[0] + 0.01 * ((center[2] - edited.rectangles[0].center[2]) ** 2 + size[2] ** 2 / 12));
  assert(mean.every((v, k) => Math.abs(v - expected / ((1 - rho[k]) * area)) < 1e-12));
  const samples = 65536,
    total = [0, 0, 0],
    squares = [0, 0, 0];
  for (let i = 0; i < samples; i++) {
    let choice = rand() * area,
      axis = 0;
    while (axis < 2 && choice >= 2 * areas[axis]) choice -= 2 * areas[axis++];
    let normal = [0, 0, 0];
    normal[axis] = choice >= areas[axis] ? -1 : 1;
    let point = center.map((v, k) => v + size[k] * (k === axis ? -normal[axis] / 2 : rand() - 0.5));
    let name =
      axis === 0
        ? normal[0] > 0
          ? left.id
          : right.id
        : axis === 2
          ? normal[2] > 0
            ? back.id
            : front.id
          : normal[1] > 0
            ? 'floor'
            : 'bench-seat-bottom';
    let owner = edited.rectangles.findIndex((s) => s.id === name),
      face = oracle.faces[owner],
      weight = [1, 1, 1],
      energy = [0, 0, 0];
    for (;;) {
      if (owner === 0) {
        const E = 0.4 + 0.03 * point[0] + 0.01 * (point[2] - edited.rectangles[0].center[2]) ** 2;
        for (let k = 0; k < 3; k++) energy[k] += weight[k] * E;
      }
      for (let k = 0; k < 3; k++) weight[k] *= rho[k];
      // Unbiased termination only in the independent path calculation.
      if (rand() >= 0.8) break;
      for (let k = 0; k < 3; k++) weight[k] /= 0.8;
      const u = rand(),
        angle = 2 * Math.PI * rand(),
        dir = advance(
          advance(
            scale(face.tangent, Math.sqrt(u) * Math.cos(angle)),
            face.bitangent,
            Math.sqrt(u) * Math.sin(angle),
          ),
          normal,
          Math.sqrt(1 - u),
        );
      const [next, t, f] = oracle.trace(point, dir, owner);
      assert(next >= 0);
      point = advance(point, dir, t);
      owner = next;
      face = f;
      normal = scale(f.normal, dot(dir, f.normal) < 0 ? 1 : -1);
    }
    for (let k = 0; k < 3; k++) {
      total[k] += energy[k] / samples;
      squares[k] += energy[k] ** 2 / samples;
    }
  }
  const se = total.map((v, k) => Math.sqrt(Math.max(0, squares[k] - v * v) / (samples - 1)));
  assert(total.every((v, k) => Math.abs(v - mean[k]) < 5 * se[k]));
  sealed.push({
    prefix,
    area,
    mean,
    reference: total,
    standardError: se,
    paths: samples,
    floorPoint: evaluatePhysical(litField, 0, floor, [0, 1, 0]),
  });
}
console.log(
  JSON.stringify(
    {
      illuminatedSealedChambers: sealed,
      paths: N,
      hits,
      geometricLampSteradians: power.lampSteradians,
      referenceSteradians: steradians,
      standardError: se,
      physicalInput: power.input,
      referenceAbsorbed: absorbed,
      referenceEscapedAfterInterception: escaped,
      referenceBalance: fraction,
      absorptionStandardError: heatSquares.map(
        (v, k) => 4 * Math.PI * room.lampRGB[k] * Math.sqrt((v / N - (absorb[k] / N) ** 2) / (N - 1)),
      ),
      unassignedProbabilityUpper: remaining / N,
      ceilingPower: ce.input,
      independentCeilingPower: authored,
    },
    null,
    2,
  ),
);

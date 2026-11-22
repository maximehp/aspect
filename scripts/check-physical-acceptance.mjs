// Numerical integrations and ray queries in this file are independent oracles.
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { buildRoom } from '../src/room.js';
import { sceneGeometry, dot, cross, sub, unit } from '../src/cpu-geometry.js';
import { compilePhysicalField, evaluatePhysical, transportDensityAt } from '../research/lighting/physical-field.js';
import { obstructed } from '../src/optical-incidence.js';
import { projectedFillet, apertureMeasures, jointLampAperture } from '../src/conic-aperture.js';
import { roundedBox } from '../src/rounded-box.js';
import { at, cosineMeasure } from '../src/angular-aperture.js';
import { extremalReturn } from '../src/equilibrium-comparison.js';
import { referenceGeometry } from './reference-geometry.mjs';
import { prepareSettledField, settledRadiance, settledTransferDensity } from '../src/settled-field.js';
import { compileSurfaceLight } from '../research/lighting/compile-surface-light.js';
import { surfaceLight } from '../research/lighting/surface-light.js';
const black = [0, 0, 0],
  up = [0, 1, 0],
  white = [1, 1, 1];
const field = (room) => compilePhysicalField(sceneGeometry(room));
const sheet = (id, center, axisU, axisV, color, emission) => ({
  id,
  center,
  axisU,
  axisV,
  color,
  ...(emission ? { emission } : {}),
});
const receiver = sheet('receiver', [0, 0, 0], [4, 0, 0], [0, 0, 4], [0.5, 0.75, 0.875]);
const make = (rectangles) => ({ rectangles, roundedBoxes: [], lightPosition: [-3, 4, 2], lampRGB: black });
const compact = (f) => ({
  domains: f.domains,
  direct: f.direct,
  lower: f.lower,
  upper: f.upper,
  settled: f.settled,
});
function probe(room, x, z, layout) {
  const center = [0.5 + x / 6.8, 0.5 + (z - 0.05) / 8.9],
    d = 0.0001;
  const region = [center[0] - d, center[0] + d, center[1] - d, center[1] + d];
  const result = JSON.parse(
    execFileSync(
      process.execPath,
      [
        'scripts/probe-light.mjs',
        'floor',
        '0',
        '0',
        'back',
        '24',
        '131072',
        JSON.stringify({ slats: 1, layout }),
        JSON.stringify({ region }),
      ],
      { encoding: 'utf8' },
    ),
  );
  return { region, paths: 131072, indirect: result.reference, standardError: result.standardError };
}
const bench = [];
for (const layout of ['studio', 'alternate']) {
  const room = buildRoom({ layout, slats: 1 }),
    f = field(room),
    x = layout === 'studio' ? -0.4 : 1.05,
    z = layout === 'studio' ? -1.62 : -0.68;
  const candidate = compileSurfaceLight(f.pose);
  const points = [];
  for (const offset of [-0.85, 0, 0.85]) {
    const p = [x + offset, 0, z],
      light = evaluatePhysical(f, 0, p, up);
    const oracle = probe(room, p[0], z, layout);
    if (offset) {
      assert(light.settled && light.upper.every((v) => v === 0));
      assert(oracle.indirect.every((v) => v === 0));
    } else {
      assert(light.indirectLower[0] > 0 && oracle.indirect[0] > 0);
    }
    const researched = surfaceLight(candidate, 0, p, up);
    if (offset) assert(researched.settled && researched.color.every((x) => x === 0));
    else assert(surfaceLight(candidate, 0, p, up, 'indirect').color[0] > 0);
    points.push({ p, ...compact(light), candidate: researched, oracle });
  }
  const edited = structuredClone(room),
    wall = edited.rectangles.find((s) => s.id === 'bench-left-leg-front');
  wall.center[1] += 5e-9;
  wall.axisV = wall.axisV.slice();
  wall.axisV[1] -= 5e-9;
  const gap = field(edited),
    opened = evaluatePhysical(gap, 0, [x - 0.85, 0, z], up);
  assert.equal(gap.topology.components, f.topology.components - 1);
  assert(opened.upper[0] > 0 && !opened.settled);
  const edge = room.rectangles.find((s) => s.id === 'bench-left-leg-left').center;
  const onEdge = evaluatePhysical(f, 0, [edge[0], 0, z], up);
  assert(onEdge.domains.length === 2 && !onEdge.settled && onEdge.lower[0] === 0);
  bench.push({
    layout,
    onEdge: compact(onEdge),
    components: f.topology.components,
    incidenceCells: f.topology.cellCount,
    points,
    openedAtTenNanometres: compact(opened),
  });
}
// A genuinely recirculating closed room with different reflectances on each
// wall. For E_i=(1-rho_i)C, the same C solves every physical surface equation.
const C = [0.5, 0.25, 1],
  cube = [];
for (let d = 0; d < 3; d++)
  for (const sign of [-1, 1]) {
    const axis = (i) => [0, 1, 2].map((k) => +(i === k)),
      center = axis(d).map((x) => x * sign);
    const rho = [0.25, 0.5, 0.75].map((_, k) => [0.25, 0.5, 0.75][(cube.length + k) % 3]);
    cube.push(
      sheet('wall' + cube.length, center, axis((d + 1) % 3), axis((d + 2) % 3), rho, [
        { powers: [0, 0, 0], rgb: C.map((v, k) => (1 - rho[k]) * v) },
      ]),
    );
  }
const cubeRoom = make(cube),
  enclosure = field(cubeRoom),
  publishedCube = prepareSettledField(enclosure.pose),
  cubeResults = cube.map((s, i) => {
    const light = evaluatePhysical(
      enclosure,
      i,
      s.center,
      s.center.map((x) => -x),
    );
    assert(light.settled);
    assert.deepEqual(light.lower, C);
    assert(publishedCube.published);
    assert.deepEqual(
      settledRadiance(
        publishedCube,
        i,
        s.center,
        s.center.map((x) => -x),
      ),
      C,
    );
    return compact(light);
  });
// Independent midpoint area integration with explicit finite segment visibility.
function areaReference(room, p, n, N) {
  const s = room.rectangles[1],
    { trace } = referenceGeometry(room),
    normal = unit(cross(s.axisU, s.axisV)),
    area = 4 * Math.hypot(...cross(s.axisU, s.axisV)),
    sum = [0, 0, 0];
  for (let i = 0; i < N; i++)
    for (let j = 0; j < N; j++) {
      const q = s.center.map(
        (v, k) => v + ((2 * (i + 0.5)) / N - 1) * s.axisU[k] + ((2 * (j + 0.5)) / N - 1) * s.axisV[k],
      );
      const d = sub(q, p),
        r2 = dot(d, d);
      if (trace(p, d, 0, true)) continue;
      const weight =
        (area * Math.max(0, dot(n, d)) * Math.abs(dot(normal, d))) / (Math.PI * r2 * r2 * N * N);
      for (const term of s.emission) {
        const value = term.powers.reduce((v, pow, k) => v * (q[k] - s.center[k]) ** pow, 1);
        for (let k = 0; k < 3; k++) sum[k] += weight * value * term.rgb[k] * room.rectangles[0].color[k];
      }
    }
  return sum;
}
const radiating = sheet('emitter', [0, 2, 0], [0.5, 0, 0], [0, 0, 0.5], black, [
  { powers: [0, 0, 0], rgb: white },
]);
const panel = sheet('blocker', [0, 1, 0], [0.375, 0, 0], [0, 0, 1], black),
  room = make([receiver, radiating, panel]),
  pen = field(room);
const publishedPen = prepareSettledField(pen.pose);
assert(publishedPen.published);
const penumbra = [0, 0.375, 0.75, 1, 1.5].map((x) => {
  const p = [x, 0, 0],
    light = evaluatePhysical(pen, 0, p, up),
    reference = areaReference(room, p, up, 256);
  assert(light.settled);
  assert(light.lower.every((v, k) => Math.abs(v - reference[k]) < 2e-7));
  const published = settledRadiance(publishedPen, 0, p, up);
  assert(published.every((v, k) => Math.abs(v - reference[k]) < 2e-7));
  return { x, radiance: light.lower, published, independent: reference };
});
const testSource = { owner: 0, p: [0.75, 0, 0], n: up },
  testReceiver = { owner: 1, p: [0.5, 2, 0], n: [0, -1, 0] };
const density = settledTransferDensity(publishedPen, testReceiver, testSource);
assert(density[0] > 0);
assert.equal(penumbra[0].radiance[0], 0);
assert(penumbra[1].radiance[0] > 0);
const tilted = make([
  receiver,
  {
    ...radiating,
    axisU: [0.8, 0.3, 0.1],
    axisV: [-0.12, 0.2, 0.65],
    emission: [
      { powers: [0, 0, 0], rgb: [1, 0.6, 0.9] },
      { powers: [1, 1, 1], rgb: [0.5, -0.7, 0.8] },
      { powers: [2, 0, 0], rgb: [0.4, 0.7, -0.1] },
      { powers: [0, 0, 3], rgb: [-0.6, 0.4, 0.5] },
    ],
  },
]);
const tField = field(tilted);
const cubic = [
  [-0.34, 0, -0.8],
  [0.9, 0, 0.2],
].map((p) => {
  const v = evaluatePhysical(tField, 0, p, up),
    r = areaReference(tilted, p, up, 512);
  assert(v.settled && v.lower.every((x, k) => Math.abs(x - r[k]) < 3e-7));
  return { p, value: v.lower, reference: r };
});
// The centered spherical occluder subtends a cap with normalized cosine
// measure r²/d². This checks the complete penumbra integral on a curved solid.
const sphereRoom = make([receiver, radiating]);
sphereRoom.roundedBoxes = [
  roundedBox(
    'ball',
    [0, 1, 0],
    [
      [1, 0, 0],
      [0, 1, 0],
      [0, 0, 1],
    ],
    [0.2, 0.2, 0.2],
    0.2,
    black,
  ),
];
const sphere = evaluatePhysical(field(sphereRoom), 0, [0, 0, 0], up);
const squareUV = [
  [-1, -1],
  [1, -1],
  [1, 1],
  [-1, 1],
];
const sphereExpected = receiver.color.map(
  (v) => v * (cosineMeasure([0, 0, 0], up, radiating, squareUV) - 0.04),
);
assert(!sphere.settled && sphere.lower.every((x, k) => Math.abs(x - sphereExpected[k]) < 1e-12));
const nodes = [
  0.09501250983763744, 0.2816035507792589, 0.4580167776572274, 0.6178762444026438, 0.755404408355003,
  0.8656312023878318, 0.9445750230732326, 0.9894009349916499,
];
const weights = [
  0.1894506104550685, 0.1826034150449236, 0.16915651939500254, 0.14959598881657673, 0.12462897125553387,
  0.09515851168249278, 0.06225352393864789, 0.027152459411754095,
];
function quad(f, a, b) {
  let s = 0;
  for (let j = 0; j < nodes.length; j++) {
    const c = (a + b) / 2,
      h = (b - a) / 2;
    s += h * weights[j] * (f(c - h * nodes[j]) + f(c + h * nodes[j]));
  }
  return s;
}

function curvedSourceReference(room, p, n) {
  const face = room.rectangles[1],
    trace = referenceGeometry({ ...room, rectangles: [] }).trace;
  const area = Math.hypot(...cross(face.axisU, face.axisV)),
    N = unit(cross(face.axisU, face.axisV)),
    out = [0, 0, 0];
  const blocked = (u, v) => trace(p, sub(at(face, u, v), p), -1, true);
  function row(v) {
    const cuts = [-1];
    let prev = blocked(-1, v);
    for (let i = 1; i <= 256; i++) {
      const u = -1 + (2 * i) / 256,
        here = blocked(u, v);
      if (prev !== here) {
        let a = u - 2 / 256,
          b = u;
        for (let k = 0; k < 38; k++) {
          const m = (a + b) / 2;
          if (blocked(m, v) === here) b = m;
          else a = m;
        }
        cuts.push((a + b) / 2);
      }
      prev = here;
    }
    cuts.push(1);
    const result = [0, 0, 0];
    for (let i = 1; i < cuts.length; i++) {
      const a = cuts[i - 1],
        b = cuts[i];
      if (blocked((a + b) / 2, v)) continue;
      for (let k = 0; k < 3; k++)
        result[k] += quad(
          (u) => {
            const q = at(face, u, v),
              d = sub(q, p),
              r2 = dot(d, d),
              offset = sub(q, face.center);
            const E = face.emission.reduce(
              (s, t) => s + t.rgb[k] * t.powers.reduce((v, n, j) => v * offset[j] ** n, 1),
              0,
            );
            return (
              (E * room.rectangles[0].color[k] * area * Math.max(0, dot(n, d)) * Math.abs(dot(N, d))) /
              (Math.PI * r2 * r2)
            );
          },
          a,
          b,
        );
    }
    return result;
  }
  // A silhouette may end in a horizontal generator of finite length.
  // Locate jumps of the row support independently before Gaussian integration.
  const active = (v) => {
    for (let i = 0; i <= 256; i++) if (blocked(-1 + i / 128, v)) return true;
    return false;
  };
  const events = [-1];
  let previous = active(-1);
  for (let i = 1; i <= 96; i++) {
    const v = -1 + (2 * i) / 96,
      here = active(v);
    if (here !== previous) {
      let a = v - 2 / 96,
        b = v;
      for (let j = 0; j < 42; j++) {
        const m = (a + b) / 2;
        if (active(m) === here) b = m;
        else a = m;
      }
      events.push((a + b) / 2);
    }
    previous = here;
  }
  events.push(1);
  for (let i = 1; i < events.length; i++) {
    const a = events[i - 1],
      b = events[i],
      count = Math.max(1, Math.ceil((b - a) * 96)),
      h = (b - a) / (2 * count);
    for (let j = 0; j < count; j++)
      for (let k = 0; k < nodes.length; k++)
        for (const sign of [-1, 1]) {
          const v = a + h * (2 * j + 1 + sign * nodes[k]),
            r = row(v);
          for (let c = 0; c < 3; c++) out[c] += r[c] * weights[k] * h;
        }
  }
  return out;
}
const dualRoom = make([receiver, { ...radiating, axisU: [1, 0, 0], axisV: [0, 0, 1] }]);
dualRoom.roundedBoxes = [-0.1, 0.13].map((x, i) =>
  roundedBox(
    'sphere' + i,
    [x, 1, i * 0.045],
    [
      [1, 0, 0],
      [0, 1, 0],
      [0, 0, 1],
    ],
    [0.19, 0.19, 0.19],
    0.19,
    black,
  ),
);
const dual = evaluatePhysical(field(dualRoom), 0, [0, 0, 0], up);
const dualReference = areaReference(dualRoom, [0, 0, 0], up, 1024);
assert(!dual.settled && dual.lower.every((x, k) => Math.abs(x - dualReference[k]) < 1e-5));
const patternRoom = make([
  receiver,
  {
    ...dualRoom.rectangles[1],
    emission: [
      { powers: [0, 0, 0], rgb: [1, 0.8, 0.9] },
      { powers: [1, 0, 2], rgb: [0.4, 0.3, -0.5] },
      { powers: [2, 0, 0], rgb: [0.25, -0.2, 0.1] },
    ],
  },
]);
patternRoom.roundedBoxes = [
  roundedBox(
    'curved screen',
    [0.19, 1, 0.1],
    [
      [1, 0, 0],
      [0, 1, 0],
      [0, 0, 1],
    ],
    [0.23, 0.12, 0.32],
    0.08,
    black,
  ),
];
const pattern = field(patternRoom),
  curvedCubic = [];
for (const p of [
  [0, 0, 0],
  [0.4, 0, 0.2],
  [-0.7, 0, 0.5],
  [1, 0, 0],
]) {
  const light = evaluatePhysical(pattern, 0, p, up),
    reference = curvedSourceReference(patternRoom, p, up);
  curvedCubic.push({ p, settled: light.settled, lower: light.lower, upper: light.upper, reference });
  assert(light.lower.every((x, k) => x <= reference[k] + 7e-7 && light.upper[k] >= reference[k] - 7e-7));
}
assert(curvedCubic.every((v) => !v.settled));
function integratedSlat(room) {
  const face = room.rectangles[0],
    observer = [0.3, 3.7, -1.4],
    n = unit([0.12, -1, 0.02]),
    clip = projectedFillet(face, room.roundedBoxes[0], room.lightPosition);
  const u0 = -0.59,
    u1 = -0.13,
    v0 = -0.18,
    v1 = 0.02,
    poly = [
      [u0, v0],
      [u1, v0],
      [u1, v1],
      [u0, v1],
    ];
  const measured = apertureMeasures(observer, n, face, poly, [clip], room.lightPosition),
    contour = measured.cosine;
  const trace = referenceGeometry({ ...room, rectangles: [] }).trace;
  // Independent horizontal cross sections of the true rounded solid, then
  // Gaussian integration of the remaining smooth Lambertian density.
  const area = Math.hypot(...cross(face.axisU, face.axisV));
  function row(v, quantity) {
    const blocked = (u) => {
      const q = at(face, u, v);
      return trace(q, sub(room.lightPosition, q), -1, true);
    };
    const density = (u) => {
      const q = at(face, u, v),
        d = sub(q, observer),
        l = sub(q, room.lightPosition);
      const lamp = room.lightPosition[1] / Math.hypot(...l) ** 3,
        receive = (dot(n, d) * observer[1]) / (Math.PI * dot(d, d) ** 2);
      return (
        area *
        (quantity === 0
          ? receive
          : quantity === 1
            ? lamp
            : quantity === 2
              ? 1
              : quantity === 3
                ? receive * lamp
                : observer[1] / Math.hypot(...d) ** 3)
      );
    };
    let was = blocked(u0),
      cuts = [u0];
    for (let i = 1; i <= 384; i++) {
      const u = u0 + ((u1 - u0) * i) / 384,
        now = blocked(u);
      if (was !== now) {
        let a = u - (u1 - u0) / 384,
          b = u;
        for (let j = 0; j < 40; j++) {
          const m = (a + b) / 2;
          if (blocked(m) === now) b = m;
          else a = m;
        }
        cuts.push((a + b) / 2);
      }
      was = now;
    }
    cuts.push(u1);
    let result = 0;
    for (let j = 1; j < cuts.length; j++)
      if (!blocked((cuts[j] + cuts[j - 1]) / 2)) result += quad(density, cuts[j - 1], cuts[j]);
    return result;
  }
  const integrate = (quantity, intervals = 256) =>
    Array.from({ length: intervals }, (_, i) =>
      quad(
        (v) => row(v, quantity),
        v0 + ((v1 - v0) * i) / intervals,
        v0 + ((v1 - v0) * (i + 1)) / intervals,
      ),
    ).reduce((a, b) => a + b, 0);
  const reference = integrate(0),
    solidAngle = integrate(1),
    visibleArea = integrate(2),
    joint = integrate(3);
  const otherSolidAngle = apertureMeasures(observer, n, face, poly, [clip], observer).solidAngle,
    otherAngleCoarse = integrate(4),
    referenceOtherAngle = integrate(4, 1024);
  assert(
    Math.abs(otherSolidAngle - referenceOtherAngle) < 1e-8,
    JSON.stringify({ otherSolidAngle, otherAngleCoarse, referenceOtherAngle }),
  );
  assert(!measured.certified && contour.every(x=>Math.abs(x-reference)<1e-8));
  assert(Math.abs(measured.solidAngle - solidAngle) < 1e-8 && Math.abs(measured.area - visibleArea) < 4e-7);
  const jointValue = jointLampAperture(observer, n, face, poly, [clip], room.lightPosition, 1e-8);
  const fineJoint = integrate(3, 1024);
  assert(
    jointValue.order > 0 &&
      jointValue.upper - jointValue.lower < 1e-10 &&
      Math.abs(fineJoint - jointValue.value) < 1.5e-10,
  );
  const world = poly.map(([u, v]) => at(face, u, v)),
    minLamp =
      room.lightPosition[1] / Math.max(...world.map((q) => Math.hypot(...sub(q, room.lightPosition)))) ** 3;
  const minKernel =
    (observer[1] * Math.min(...world.map((q) => dot(n, sub(q, observer))))) /
    (Math.PI * Math.max(...world.map((q) => Math.hypot(...sub(q, observer)))) ** 4);
  const floor = contour[0] * minLamp + minKernel * (measured.solidAngle - minLamp * measured.area);
  assert(floor <= joint && floor > contour[0] * minLamp);
  return {
    observer,
    normal: n,
    sourceUV: poly,
    clear: cosineMeasure(observer, n, face, poly),
    physicalShadowMeasure: contour[0],
    reference,
    lampSolidAngle: measured.solidAngle,
    referenceSolidAngle: solidAngle,
    area: measured.area,
    referenceArea: visibleArea,
    otherSolidAngle,
    otherAngleCoarse,
    referenceOtherAngle,
    jointLower: floor,
    independentWeightedTransfer: joint,
    jointValue,
    fineJoint,
  };
}
// Independent finite-state optimal-return calculation for the comparison
// theorem only. The renderer uses its closed pair formula in every chamber.
const comparison = [];
for (const count of [2, 5, 13]) {
  const owners = Array.from({ length: count }, (_, i) => i);
  const source = (i) => (1 + ((17 * i + 3) % 23)) / 11,
    rho = (i) => ((13 * i + 5) % 19) / 20;
  for (const maximum of [false, true])
    for (const escape of [false, true]) {
      const exact = extremalReturn(owners, source, rho, maximum, escape);
      let v = owners.map(() => 0);
      const pick = maximum ? Math.max : Math.min;
      for (let i = 0; i < 500; i++)
        v = owners.map(
          (j) => source(j) + rho(j) * pick(...v.filter((_, k) => k !== j), ...(escape ? [0] : [])),
        );
      const defect = Math.max(...v.map((x, k) => Math.abs(x - exact.outgoing.get(k))));
      assert(defect < 2e-13);
      comparison.push({ count, maximum, escape, defect });
    }
}
const slats = [];
for (const degrees of [24, -46]) {
  const room = buildRoom({ slats: 1, angle: (degrees * Math.PI) / 180 }),
    f = field(room),
    ref = referenceGeometry(room);
  const clear = referenceGeometry({ ...room, roundedBoxes: [] });
  let state = 18213,
    checks = 0,
    disagreements = 0;
  function rand() {
    state = (Math.imul(state, 1664525) + 1013904223) >>> 0;
    return state / 2 ** 32;
  }
  for (const [i, s] of room.rectangles.entries())
    for (let j = 0; j < 500; j++) {
      const p = at(s, rand() * 2 - 1, rand() * 2 - 1),
        d = sub(room.lightPosition, p);
      if (obstructed(f.shadows, p, f.pose.authoredToSurface[i]) !== ref.trace(p, d, i, true)) disagreements++;
      checks++;
    }
  assert.equal(disagreements, 0);
  // Locate a physical slat transition on the floor using only the independent
  // reference, then query the two sides as actual emitters toward a second wall.
  let pair;
  for (let z = -4.2; z < 4.4 && !pair; z += 0.17) {
    let previous;
    for (let x = -3.35; x < 3.36; x += 0.05) {
      const p = [x, 0, z],
        d = sub(room.lightPosition, p),
        blocked = ref.trace(p, d, 0, true);
      const open = !clear.trace(p, d, 0, true);
      if (open && previous?.open && blocked !== previous.blocked) {
        let a = previous.p[0],
          b = x;
        for (let j = 0; j < 33; j++) {
          const m = (a + b) / 2,
            q = [m, 0, z];
          if (ref.trace(q, sub(room.lightPosition, q), 0, true) === blocked) b = m;
          else a = m;
        }
        pair = [
          [a - 1e-5, 0, z],
          [b + 1e-5, 0, z],
        ];
        break;
      }
      previous = { open, p, blocked };
    }
  }
  assert(pair);
  const candidate = compileSurfaceLight(f.pose);
  let transferred;
  for (const [i, s] of room.rectangles.entries()) {
    if (!i) continue;
    const v = unit(cross(s.axisU, s.axisV)),
      n = dot(v, sub(pair[0], s.center)) > 0 ? v : v.map((x) => -x);
    const receiver = { owner: f.pose.authoredToSurface[i], p: s.center, n };
    const values = pair.map((p) => transportDensityAt(f, receiver, { owner: 0, p, n: up }));
    if (!values.every((v) => v.kernel > 0)) continue;
    assert(values.some((v) => v.direct[0] === 0) && values.some((v) => v.direct[0] > 0));
    const compiledDensity = pair.map((p, j) =>
      surfaceLight(candidate, 0, p, up, 'direct').color.map((x) => x * values[j].kernel),
    );
    assert(compiledDensity.every((v, j) => v.every((x, k) => Math.abs(x - values[j].direct[k]) < 1e-12)));
    transferred = { receiver: s.id, values, compiledDirectDensity: compiledDensity };
    break;
  }
  assert(transferred);
  slats.push({
    degrees,
    integratedFloorToCeiling: integratedSlat(room),
    checks,
    disagreements,
    floorBoundary: pair,
    differentialTransfer: transferred,
  });
}
console.log(
  JSON.stringify(
    {
      comparison,
      bench,
      cubeResults,
      penumbra,
      sphere: { calculated: sphere.lower, expected: sphereExpected },
      overlappingConics: { calculated: dual.lower, reference: dualReference },
      cubic,
      curvedCubic,
      slats,
    },
    null,
    2,
  ),
);

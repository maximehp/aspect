// Independent cosine-law launches test the angular inequalities on the whole
// room. These launches never supply light values to the field compiler.
import assert from 'node:assert/strict';
import { buildRoom } from '../src/room.js';
import { sceneGeometry, dot, sub } from '../src/cpu-geometry.js';
import { compilePhysicalField, evaluatePhysical } from '../research/lighting/physical-field.js';
import { sidedCapacity } from '../src/transport-support.js';
import { boundarySectors } from '../src/boundary-measure.js';
import { at } from '../src/angular-aperture.js';
import { referenceGeometry } from './reference-geometry.mjs';
import { roundedBox } from '../src/rounded-box.js';
import { extremalReturn, geometricCeiling } from '../src/equilibrium-comparison.js';

let seed = 982467;
function random() {
  seed = (Math.imul(1664525, seed) + 1013904223) >>> 0;
  return (seed + 0.5) / 2 ** 32;
}
function inventory(edits) {
  const room = buildRoom(edits),
    pose = sceneGeometry(room),
    field = compilePhysicalField(pose),
    support = field.supports,
    sideCaps = sidedCapacity(support, field.topology.halfspaceOwners);
  const oracle = referenceGeometry(room),
    N = 4096;
  const counts = { separated: 0, coplanar: 0, possibleContact: 0 };
  let minimumGap = Infinity,
    tests = 0,
    rays = 0,
    largestExcess = 0;
  for (const [i, row] of support.pairs.entries())
    for (let j = 0; j < i; j++) {
      const { maxDensity, gap } = row[j];
      if (maxDensity === 0) counts.coplanar++;
      else if (gap > 0) {
        counts.separated++;
        minimumGap = Math.min(minimumGap, gap);
      } else counts.possibleContact++;
    }
  for (const [i, s] of oracle.faces.entries())
    for (const sign of [-1, 1]) {
      const owner = pose.authoredToSurface[i],
        p = at(s, 0.13, -0.27),
        hits = new Uint32Array(pose.shapes.length),
        sideHits = new Uint32Array(2 * pose.shapes.length);
      for (let k = 0; k < N; k++) {
        const u = random(),
          theta = 2 * Math.PI * random();
        const d = s.normal.map(
          (v, j) =>
            sign * Math.sqrt(1 - u) * v +
            Math.sqrt(u) * (s.tangent[j] * Math.cos(theta) + s.bitangent[j] * Math.sin(theta)),
        );
        const [j, t] = oracle.trace(p, d, i);
        if (j < 0) continue;
        const dest = pose.authoredToSurface[j];
        assert(t + 1e-9 >= support.pairs[owner][dest].gap);
        hits[dest]++;
        sideHits[2 * dest + (j < oracle.faces.length && dot(oracle.faces[j].normal, d) > 0 ? 1 : 0)]++;
      }
      rays += N;
      for (const [j, h] of sideHits.entries()) {
        const cap = sideCaps[2 * owner + (sign < 0 ? 1 : 0)][j],
          excess = h / N - cap;
        assert(excess <= 6 * Math.sqrt((cap * (1 - cap)) / N) + 2 / N);
        if (!cap) assert(h === 0);
      }
      for (const [j, h] of hits.entries()) {
        const cap = support.capacity[owner][j],
          outside = h / N - cap;
        const se = Math.sqrt((cap * (1 - cap)) / N);
        assert(outside <= 6 * se + 2 / N);
        largestExcess = Math.max(largestExcess, outside);
        tests++;
      }
    }
  return {
    edits,
    owners: pose.shapes.length,
    unorderedPairs: counts,
    minimumGap,
    cosineLaunches: rays,
    angularComparisons: tests,
    orientedAngularComparisons: 2 * tests,
    largestExcess,
    sourceDomain: field.domains[field.topology.exterior].high.map((q) => ({
      upper: q.global,
      policies: q.policies,
    })),
  };
}
function permutations(v) {
  return v.length ? v.flatMap((x) => permutations(v.filter((y) => x !== y)).map((p) => [x, ...p])) : [[]];
}
const orderings = permutations([0, 1, 2, 3, 4]),
  systems = [];
for (let trial = 0; trial < 6; trial++) {
  const owners = [0, 1, 2, 3, 4],
    source = owners.map(() => random() * 3),
    rho = owners.map(() => random());
  const cap = owners.map((i) => owners.map((j) => (i === j ? 0 : random() * 0.8)));
  const coarse = extremalReturn(
    owners,
    (i) => source[i],
    (i) => rho[i],
    true,
    true,
  );
  const solved = geometricCeiling(
    owners,
    (i) => source[i],
    (i) => rho[i],
    cap,
    coarse,
  );
  let residual = 0;
  for (const i of owners) {
    // Enumerate all vertices of the angular allocation polytope, independently
    // of the renderer's sort and policy solve. Positive values favor full mass.
    const incoming = Math.max(
      ...orderings.map((order) => {
        let left = 1,
          s = 0;
        for (const j of order) {
          const use = Math.min(left, cap[i][j]);
          left -= use;
          s += use * solved.outgoing.get(j);
        }
        return s;
      }),
    );
    const defect = solved.outgoing.get(i) - source[i] - rho[i] * incoming;
    assert(defect >= -1e-12 && defect < 1e-9);
    residual = Math.max(residual, Math.abs(defect));
  }
  systems.push({ orderings: orderings.length, policies: solved.policies, residual });
}
const rgb = [1, 1, 1],
  axes = [
    [1, 0, 0],
    [0, 1, 0],
    [0, 0, 1],
  ];
const sheet = (id, y) => ({ id, center: [0, y, 0], axisU: [1, 0, 0], axisV: [0, 0, 1], color: rgb });
const base = {
  rectangles: [sheet('floor', 0), sheet('ceiling', 8)],
  roundedBoxes: [],
  lightPosition: [0, 4, 0],
  lampRGB: [0, 0, 0],
};
const white = compilePhysicalField(sceneGeometry(base)),
  whiteOff = evaluatePhysical(white, 0, [0.2, 0, 0.7], [0, 1, 0]);
assert(whiteOff.settled && whiteOff.lower.every((v) => v === 0) && white.domains[0].high[0].leakage > 0);
const bright = compilePhysicalField(sceneGeometry({ ...base, lampRGB: rgb })),
  whiteOn = evaluatePhysical(bright, 0, [0.2, 0, 0.7], [0, 1, 0]);
assert(whiteOn.upper.every(Number.isFinite) && whiteOn.lower.every((v, k) => v <= whiteOn.upper[k]));
const closed = {
  ...base,
  rectangles: [
    ...[-1, 1].flatMap((s) =>
      axes.map((n, i) => ({
        id: s + '/' + i,
        center: n.map((v) => v * s),
        axisU: axes[(i + 1) % 3],
        axisV: axes[(i + 2) % 3],
        color: rgb,
      })),
    ),
  ],
};
const sealed = compilePhysicalField(sceneGeometry(closed)),
  sealedWhite = evaluatePhysical(sealed, 0, [-1, 0, 0], [1, 0, 0]);
assert(!sealedWhite.settled && sealedWhite.upper.every((x) => x === Infinity));
const ball = roundedBox('tangent', [0, 0.25, 0], axes, [0.25, 0.25, 0.25], 0.25, [0.7, 0.7, 0.7]);
const tangent = compilePhysicalField(sceneGeometry({ ...base, roundedBoxes: [ball], lampRGB: rgb }));
const both = [0, tangent.pose.authoredToSurface[2]].map(
  (i) => boundarySectors(tangent, i, [0, 0, 0], i ? [0, -1, 0] : [0, 1, 0])?.unresolved,
);
assert(both.every(Boolean));
const overlap = compilePhysicalField(
  sceneGeometry({
    ...base,
    rectangles: [
      { ...sheet('dark', 0), color: [0, 0, 0] },
      { ...sheet('bright', 0), color: [0, 0, 0], emission: [{ powers: [0, 0, 0], rgb: [1, 0.3, 0.2] }] },
    ],
  }),
);
const ambiguous = evaluatePhysical(overlap, 1, [0, 0, 0], [0, 1, 0]);
assert(!ambiguous.settled && ambiguous.lower[0] === 0 && ambiguous.upper[0] >= 1);
const room = buildRoom({ slats: 1 }),
  east = room.rectangles.find((s) => s.id === 'east-wall');
const exterior = [];
for (const lamp of [room.lightPosition, [6.5, 2.2, 1.75]]) {
  const edited = { ...room, lightPosition: lamp },
    pose = sceneGeometry(edited),
    field = compilePhysicalField(pose);
  const i = pose.shapes.findIndex((s) => s.id === east.id),
    oracle = referenceGeometry(edited);
  const points = [
    [-0.83, 0.26],
    [0, 0],
    [0.51, -0.76],
  ].map(([a, b]) => {
    const p = at(east, a, b),
      n = [1, 0, 0],
      light = evaluatePhysical(field, i, p, n),
      d = sub(lamp, p);
    const expected = edited.lampRGB.map(
      (x, k) => (x * east.color[k] * Math.max(0, d[0])) / Math.hypot(...d) ** 3,
    );
    assert(light.settled && light.lower.every((x, k) => Math.abs(x - expected[k]) < 1e-13));
    for (let m = 0; m < 2048; m++) {
      const q = random(),
        t = 2 * Math.PI * random();
      assert(
        oracle.trace(
          p,
          [Math.sqrt(1 - q), Math.sqrt(q) * Math.sin(t), Math.sqrt(q) * Math.cos(t)],
          edited.rectangles.indexOf(east),
        )[0] < 0,
      );
    }
    return { p, value: light.lower, expected };
  });
  exterior.push({ lamp, points, emptyHemisphereRays: 6144 });
}
assert(exterior[1].points[0].value[0] !== exterior[1].points[1].value[0]);
console.log(
  JSON.stringify(
    {
      rooms: [
        inventory({ slats: 1 }),
        inventory({ slats: 9, secondBlind: true, floor: 'blue', layout: 'alternate' }),
      ],
      systems,
      wholeStudioExterior: exterior,
      openPerfectReflectors: { leakage: white.domains[0].high[0].leakage, off: whiteOff, on: whiteOn },
      closedPerfectReflectors: {
        settled: sealedWhite.settled,
        unbounded: sealedWhite.upper.every((x) => x === Infinity),
      },
      tangentSphereAndSheet: both,
      coincidentMaterialRange: ambiguous,
    },
    null,
    2,
  ),
);

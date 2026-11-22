// Norm witnesses for the physical room operator. The shrinking functions are
// independent probes of the mathematics and carry no production radiance.
import assert from 'node:assert/strict';
import { buildRoom } from '../src/room.js';
import { sceneGeometry, dot, cross, sub, unit } from '../src/cpu-geometry.js';
import { compilePhysicalField, physicalTrace, evaluatePhysical } from '../research/lighting/physical-field.js';
import { boundarySectors } from '../src/boundary-measure.js';
import { at } from '../src/angular-aperture.js';
import { referenceGeometry } from './reference-geometry.mjs';
const square = [
  [-1, -1],
  [1, -1],
  [1, 1],
  [-1, 1],
];
const mix = (p, e, x, v, y) => p.map((a, k) => a + x * e[k] + y * v[k]);
const norm = (a) => Math.hypot(...a);
function edges(s) {
  const corners = square.map(([u, v]) => at(s, u, v));
  return corners.map((a, k) => {
    const b = corners[(k + 1) % 4];
    return { a, b, e: unit(sub(b, a)) };
  });
}
function inward(s, p, e) {
  const v = sub(s.center, p),
    x = dot(v, e);
  return unit(v.map((a, k) => a - x * e[k]));
}
function clearBall(p, object) {
  const half = object.axes
    ? p.map((_, k) => object.axes.reduce((s, v, i) => s + Math.abs(v[k]) * object.halfSize[i], 0))
    : p.map((_, k) => Math.abs(object.axisU[k]) + Math.abs(object.axisV[k]));
  return Math.hypot(...p.map((v, k) => Math.max(0, Math.abs(v - object.center[k]) - half[k])));
}
function edgePairs(room, field) {
  const objects = [...room.rectangles, ...room.roundedBoxes],
    pairs = [];
  for (const [i, s] of room.rectangles.entries())
    for (let j = i + 1; j < room.rectangles.length; j++) {
      const t = room.rectangles[j];
      for (const left of edges(s))
        for (const right of edges(t)) {
          const { a, e } = left;
          if (norm(cross(e, right.e)) !== 0 || norm(cross(e, sub(right.a, a))) !== 0) continue;
          const x = dot(e, sub(right.a, a)),
            y = dot(e, sub(right.b, a)),
            lo = Math.max(0, Math.min(x, y)),
            hi = Math.min(norm(sub(left.b, a)), Math.max(x, y));
          if (lo >= hi) continue;
          const p = a.map((v, k) => v + ((lo + hi) * e[k]) / 2),
            u = inward(s, p, e),
            v = inward(t, p, e);
          const cos = dot(u, v),
            sin = norm(cross(u, v));
          if (sin < 0.1) continue;
          const separation = Math.min(
            ...objects.map((o, k) => (k === i || k === j ? Infinity : clearBall(p, o))),
          );
          // The accepted orthogonal charts give exact inward and axial distances.
          if (dot(s.axisU, s.axisV) !== 0 || dot(t.axisU, t.axisV) !== 0) continue;
          const scale =
            Math.min(
              separation,
              hi - lo,
              Math.abs(dot(sub(s.center, p), u)),
              Math.abs(dot(sub(t.center, p), v)),
            ) / 8;
          if (!(scale > 1e-7)) continue;
          const n = unit(
              sub(
                v,
                u.map((w) => w * cos),
              ),
            ),
            m = unit(
              sub(
                u,
                v.map((w) => w * cos),
              ),
            );
          const domain = physicalTrace(field, field.pose.authoredToSurface[i], mix(p, e, 0, u, scale), n);
          pairs.push({
            i,
            j,
            p,
            e,
            u,
            v,
            n,
            m,
            cos,
            sin,
            scale,
            domain,
            pair: [s.id, t.id],
            geometricNormFloor: (sin * sin) / (Math.PI * (9 + 8 * Math.abs(cos)) ** 2),
          });
        }
    }
  return pairs;
}
const nodes = [
  -0.932469514203152, -0.661209386466265, -0.238619186083197, 0.238619186083197, 0.661209386466265,
  0.932469514203152,
].map((x) => (x + 1) / 2);
const weights = [
  0.17132449237917, 0.360761573048139, 0.467913934572691, 0.467913934572691, 0.360761573048139,
  0.17132449237917,
].map((v) => v / 2);
function check(pair, trace) {
  const { i, j, p, e, u, v, n, m, sin, cos, scale } = pair;
  let wedge = 0;
  for (let a = 0; a < 6; a++)
    for (let b = 0; b < 6; b++) {
      const r = 1 + nodes[a],
        s = 1 + nodes[b],
        d = r * r + s * s - 2 * r * s * cos;
      wedge +=
        (weights[a] * weights[b] * sin * sin * r * s * Math.atan(1 / Math.sqrt(d))) / (Math.PI * d ** 1.5);
    }
  const physical = [];
  for (const factor of [1, 1 / 256, 1 / 65536]) {
    const eps = scale * factor;
    let area = 0,
      blocked = 0;
    for (let a = 0; a < 6; a++)
      for (let b = 0; b < 6; b++)
        for (let c = 0; c < 6; c++)
          for (let f = 0; f < 6; f++) {
            const P = mix(p, e, eps * nodes[a], u, eps * (1 + nodes[b])),
              Q = mix(p, e, eps * nodes[c], v, eps * (1 + nodes[f])),
              d = sub(Q, P);
            if (trace(P, d, i, true)) {
              blocked++;
              continue;
            }
            area +=
              (weights[a] * weights[b] * weights[c] * weights[f] * eps ** 2 * dot(n, d) * -dot(m, d)) /
              (Math.PI * dot(d, d) ** 2);
          }
    assert(blocked === 0 && Math.abs(area - wedge) < 2e-8 && area >= pair.geometricNormFloor);
    physical.push({ widthMetres: eps, bilinearResponse: area, blocked });
  }
  return {
    pair: pair.pair,
    domain: pair.domain,
    geometricNormFloor: pair.geometricNormFloor,
    wedge,
    physical,
  };
}
// A unit L² input r^-1/2 on a finite log-depth interval tests the actual
// finite surfaces. Both axial coordinates have an elementary integral.
function logarithmicExchange() {
  const limit = 0.42360654239698975; // Gamma(3/4)^2/(2 sqrt(pi))
  return [2, 8, 32].map((M) => {
    let exchange = 0;
    for (let l = 0; l < M; l++)
      for (let j = 0; j < M; j++)
        for (let a = 0; a < nodes.length; a++)
          for (let b = 0; b < nodes.length; b++) {
            const x = -l - nodes[a],
              y = -j - nodes[b],
              rr = Math.exp(x) / M,
              ss = Math.exp(y) / M;
            const k = 0.5 / (2 * Math.cosh(x - y)) ** 1.5;
            exchange += (weights[a] * weights[b] * k * 2 * Math.atan(1 / Math.hypot(rr, ss))) / (Math.PI * M);
          }
    const floor = (Math.max(0, limit - 4 / (9 * M)) * 2 * Math.atan(M / Math.SQRT2)) / Math.PI;
    assert(exchange >= floor && exchange < limit);
    return {
      logDepth: M,
      largestDepthToAxialWidth: 1 / M,
      smallestDepthToAxialWidth: Math.exp(-M) / M,
      finiteExchange: exchange,
      provenFloor: floor,
    };
  });
}
const result = [];
for (const edits of [{ slats: 1 }, { slats: 9, secondBlind: true, layout: 'alternate', floor: 'blue' }]) {
  const room = buildRoom(edits),
    field = compilePhysicalField(sceneGeometry(room)),
    pairs = edgePairs(room, field);
  const accessible = pairs.filter((p) => p.domain.includes(field.topology.exterior)),
    trace = referenceGeometry(room).trace;
  const inventory = accessible.map((p) => {
    const owner = field.pose.authoredToSurface[p.i],
      sectors = boundarySectors(field, owner, p.p, p.n);
    const matching = sectors?.measures?.find(
      (s) => s.atom?.owner === field.pose.authoredToSurface[p.j] && dot(s.tangent, p.u) > 0.99,
    );
    assert(matching && Math.abs(matching.atom.mass - (1 + p.cos) / 2) < 1e-13);
    const light = evaluatePhysical(field, owner, p.p, p.n, { approach: p.u });
    assert(light.lower.every((v, k) => v >= 0 && v <= light.upper[k]));
    return {
      pair: p.pair,
      clearWidth: p.scale,
      floor: p.geometricNormFloor,
      atom: matching.atom.mass,
      edgeRadiance: [light.lower, light.upper],
    };
  });
  // Choose two independent, well separated joints of the lamp-connected room.
  const sorted = accessible.toSorted((a, b) => b.scale - a.scale),
    first = sorted[0],
    second = sorted.find((p) => norm(sub(p.p, first.p)) > 1 && p.pair.join('/') !== first.pair.join('/'));
  assert(second);
  result.push({
    edits,
    isolatedOpticalEdges: pairs.length,
    lampConnectedEdges: inventory,
    measurements: [check(first, trace), check(second, trace)],
    finiteLogDepth: logarithmicExchange(),
    essentialNormFloor: [0, 1, 2].map((k) => {
      const best = accessible
        .filter((q) => q.cos === 0)
        .map((q) => ({
          pair: q.pair,
          transport:
            0.42360654239698975 * Math.sqrt(room.rectangles[q.i].color[k] * room.rectangles[q.j].color[k]),
        }))
        .sort((a, b) => b.transport - a.transport)[0];
      return { ...best, reflectedInverse: best.transport / (1 - best.transport) };
    }),
  });
}
// A genuinely spatial, all-order solution along an entire regular edge.
// The remote angular sectors in this open two-sheet fixture see only sky.
const sheets = [
  {
    id: 'floor',
    center: [0.5, 0, 0],
    axisU: [0.5, 0, 0],
    axisV: [0, 0, 1],
    color: [0.5, 0.4, 0.6],
    base: [0.25, 0.1, 0.2],
    gradient: [0.1, 0.04, -0.06],
  },
  {
    id: 'wall',
    center: [0, 0.5, 0],
    axisU: [0, 0.5, 0],
    axisV: [0, 0, 1],
    color: [0.75, 0.3, 0.8],
    base: [0.6, 0.2, 0.3],
    gradient: [-0.2, 0.08, 0.12],
  },
];
const scene = {
  rectangles: sheets.map(({ base, gradient, ...s }) => ({
    ...s,
    emission: [
      { powers: [0, 0, 0], rgb: base },
      { powers: [0, 0, 1], rgb: gradient },
    ],
  })),
  roundedBoxes: [],
  lightPosition: [5, 5, 5],
  lampRGB: [0, 0, 0],
};
const f = compilePhysicalField(sceneGeometry(scene)),
  oracle = referenceGeometry(scene);
let state = 783526;
const rand = () => {
  state = (Math.imul(state, 1664525) + 1013904223) >>> 0;
  return (state + 0.5) / 2 ** 32;
};
const E = (id, z) => sheets[id].base.map((v, k) => v + sheets[id].gradient[k] * z);
const edgeSolution = [];
for (const z of [-0.7, 0, 0.45]) {
  const v = evaluatePhysical(f, 0, [0, 0, z], [0, 1, 0]);
  const expected = E(0, z).map(
    (x, k) =>
      (x + 0.5 * sheets[0].color[k] * E(1, z)[k]) / (1 - 0.25 * sheets[0].color[k] * sheets[1].color[k]),
  );
  assert(v.settled && v.lower.every((x, k) => Math.abs(x - expected[k]) < 1e-14));
  const N = 131072,
    mean = [0, 0, 0],
    second = [0, 0, 0],
    eps = 1e-5;
  for (let i = 0; i < N; i++) {
    let p = [eps, 0, z],
      id = 0,
      n = [0, 1, 0];
    const rgb = [0, 0, 0],
      w = [1, 1, 1];
    for (;;) {
      const e = E(id, p[2]),
        face = oracle.faces[id];
      for (let k = 0; k < 3; k++) {
        rgb[k] += w[k] * e[k];
        w[k] *= face.color[k];
      }
      const a = rand(),
        b = 2 * Math.PI * rand(),
        d = n.map(
          (x, k) =>
            x * Math.sqrt(1 - a) +
            Math.sqrt(a) * (Math.cos(b) * face.tangent[k] + Math.sin(b) * face.bitangent[k]),
        );
      const [next, t, hit] = oracle.trace(p, d, id);
      if (next < 0) break;
      p = p.map((x, k) => x + t * d[k]);
      id = next;
      n = hit.normal.map((x) => (dot(d, hit.normal) < 0 ? x : -x));
    }
    for (let k = 0; k < 3; k++) {
      mean[k] += rgb[k] / N;
      second[k] += rgb[k] ** 2 / N;
    }
  }
  const se = mean.map((x, k) => Math.sqrt((second[k] - x * x) / (N - 1)));
  assert(expected.every((x, k) => Math.abs(x - mean[k]) < 5 * se[k]));
  edgeSolution.push({
    z,
    settled: v.lower,
    expected,
    reference: mean,
    standardError: se,
    paths: N,
    referenceDistanceToEdge: eps,
  });
}
console.log(JSON.stringify({ rooms: result, edgeSolution }, null, 2));

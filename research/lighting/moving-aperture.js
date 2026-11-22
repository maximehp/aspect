// Conditional endpoint expression for the boundary of a moving planar aperture.
// Each prospective vertex is the cross product of two prepared source-chart
// lines. Formal infinitesimals decide the signed endpoint coefficients exactly.
import { point, dot, cross, primitive } from '../../src/projective-geometry.js';
import { exact, addQ } from '../../src/authored-scalar.js';
import { sheetChart } from '../../src/sheet-geometry.js';
import { planeExtrema, supportForm } from '../../src/shape-support.js';
import { bindIncidence } from '../../src/optical-incidence.js';
import { roundedPositive } from '../../src/rounded-elementary.js';
import { nativeCut } from './lamp-area.js';

const sign = (x) => (x > 0n ? 1 : x < 0n ? -1 : 0);
const square = [
  [1n, 0n, 1n],
  [-1n, 0n, 1n],
  [0n, 1n, 1n],
  [0n, -1n, 1n],
];
const alwaysInside = { p: 0n, n: 0n };
function admits(half, mask) {
  return (mask & half.p) === half.p && !(mask & half.n);
}
function chartOf(shape) {
  const s = sheetChart(shape),
    h = point([...s.axisU, ...s.axisV, ...s.center]);
  const U = [...h.slice(0, 3), 0n],
    V = [...h.slice(3, 6), 0n],
    C = [...h.slice(6, 9), h[9]];
  return {
    form: (l) => [dot(l, U), dot(l, V), dot(l, C)],
    world: ([u, v, w]) => primitive(C.map((x, k) => w * x + u * U[k] + v * V[k])),
  };
}
function chartRange([a, b, c]) {
  const ext = (a >= 0n ? a : -a) + (b >= 0n ? b : -b);
  return [c - ext, c + ext];
}
// A leg contains only authored coefficients. Its endpoint is a free variable.
// An unowned endpoint without a normal represents an isotropic point source.
export function prepareApertureLeg(shapes, g, receiver, source) {
  const s = g[source],
    r = g[receiver];
  if (!s?.sheet) throw Error('A planar intermediate surface is required');
  const chart = chartOf(shapes[source]),
    rForm = r && supportForm(shapes[receiver]),
    masks = [],
    native = [];
  for (const b of g) {
    if (b === r || b === s) continue;
    if (b.solid) {
      native.push(b);
      continue;
    }
    const H = b.sheet.support,
      S = chart.form(H),
      [lo, hi] = chartRange(S);
    if (!lo && !hi) continue;
    if (rForm) {
      const [l, h] = planeExtrema(rForm, H);
      if ((lo >= 0n && l >= 0) || (hi <= 0n && h <= 0)) continue;
    }
    masks.push({ H, S, sides: b.sheet.sides.map((row) => [row, chart.form(row)]) });
  }
  const programBytes = new TextEncoder().encode(
    JSON.stringify(masks, (_, v) => (typeof v === 'bigint' ? v.toString() : v)),
  ).length;
  return { s, source, receiver, chart, masks, native, programBytes };
}

// Intersect the visibility and horizon of every leg before applying any
// boundary primitive. This is the domain of a spatial Schur kernel when
// two endpoints are supplied, including returns to the same surface.
export function combineApertureLegs(legs) {
  if (!legs.length || legs.some((l) => l.s !== legs[0].s))
    throw Error('Legs must share the intermediate sheet');
  const { s, chart } = legs[0];
  const count = 4 + legs.reduce((a, l) => a + 1 + 5 * l.masks.length, 0);
  function evaluate(points, normals) {
    if (points.length !== legs.length || normals.length !== legs.length)
      throw Error('Missing aperture endpoint');
    const raw = [...square],
      horizons = [],
      holes = [];
    const empty = () => ({ vertices: [], planarArea: exact(0), triangles: [], activePairs: 0 });
    let side = 0;
    for (const [i, { receiver, source, masks }] of legs.entries()) {
      const P = point(points[i]),
        hSide = sign(dot(s.sheet.support, P));
      if (receiver === source || !hSide || (side && hSide !== side)) return empty();
      side = hSide;
      if (normals[i]) {
        const N = point(normals[i]).slice(0, 3);
        horizons.push(raw.length);
        raw.push(chart.form([...N.map((x) => x * P[3]), -dot(N, P)]));
      }
      for (const b of masks) {
        const h = dot(b.H, P);
        if (!h) continue;
        const sg = h < 0n ? -1n : 1n,
          first = raw.length;
        raw.push(
          b.S.map((x) => -sg * x),
          ...b.sides.map(([l, S]) => {
            const e = dot(l, P);
            return S.map((v, k) => sg * (h * v - e * b.S[k]));
          }),
        );
        holes.push(Array.from({ length: 5 }, (_, k) => first + k));
      }
    }
    const lines = [],
      lineIds = new Map();
    function inequalities(ids, strict) {
      const terms = [];
      for (const id of ids) {
        const [lo, hi] = chartRange(raw[id]);
        if (strict.includes(id) && !hi && !lo) return null;
        if (hi <= 0n && lo < 0n) return null;
        if (lo >= 0n) continue;
        terms.push(id);
      }
      return terms;
    }
    const req = inequalities(horizons, horizons);
    if (!req) return empty();
    const cut = [];
    for (const ids of holes) {
      const terms = inequalities(ids, [ids[0]]);
      if (terms === null) continue;
      if (!terms.length) return empty();
      cut.push(terms);
    }
    function compile(ids) {
      const result = { ...alwaysInside };
      for (const id of ids) {
        const v = primitive(raw[id]),
          sg = sign(v.find((x) => x) ?? 0n);
        if (!sg) continue;
        const row = sg === 1 ? v : v.map((x) => -x),
          key = row.join('/');
        let ix = lineIds.get(key);
        if (ix === undefined) {
          ix = lines.length;
          lineIds.set(key, ix);
          lines.push(row);
        }
        result[sg > 0 ? 'p' : 'n'] |= 1n << BigInt(ix);
      }
      return result;
    }
    const outerForm = compile([0, 1, 2, 3, ...req]),
      obstacles = cut.map(compile);
    const inside = (mask) => admits(outerForm, mask) && !obstacles.some((h) => admits(h, mask));
    const origins = new Map();
    for (let a = 1; a < lines.length; a++)
      for (let b = 0; b < a; b++) {
        const v = cross(lines[a], lines[b]);
        if (!v[2]) continue;
        const pt = primitive(v, v[2] < 0n ? -1n : 1n),
          [x, y, w] = pt;
        if (x < -w || x > w || y < -w || y > w) continue;
        origins.set(pt.join('/'), pt);
      }
    let area = exact(0);
    const vertices = [];
    for (const pt of origins.values()) {
      const ties = [];
      let fixed = 0n;
      lines.forEach((l, i) => {
        const h = dot(l, pt);
        if (!h) ties.push(i);
        else if (h > 0n) fixed |= 1n << BigInt(i);
      });
      for (const i of ties) {
        const [a, b, c] = lines[i],
          sides = [fixed, fixed];
        for (const j of ties)
          if (j !== i) {
            const [u, v] = lines[j],
              slope = u * b - v * a;
            if (!slope) throw Error('Coincident supporting lines were not collected');
            sides[slope > 0n ? 1 : 0] |= 1n << BigInt(j);
          }
        const flag = 1n << BigInt(i),
          weights = sides.map((s) => Number(inside(s | flag)) - Number(inside(s)));
        const weight = weights[0] - weights[1];
        if (!weight) continue;
        vertices.push({ line: i, form: lines[i], point: pt, world: chart.world(pt), weight });
        area = addQ(
          area,
          exact({ n: BigInt(weight) * c * (b * pt[0] - a * pt[1]), d: 2n * (a * a + b * b) * pt[2] }),
        );
      }
    }
    if (area.n < 0n || area.n > 4n * area.d) throw Error('Invalid source-chart area');
    const anchors = new Map(),
      triangles = [],
      lineWeights = new Map(),
      vertexWeights = new Map();
    const origin = [0n, 0n, 1n],
      worldOrigin = chart.world(origin);
    for (const { line, point: p, world, weight } of vertices) {
      const key = p.join('/');
      lineWeights.set(line, (lineWeights.get(line) ?? 0) + weight);
      vertexWeights.set(key, (vertexWeights.get(key) ?? 0) + weight);
      if (!anchors.has(line)) {
        anchors.set(line, { p, world });
        continue;
      }
      const a = anchors.get(line),
        det = a.p[0] * p[1] - a.p[1] * p[0];
      if (det) triangles.push({ poly: [worldOrigin, a.world, world], weight: weight * sign(det) });
    }
    if ([...lineWeights.values(), ...vertexWeights.values()].some((x) => x !== 0))
      throw Error('Unclosed oriented aperture');
    return { vertices, planarArea: area, triangles, activePairs: (lines.length * (lines.length - 1)) / 2 };
  }
  function visibleCells(points, normals) {
    const ex = evaluate(points, normals);
    if (!ex.triangles.length) return [];
    const eyes = points.map(point);
    const seen = legs.map((l, i) => bindIncidence(l.native, points[i]));
    const cells = [];
    for (const { poly, weight } of ex.triangles) {
      const cuts = [];
      let hidden = false;
      for (const [i, domain] of seen.entries()) {
        for (const b of domain.groups) {
          const state = nativeCut(b, eyes[i], poly, s.sheet.support);
          if (state === 'blocked') {
            hidden = true;
            break;
          }
          if (state === 'unresolved') cuts.push({ owner: b.owner, eye: eyes[i] });
        }
        if (hidden) break;
      }
      if (!hidden) cells.push({ poly, weight, cuts });
    }
    return cells;
  }
  return { evaluate, visibleCells, pairInstructions: (count * (count - 1)) / 2 };
}
export function prepareMovingAperture(shapes, g, receiver, source) {
  const leg = prepareApertureLeg(shapes, g, receiver, source),
    program = combineApertureLegs([leg]),
    { s } = leg;
  const evaluate = (p, n) => program.evaluate([p], [n]);
  function planarCosine(p, n) {
    const { vertices, planarArea } = evaluate(p, n);
    if (!planarArea.n) return 0;
    const eye = point(p),
      normal = point(n).slice(0, 3),
      N2 = dot(normal, normal);
    const orientation = -sign(dot(s.sheet.support, eye)),
      anchor = new Map(),
      terms = [];
    for (const { world, line, weight } of vertices) {
      const v = world.slice(0, 3).map((z, k) => z * eye[3] - eye[k] * world[3]);
      if (!anchor.has(line)) {
        anchor.set(line, v);
        continue;
      }
      const u = anchor.get(line),
        w = cross(u, v),
        a = dot(w, w),
        b = dot(u, v),
        c = dot(normal, w);
      if (!c) continue;
      const d = a + b * b;
      terms.push({
        gain: exact({ n: c * c, d: N2 * a }),
        y: exact({ n: a, d }),
        x: exact({ n: b * b, d }),
        obtuse: b < 0n,
        weight: BigInt(weight * orientation * sign(c)),
      });
    }
    return roundedPositive((ctx) => {
      let sum = [0n, 0n];
      for (const t of terms) {
        const ang = ctx.acute(ctx.sqrt(ctx.from(t.y)), ctx.sqrt(ctx.from(t.x)));
        const v = ctx.times(ctx.sqrt(ctx.from(t.gain)), t.obtuse ? ctx.sub(ctx.pi, ang) : ang);
        sum = ctx.add(
          sum,
          t.weight < 0n ? [v[1] * t.weight, v[0] * t.weight] : [v[0] * t.weight, v[1] * t.weight],
        );
      }
      if (sum[0] < 0n) return null;
      return ctx.ratio(sum, ctx.add(ctx.pi, ctx.pi));
    });
  }
  return {
    evaluate,
    visibleCells: (p, n) => program.visibleCells([p], [n]),
    planarCosine,
    source,
    receiver,
    programBytes: leg.programBytes,
    pairInstructions: program.pairInstructions,
    planarBlockers: leg.masks.length,
    nativeBlockers: leg.native.length,
  };
}

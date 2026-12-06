// Continuous first matte redistribution between perpendicular sheets.
// The receiving cosine height y lies along the longitudinal donor axis.
// Integrating it leaves two one-dimensional rational kernels. Edge
// coefficients are physical changes of the finite-source exposure law.
import { collectOpenings } from './opening-union.js';
import { transverseArea } from './transverse-area.js';
import { prepareProjection, projectedExposure } from './projected-exposure.js';
import {
  interval as I,
  add,
  mul,
  div,
  sqrt,
  tightAngle,
  logRatio,
  beerEnclosure,
  pi,
} from '../elementary-interval.js';
const O = I(0),
  U = I(1),
  axes = [0, 1, 2],
  neg = (x) => [-x[1], -x[0]],
  sub = (x, y) => add(x, neg(y)),
  scale = (x, k) => mul(x, I(k));
const sq = (x) => {
  const a = [Math.max(0, x[0], -x[1]), Math.max(-x[0], x[1])];
  return mul(a, a);
};
const dot = (a, b) => axes.reduce((s, j) => add(s, mul(a[j], b[j])), O);
const positive = (x) => (Number.isFinite(x[0]) ? Math.max(0, x[0]) : 0);
const clamp = (x, l, h) => Math.min(h, Math.max(l, x));
function exposure(row, l, h) {
  const edges = new Map();
  function power(k, n, w) {
    if (k[0] >= h) return;
    const p = k.map((x) => clamp(x, l, h)),
      key = p.join(',');
    const e = edges.get(key) ?? { p, c: [O, O, O] };
    const coeff = n === 2 ? [sq(k), scale(k, -2), U] : n === 1 ? [neg(k), U, O] : [U, O, O];
    e.c = coeff.map((v, i) => add(e.c[i], mul(v, w)));
    edges.set(key, e);
  }
  power(I(l), 0, U);
  if (row.law) {
    for (const pair of row.law.bands)
      for (const [j, { t, shift }] of pair.entries()) {
        const widths = shift.map(Math.abs).filter(Boolean);
        let knots = [[I(t), I(j ? 1 : -1)]];
        for (const w of widths)
          knots = knots.flatMap(([x, v]) => [
            [sub(x, I(w)), div(v, scale(I(w), 2))],
            [add(x, I(w)), neg(div(v, scale(I(w), 2)))],
          ]);
        if (knots.every(([x]) => x[1] <= l)) {
          power(I(l), 0, I(j ? 1 : -1));
          continue;
        }
        for (const [x, v] of knots) power(x, widths.length, widths.length === 2 ? scale(v, 0.5) : v);
      }
  }
  // Each truncated power contributes its negative primitive at its
  // start and its positive primitive at the common physical right edge.
  const list = [...edges.values()];
  return [
    ...list.map(({ p, c }) => ({ p, c: c.map(neg) })),
    { p: I(h), c: axes.map((i) => list.reduce((s, e) => add(s, e.c[i]), O)) },
  ];
}
export function transverseIrradiance(g, window, rows, color, sigma, work = {}, kernels = new Map()) {
  if (g.a === g.b) return;
  const x = 3 - g.a - g.b,
    parts = [];
  for (const row of rows) {
    if (row.x !== undefined && (row.x !== x || !row.law?.bands)) continue;
    if (row.law && row.x !== x) continue;
    const cut = (j) => [
      Math.max(row.box[j][0], window.source[j][0]),
      Math.min(row.box[j][1], window.source[j][1]),
    ];
    const [l, h] = cut(x),
      y = cut(g.b);
    if (!(l < h && y[0] < y[1])) continue;
    const height = (t) => scale(sub(I(t), g.targetBox[g.b]), g.sign);
    const a = height(y[+(g.sign < 0)]),
      b = height(y[+(g.sign > 0)]);
    if (
      a[0] < 0 &&
      !(g.targetBox[g.b][0] === g.targetBox[g.b][1] && y[+(g.sign < 0)] === g.targetBox[g.b][0])
    )
      continue;
    // Only the moving source and the transverse endpoints enter
    // these coefficients. Longitudinal depth and coating bind later.
    const source = row.law ?? null;
    let cuts = kernels.get(source);
    if (!cuts) kernels.set(source, (cuts = new Map()));
    const address = l + ',' + h;
    let edges = cuts.get(address);
    if (!edges) {
      edges = exposure(row, l, h);
      prepareProjection(edges);
      cuts.set(address, edges);
      work.builtTransverseEdges = (work.builtTransverseEdges ?? 0) + edges.length;
    }
    const power = row.unit.map((v, c) =>
      div(scale(mul(I(v), I(color[c])), 0.5 * (row.law?.weight ?? 1)), pi),
    );
    if (!identities.has(row)) identities.set(row, {});
    parts.push({ key: identities.get(row), a: sq(a), b: sq(b), edges, power, target: window.target, normal: g.b,
      exposureCeiling: 1 + (row.law?.bands.length ?? 0),
      extent: [[l,h], y, window.target[x], window.target[g.a]] });
    work.transverseEdges = (work.transverseEdges ?? 0) + edges.length;
  }
  if (!parts.length) return;
  const target = window.target;
  return {
    parts,
    target,
    area(box, projection, counts, bySource) {
      return transverseArea({ parts, target }, g, box, projection, sigma, counts, bySource);
    },
    read: function read(cell, counts, bySource, only) {
      if (!target.every(([l, h], j) => j === g.b || (cell[j][0] >= l && cell[j][1] <= h))) return [0, 0, 0];
      const H = scale(sub(cell[g.a], g.plane), g.donorSign),
        X = cell[x];
      if (!(H[0] > 0)) return [0, 0, 0];
      const total = [O, O, O];
      for (const part of only ? [only] : parts) {
        if (!only && bySource?.defer?.(part, H, X, () => read(cell, counts, bySource, part))) continue;
        const { key, a, b, edges, power } = part;
        const d = add(sq(H), a),
          e = add(sq(H), b),
          r = sqrt(d),
          s = sqrt(e);
        let mass = O,
          second = O;
        for (const { p, c } of edges) {
          if (counts) counts.transverseEdges = (counts.transverseEdges ?? 0) + 1;
          const u = sub(p, X),
            t = sq(u),
            Q = add(d, t),
            R = add(e, t);
          const L = logRatio(Q, R, sub(b, a));
          const A = div(tightAngle(div(u, r)), r),
            B = div(tightAngle(div(u, s)), s);
          const C = sub(u, mul(d, A)),
            D = sub(u, mul(e, B));
          const poly = [dot(c, [U, X, sq(X)]), add(c[1], scale(mul(c[2], X), 2)), c[2]];
          mass = add(mass, dot(poly, [sub(A, B), scale(L, -0.5), sub(C, D)]));
          // For the log moment use log(Q) and log(R) relative to 1 m².
          const log = (q) =>
            q[0] >= 1
              ? logRatio(U, q, sub(q, U))
              : q[1] <= 1
                ? neg(logRatio(q, U, sub(U, q)))
                : [sub(U, div(U, I(q[0])))[0], sub(q, U)[1]];
          const J = scale(sub(mul(sub(d, e), log(Q)), mul(e, L)), 0.5);
          const N = sub(mul(d, C), mul(e, D));
          second = add(
            second,
            dot(poly, [
              add(mul(u, L), scale(sub(C, D), 2)),
              sub(scale(mul(t, L), 0.5), J),
              div(sub(mul(mul(t, u), L), scale(N, 2)), I(3)),
            ]),
          );
        }
        let length;
        if (!(mass[0] > 0)) {
          const reduced = projectedExposure(edges, X, H, a, b);
          if (!reduced) continue;
          if (counts) counts.projectedDomains = (counts.projectedDomains ?? 0) + 1;
          mass = I(reduced.mass);
          length = I(reduced.length);
        } else {
          const far = add(sq(H), add(b, sq(sub([edges[0].p[0], edges.at(-1).p[1]], X))));
          length = sqrt(
            I(second[1] > 0 && Number.isFinite(second[1]) ? Math.min(far[1], div(second, mass)[1]) : far[1]),
          );
        }
        for (const i of axes) {
          const T = beerEnclosure(mul(sigma[i], length)[1]);
          const value = mul(power[i], mul(H, mul(mass, T)));
          total[i] = add(total[i], value);
          bySource?.take(key, i, value, part);
        }
      }
      return total.map(positive);
    },
  };
}

// The uniform strips and their swept complements are disjoint inputs
// to jointSheetDrive. Retain identity across overlapping clear products,
// without retaining the construction that determined a strip's shape.
// Products for one strip compete unless their physical supports separate.
const identities = new WeakMap();
export function separateSources(counts, union, cell) {
  return collectOpenings(union, counts, cell);
}

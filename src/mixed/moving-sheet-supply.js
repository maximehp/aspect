// Follow a whole visible strip through an observation chord. Each physical
// blocker supplies two affine limits on either lateral coordinate. A gap
// between two groups is free in the other coordinate at every depth.
import { interval as I, add, mul, div, sqrt, logRatio, beerEnclosure } from '../elementary-interval.js';
import { movingSheetMoments } from './flight-sheet-moments.js';
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const at = (a, b, t) => a.map((x, j) => add(x, mul(I(t), sub(b[j], x))));

// In signed lateral coordinates bound the high shadow edge from above.
// At fixed height z its projection f=b+z(b-X)/(H-z) has affine numerator
// and denominator D. Its departure from the endpoint secant is exactly
// t(1-t)(D1-D0)(f1-f0)/D(t). At fixed t the extreme is at a height end.
function outer(H, X, z, b) {
  const delta = X.map((x) => sub(I(b), x));
  if (z[1] >= Math.min(...H.map((h) => h[0])))
    return delta.every((x) => x[1] <= 0) ? [b, b] : [Infinity, Infinity];
  const high = [-Infinity, -Infinity];
  for (const depth of [Math.max(0, z[0]), z[1]]) {
    const d = H.map((h) => sub(h, I(depth)));
    if (d.some((x) => !(x[0] > 0))) return [Infinity, Infinity];
    const f = d.map((x, i) => add(I(b), div(mul(I(depth), delta[i]), x)));
    const curvature = mul(sub(d[1], d[0]), sub(f[1], f[0]));
    const margin = div(mul([0, 0.25], curvature), [Math.min(d[0][0], d[1][0]), Math.max(d[0][1], d[1][1])]);
    for (const i of [0, 1]) high[i] = Math.max(high[i], add(f[i], margin)[1]);
  }
  return high;
}
function gaps(range, masks) {
  // Each split puts every mask on a definite side. Taking endpoint
  // maxima/minima before interpolation is conservative through crossings.
  masks.sort((a, b) => a.lo[0] - b.lo[0] || a.lo[1] - b.lo[1]);
  const upper = [Array(2).fill(range[1])];
  for (let i = masks.length - 1; i >= 0; i--)
    upper.push(upper.at(-1).map((x, j) => Math.min(x, masks[i].lo[j])));
  let lo = Array(2).fill(range[0]);
  const out = [];
  for (let i = 0; i <= masks.length; i++) {
    const hi = upper.pop();
    if ([...lo, ...hi].every(Number.isFinite)) {
      // Enclose the rounding of both interpolated limits before locating
      // their crossing. The interval arithmetic pads addition and product
      // proportionally to their magnitudes, maximal at the absolute sum.
      const margin = ([a, b]) => {
        const d = sub(I(b), I(a)),
          m = Math.max(-d[0], d[1]);
        const rounded = add(I(Math.abs(a)), mul(I(1), I(m)));
        return mul(I(2), add(sub(I(rounded[1]), I(rounded[0])), sub(I(d[1]), I(d[0]))));
      };
      const loss = add(margin(lo), margin(hi));
      const width = hi.map((x, j) => sub(sub(I(x), I(lo[j])), loss));
      if (width.some((x) => x[0] > 0)) {
        let a = 0,
          b = 1;
        if (width[0][0] <= 0) a = div(I(-width[0][0]), sub(I(width[1][0]), I(width[0][0])))[1];
        if (width[1][0] <= 0) b = div(I(width[0][0]), sub(I(width[0][0]), I(width[1][0])))[0];
        const interval = (t) => [
          add(I(lo[0]), mul(I(t), sub(I(lo[1]), I(lo[0]))))[1],
          add(I(hi[0]), mul(I(t), sub(I(hi[1]), I(hi[0]))))[0],
        ];
        if (a < b) {
          const left = interval(a),
            right = interval(b);
          // At a rounded crossing take an interior endpoint for both
          // limits only when the interval still has certified width.
          if (left[0] <= left[1] && right[0] <= right[1]) out.push({ a, b, left, right });
        }
      }
    }
    if (i < masks.length) lo = lo.map((x, j) => Math.max(x, masks[i].hi[j]));
  }
  return out;
}
export function movingSheetSupply(row, hits, p, q, visit) {
  const { axis, sign, centre, box } = row,
    plane = centre[axis];
  const H = [p, q].map((x) => mul(I(sign), sub(x[axis], plane)));
  if (H.some((x) => !(x[0] > 0))) return;
  const lateral = [0, 1, 2].filter((j) => j !== axis);
  for (const j of lateral) {
    const X = [p[j], q[j]],
      masks = [];
    for (const hit of hits) {
      const z = mul(I(sign), sub(hit.box[axis], plane));
      if (z[1] <= 0 || z[0] > Math.max(H[0][1], H[1][1])) continue;
      const hi = outer(H, X, z, hit.box[j][1]);
      const lo = outer(
        H,
        X.map(([l, h]) => [-h, -l]),
        z,
        -hit.box[j][0],
      ).map((x) => -x);
      masks.push({ lo, hi });
    }
    for (const { a, b, left, right } of gaps(box[j], masks)) {
      const ranges = (r) => lateral.map((k) => (k === j ? r : box[k]));
      const start = ranges(left),
        end = ranges(right),
        from = at(p, q, a),
        to = at(p, q, b);
      visit({
        j,
        a,
        b,
        start,
        end,
        from,
        to,
        radial: () => radialStrip(axis, sign, plane, lateral, j, start, end, from, to),
        moments: () => movingSheetMoments(axis, plane, start, end, from, to),
      });
    }
  }
}

const dot = (a, b) => a.reduce((s, x, i) => add(s, mul(x, b[i])), I(0));
const scale = (k, v) => mul(I(k), v);
// Jensen over a uniform moving rectangle at fixed time replaces squared
// distance by its exact mean. Lift both widths divided by sqrt(12) into
// the displacement. Its norm squared Q=A+2Bt+Ct² stays quadratic.
// Height times width is quadratic too. The first four moments of Q^-3/2
// determine both mass and mean time. One log supplies the last two.
function radialStrip(axis, sign, plane, lateral, moving, start, end, p, q) {
  const root = sqrt(I(12));
  function lift(box, x) {
    const widths = box.map(([l, h]) => sub(I(h), I(l)));
    const center = box.map(([l, h]) => scale(0.5, add(I(l), I(h))));
    const d = x.map((v, j) => sub(v, j === axis ? plane : center[lateral.indexOf(j)]));
    return {
      v: [...d, ...widths.map((w) => div(w, root))],
      h: scale(sign, d[axis]),
      w: widths[lateral.indexOf(moving)],
      fixed: widths[1 - lateral.indexOf(moving)],
    };
  }
  const a = lift(start, p),
    b = lift(end, q);
  const delta = b.v.map((x, j) => sub(x, a.v[j])),
    travel = q.map((x, j) => sub(x, p[j]));
  const A = dot(a.v, a.v),
    B = dot(a.v, delta),
    C = dot(delta, delta);
  const r = sqrt(A),
    s = sqrt(dot(b.v, b.v)),
    L = sqrt(dot(travel, travel));
  const den = add(mul(r, s), dot(a.v, b.v));
  if (!(den[0] > 0)) return;
  const m1 = div(I(1), mul(s, den)),
    left = div(I(1), mul(r, den)),
    m0 = add(left, m1);
  const x = mul(a.h, a.w),
    y = mul(b.h, b.w);
  // The endpoint secant is below a concave product. For a convex
  // product Jensen at the exact time mean works even for C=0.
  const dh = sub(b.h, a.h),
    dw = sub(b.w, a.w),
    k = mul(dh, dw);
  const t = div(m1, m0);
  let mass = mul(m0, mul(add(a.h, mul(t, dh)), add(a.w, mul(t, dw))))[0];
  if (k[0] < 0) mass = add(mul(left, x), mul(m1, y))[0];
  if (k[0] < 0 && k[1] > 0) mass = 0;
  const last = add(s, L);
  let path = Math.max(r[1], last[1]);
  const speed = sqrt(C),
    sum = add(r, s),
    gap = sub(sum, speed);
  if (C[0] > 0 && gap[0] > 0) {
    const J = div(logRatio(gap, add(sum, speed), scale(2, speed)), speed);
    const T = div(sub(sub(s, r), mul(B, J)), C);
    const m2 = div(sub(sub(J, mul(A, m0)), scale(2, mul(B, m1))), C);
    const m3 = div(sub(sub(T, mul(A, m1)), scale(2, mul(B, m2))), C);
    const linear = add(mul(dh, a.w), mul(dw, a.h));
    const weighted = (u, v, w) => add(mul(x, u), add(mul(linear, v), mul(k, w)));
    const total = weighted(m0, m1, m2);
    if (total[0] > 0 && Number.isFinite(total[1])) {
      mass = Math.max(mass, total[0]);
      const mean = div(weighted(m1, m2, m3), total);
      const upper = add(r, mul(mean, sub(last, r)))[1];
      if (Number.isFinite(upper)) path = Math.min(path, upper);
    }
  }
  if (!(mass > 0 && Number.isFinite(mass) && Number.isFinite(path) && path >= 0)) return;
  const weight = mul(a.fixed, I(mass));
  return { lower: (sigma) => mul(weight, beerEnclosure(Math.max(0, mul(sigma, I(path))[1])))[0] };
}

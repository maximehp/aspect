// Perpendicular sheets. Project the union of all intervening boxes
// along the common sheet axis, conservatively extruding them through
// height. A donor depth x, stop depth d and stop edge e give the donor
// intercept T+(e-T)x/d at receiving coordinate T. The minimum of
// these lines is concave, the maximum convex. Connect inward-rounded
// clear endpoints only when they separate the SAME stops at both ends.
// This proves the gap between, independently of floating event order.
import { interval as I, add, mul, div } from '../elementary-interval.js';
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const at = ([a, b], t) => a + b * t;
function endpoint(o, t, side) {
  const e = o.z[side],
    d = sub(I(e), I(t));
  if (!Number.isFinite(o.far) && (side ? t < e : t > e)) return side ? Infinity : -Infinity;
  if (t === e) return e;
  const r = (side ? t < e : t > e) ? o.far : o.near;
  return add(I(t), mul(d, I(r)))[side];
}
export function shadowGaps(X, Z, W, stops, work) {
  if (!(Z[0] < Z[1])) return [];
  const masks = [],
    lines = [
      [Z[0], 0, ...W],
      [Z[1], 0, ...W],
    ],
    knots = new Set(W);
  const event = (t) => {
    if (t > W[0] && t < W[1]) knots.add(t);
  };
  for (const { d, z } of stops) {
    work.tests++;
    if (d[1] <= 0 || d[0] > X[1] || Math.max(W[1], Z[1]) < z[0] || Math.min(W[0], Z[0]) > z[1]) continue;
    const near = Math.max(1, div(I(X[0]), I(d[1]))[0]),
      far = d[0] > 0 ? div(I(X[1]), I(d[0]))[1] : Infinity;
    const o = { near, far, z };
    if (endpoint(o, W[1], 0) > Z[1] || endpoint(o, W[0], 1) < Z[0]) continue;
    masks.push(o);
    for (const side of [0, 1]) {
      const e = z[side];
      for (const upper of [0, 1]) {
        const r = side === upper ? near : far;
        if (!Number.isFinite(r)) continue;
        const l = upper ? Math.max(W[0], e) : W[0],
          h = upper ? W[1] : Math.min(W[1], e);
        const line = [e * r, 1 - r, l, h, o];
        if (l < h && at(line, l) >= Z[0] && at(line, h) <= Z[1]) {
          lines.push(line);
        }
      }
    }
  }
  // Only exposed endpoint changes matter. Clip each proposed boundary
  // by the interiors of the other masks before introducing any event.
  // This floating calculation selects opportunities. The directed
  // endpoint checks below independently prove every retained width.
  function positive(l, h, a, b) {
    if (!b) return a > 0 ? [l, h] : [h, l];
    const t = -a / b;
    return b > 0 ? [Math.max(l, t), h] : [l, Math.min(h, t)];
  }
  for (const [a, b, L, H, owner] of lines.slice(2)) {
    let [lo, hi] = positive(L, H, a - Z[0], b);
    [lo, hi] = positive(lo, hi, Z[1] - a, -b);
    if (!(lo < hi)) continue;
    let open = [[lo, hi]];
    for (const o of masks) {
      if (o === owner || !open.length) continue;
      work.pairs++;
      // Split only at the two projected support corners. Between them
      // the lower and upper intercept each use a fixed depth ratio.
      const [p, q] = o.z,
        ends = [lo, ...[p, q].filter((t) => lo < t && t < hi), hi];
      for (let j = 1; j < ends.length; j++) {
        let l = ends[j - 1],
          h = ends[j];
        const u = l >= p ? o.far : o.near,
          v = h <= q ? o.far : o.near;
        if (Number.isFinite(u)) [l, h] = positive(l, h, a - u * p, b - 1 + u);
        if (Number.isFinite(v)) [l, h] = positive(l, h, v * q - a, 1 - v - b);
        if (!(l < h)) continue;
        open = open.flatMap(([x, y]) =>
          h <= x || l >= y ? [[x, y]] : [...(x < l ? [[x, l]] : []), ...(y > h ? [[h, y]] : [])],
        );
      }
    }
    for (const [l, h] of open) {
      event(l);
      event(h);
    }
  }
  const cuts = [...knots].sort((a, b) => a - b),
    out = [];
  work.events += cuts.length - 2;
  for (let i = 1; i < cuts.length; i++) {
    const l = cuts[i - 1],
      h = cuts[i],
      mid = l / 2 + h / 2;
    // Every possible gap separates a prefix of intervals ordered by
    // their left ends. Prefix maxima and suffix minima at both endpoints
    // enforce that same separation even when an event is misordered.
    const sorted = masks.map((o) => ({ o, v: endpoint(o, mid, 0) })).sort((a, b) => a.v - b.v);
    const bounds = [l, h].map((t) => {
      const lows = [Z[0]],
        highs = [];
      highs[sorted.length] = Z[1];
      for (const { o } of sorted) lows.push(Math.max(lows.at(-1), endpoint(o, t, 1)));
      for (let j = sorted.length - 1; j >= 0; j--)
        highs[j] = Math.min(highs[j + 1], endpoint(sorted[j].o, t, 0));
      return lows.map((x, j) => [x, highs[j]]);
    });
    for (let j = 0; j <= sorted.length; j++) {
      const A = bounds[0][j],
        B = bounds[1][j];
      if (A[1] <= A[0] && B[1] <= B[0]) continue;
      if (![...A, ...B].every(Number.isFinite)) {
        work.unbounded++;
        continue;
      }
      // If the gap opens inside this span, retain just the positive side
      // of its affine width using the inward root. No tolerance subdivision.
      let lo = l,
        hi = h;
      const a = sub(I(A[1]), I(A[0])),
        b = sub(I(B[1]), I(B[0]));
      if (A[1] < A[0] || B[1] < B[0]) {
        const t = A[1] < A[0] ? div(sub(I(0), a), sub(b, a)) : div(a, sub(a, b));
        const root = add(I(l), mul(t, sub(I(h), I(l))));
        if (A[1] < A[0]) lo = root[1];
        else hi = root[0];
        work.roots++;
      }
      if (!(hi > lo)) continue;
      out.push({ lo, hi, l, h, A, B });
    }
  }
  work.gaps += out.length;
  return out;
}

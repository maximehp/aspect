// For a parallel flight, test whether one finite physical edge controls
// the whole visibility transition. The opaque screen catches every ray
// below its inner edge. To escape every other candidate it suffices to
// clear the extreme outer edge at the nearest possible crossing plane.
import { interval as I, add, mul, div, pi } from '../elementary-interval.js';
import { halfplaneCut } from './finite-source-halfplane.js';
const axes = [0, 1, 2],
  zero = I(0);
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const sq = (a) => [Math.max(0, mul(a, a)[0]), mul(a, a)[1]];
function rectangleCut(Q, uv, k, j, forward, side, plane, edge) {
  const axis = axes.find((a) => !uv.includes(a));
  const center = uv.map((a) => mul(I(0.5), add(I(Q[a][0]), I(Q[a][1]))));
  const half = uv.map((a) => mul(I(0.5), sub(I(Q[a][1]), I(Q[a][0]))));
  return (P, upper) => {
    // sign * [(plane-Pk)(Qj-Pj) - (edge-Pj)(Qk-Pk)] > 0.
    const s = I(side * forward),
      u = mul(s, sub(plane, P[k])),
      v = mul(s, sub(P[j], edge));
    const factors = uv.map((a) => (a === j ? u : v));
    const c = factors.reduce((r, f, i) => add(r, mul(f, sub(center[i], P[uv[i]]))), zero);
    const coeff = factors.map((f, i) => mul(f, half[i]));
    const { mass, first } = halfplaneCut(c, coeff, upper);
    if (!mass[1] || (!upper && !mass[0])) return 0;
    const t = distance2(Q, P),
      h = sub(Q[axis], P[axis]);
    // The remaining squared offset is in [0,w²].
    let moment = mul(mass, sq(h));
    for (const [i, a] of uv.entries()) {
      const d = sub(center[i], P[a]);
      const linear = mul(mul(I(2), mul(d, half[i])), first[i]);
      moment = add(moment, add(linear, mul(mass, add(sq(d), [0, sq(half[i])[1]]))));
    }
    const area = mul(I(4), mul(...half)),
      scale = div(mul(area, sq(h)), pi);
    if (!upper) {
      const mean = Math.min(t[1], div(moment, mass)[1]);
      return Math.max(0, mul(scale, div(mass, sq(I(mean))))[0]);
    }
    // Chord of t^-2 is (l²+lh+h²-(l+h)t)/(l²h²).
    const l = I(t[0]),
      r = I(t[1]);
    const top = sub(mul(mass, add(add(sq(l), mul(l, r)), sq(r))), mul(add(l, r), moment));
    return Math.min(1, mul(scale, div(top, mul(sq(l), sq(r))))[1]);
  };
}
function distance2(Q, P) {
  return Q.reduce((s, q, j) => add(s, sq(sub(q, P[j]))), zero);
}
export function sheetEdgeMeasure(g, Q, P, blocks, screens) {
  if (g.a !== g.b || !blocks.length || distance2(Q, P)[0] <= 0) return;
  for (const face of screens) {
    const k = face.planeAxis;
    if (
      k === g.a ||
      g.uv.some((a) => a !== k && face.inner[a][0] >= face.inner[a][1]) ||
      face.inner[g.a][0] >= face.inner[g.a][1]
    )
      continue;
    const forward = Math.sign(Q[k][0] - P[k][0]),
      j = g.uv.find((a) => a !== k);
    const A = mul(I(forward), sub(face[k], P[k])),
      B = mul(I(forward), sub(Q[k], face[k]));
    if (A[0] <= 0 || B[0] <= 0) continue;
    const side = Math.sign(Q[j][0] - P[j][0]);
    if (!side || mul(I(side), sub(Q[j], P[j]))[0] <= 0) continue;
    const e = Number(side > 0);
    // The other three edges must contain the entire pencil.
    const inside = (a, b) => {
      const x = I(face.inner[a][b]);
      const test = add(mul(A, sub(Q[a], x)), mul(B, sub(P[a], x)));
      return b ? test[1] <= 0 : test[0] >= 0;
    };
    if (!inside(j, 1 - e) || !inside(g.a, 0) || !inside(g.a, 1)) continue;
    const plane = I((forward > 0 ? Math.min : Math.max)(...blocks.map((o) => o[k][Number(forward < 0)])));
    if (mul(I(forward), sub(plane, P[k]))[0] <= 0) continue;
    const edge = I((side > 0 ? Math.max : Math.min)(...blocks.map((o) => o[j][e])));
    const lower = rectangleCut(Q, g.uv, k, j, forward, side, plane, edge);
    const upper = rectangleCut(Q, g.uv, k, j, forward, side, face[k], I(face.inner[j][e]));
    return (cell) => [lower(cell, false), upper(cell, true)];
  }
}

// A real aperture clips the translated footprint of a finite refracted
// emitter. Its signed corners define one field on the entire dielectric.
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
import { pupilCollisionMeasure } from './pupil-collision-measure.js';
import { apertureBoundary } from './finite-window-sources.js';
import { clipRayInterval } from './refracted-volume-source.js';
const zero = I(0),
  one = I(1),
  neg = (q) => [-q[1], -q[0]],
  sub = (a, b) => add(a, neg(b));
const pos = (q) => [Math.max(0, q[0]), Math.max(0, q[1])];
const sq = (q) => {
  const r = [Math.max(0, q[0], -q[1]), Math.max(-q[0], q[1])];
  return mul(r, r);
};
const zeroRGB = () => [0, 0, 0];
const inner = (a, p) => [add(I(a[0]), I(p))[1], sub(I(a[1]), I(p))[0]];
const empty = (R) => R.some((q) => q[0] >= q[1]);

// Polynomial boundary primitive of two positive linear ramps on a chord.
// Bernstein products give both moments from the endpoint values.
export function rampMoments(span, lines, upper) {
  const e = upper ? 1 : 0,
    chosen = lines.map(([a, b]) => [I(a[e]), I(b[e])]);
  const S = clipRayInterval(span, chosen, upper);
  if (!S) return [0, 0];
  const [l, h] = S,
    width = sub(I(h), I(l));
  const [a, b] = chosen.map(([v, d]) => S.map((t) => pos(add(v, mul(d, I(t))))));
  const A = mul(a[0], b[0]),
    B = mul(a[1], b[1]),
    C = add(mul(a[0], b[1]), mul(a[1], b[0]));
  const M = div(mul(width, add(mul(I(2), add(A, B)), C)), I(6));
  const W = div(mul(sq(width), add(add(A, C), mul(I(3), B))), I(12));
  return [M[e], add(mul(I(l), M), W)[e]];
}
export function refractedPupilResponse(p, thickness, ior, albedo, sigma, entry, faces) {
  const { k, sign, t, face, plane, D, common } = p;
  const eta = I(ior),
    R2 = common.reduce((r, v) => add(r, sq(v)), one);
  const Q = sqrt(add(one, mul(sub(sq(eta), one), R2)));
  const slopes = common.map((v) => div(v, Q));
  const mid = slopes.map((q) => I(q[0] / 2 + q[1] / 2));
  const pad = slopes.map((q, j) => {
    const err = sub(q, mid[j]);
    return mul(I(thickness), I(Math.max(-err[0], err[1])))[1];
  });
  const W = p.W.map((v, j) => inner(v, pad[j]));
  if (empty(W)) return;
  const masks = p.masks
    .map((m) =>
      m.map((v, j) => [
        Math.max(W[j][0], sub(I(v[0]), I(pad[j]))[0]),
        Math.min(W[j][1], add(I(v[1]), I(pad[j]))[1]),
      ]),
    )
    .filter((m) => !empty(m));
  const offsets = common.map((v) => [mul(D, I(v[0]))[1], mul(D, I(v[1]))[0]]);
  if (empty(offsets)) return;
  const r = sqrt(R2),
    mu = div(one, r),
    ct = div(Q, mul(eta, r));
  if (ct[0] <= 0) return;
  const etendue = div(mu, mul(mul(mul(mul(I(4), pi), sq(eta)), ct), mul(sq(D), mul(R2, r))))[0];
  const drive = p.radiance.map((v, c) => Math.max(0, mul(mul(I(v), albedo[c]), I(etendue))[0]));
  if (!drive.some(Boolean)) return;
  const terms = [];
  for (const [y, row] of apertureBoundary(W, masks))
    for (const [z, n] of row) {
      if (!n) continue;
      for (let i = 0; i < 2; i++)
        for (let j = 0; j < 2; j++)
          terms.push({
            a: sub(I(offsets[0][i]), I(y)),
            b: sub(I(offsets[1][j]), I(z)),
            ends: [i, j],
            weight: n * (i === j ? 1 : -1),
          });
    }
  if (!terms.length) return;
  function coordinates(cell, d) {
    const h = mul(I(sign), sub(plane, cell[k])),
      dh = d ? mul(I(-sign), d[k]) : zero;
    const shifts = t.map((j, i) => [add(cell[j], mul(h, mid[i])), d ? add(d[j], mul(dh, mid[i])) : zero]);
    const admission = [];
    for (let i = 0; i < 2; i++) {
      const j = t[i],
        [lo, hi] = slopes[i];
      admission.push(
        [sub(add(cell[j], mul(h, I(lo))), I(face[i][0])), d ? add(d[j], mul(dh, I(lo))) : zero],
        [sub(I(face[i][1]), add(cell[j], mul(h, I(hi)))), d ? neg(add(d[j], mul(dh, I(hi)))) : zero],
      );
    }
    // The intersection of all translated pupils of an interval-valued
    // family still has affine edges. Its signed area can be integrated
    // with a single set of edges for every member of that family.
    const edges = shifts.map((line) => [line.map((q) => I(q[1])), line.map((q) => I(q[0]))]);
    for (let i = 0; i < 2; i++) {
      const [lo, hi] = edges[i];
      admission.push([add(sub(I(offsets[i][1]), I(offsets[i][0])), sub(hi[0], lo[0])), sub(hi[1], lo[1])]);
    }
    return { h, dh, edges, admission };
  }
  function point(cell) {
    const { h, admission, edges } = coordinates(cell);
    if (admission.some(([a]) => a[0] < 0)) return zeroRGB();
    let area = zero;
    for (const v of terms)
      area = add(
        area,
        mul(I(v.weight), mul(pos(add(edges[0][v.ends[0]][0], v.a)), pos(add(edges[1][v.ends[1]][0], v.b)))),
      );
    return drive.map((a, c) =>
      Math.max(0, mul(mul(I(a), pos(area)), beerEnclosure(Math.max(0, div(mul(sigma[c], h), ct)[1])))[0]),
    );
  }
  function chord(cell, d, L) {
    if (!(L > 0)) return zeroRGB();
    const { h, dh, admission, edges } = coordinates(cell, d);
    const span = clipRayInterval([0, L], admission, false);
    if (!span) return zeroRGB();
    let M = zero,
      F = zero;
    for (const v of terms) {
      const lines = [
        [add(edges[0][v.ends[0]][0], v.a), edges[0][v.ends[0]][1]],
        [add(edges[1][v.ends[1]][0], v.b), edges[1][v.ends[1]][1]],
      ];
      const lo = rampMoments(span, lines, false),
        hi = rampMoments(span, lines, true);
      M = add(M, mul(I(v.weight), [lo[0], hi[0]]));
      F = add(F, mul(I(v.weight), [lo[1], hi[1]]));
    }
    if (!(M[0] > 0)) return zeroRGB();
    const weighted = div(pos(F), M),
      s = [Math.max(span[0], weighted[0]), Math.min(span[1], weighted[1])];
    const path = add(s, div(pos(add(h, mul(s, dh))), ct));
    return drive.map((a, c) =>
      Math.max(0, mul(mul(mul(I(a), sigma[c]), M), beerEnclosure(Math.max(0, mul(sigma[c], path)[1])))[0]),
    );
  }
  const flux = p.radiance.map((v) => Math.max(0, div(mul(I(v), mu), mul(sq(D), mul(R2, r)))[0]));
  const profile = pupilCollisionMeasure(
    p,
    terms,
    mid,
    slopes,
    ct[0],
    flux,
    drive,
    sigma,
    eta,
    entry,
    faces,
    thickness,
  );
  return { source: p.source, drive, terms: terms.length, maskCount: masks.length, point, chord, profile };
}

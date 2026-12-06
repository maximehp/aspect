// Average angular area of an authored parallelogram over an entire straight
// flight on one side. Translate the origin along the flight. Radial flux
// through each swept edge accounts for the change of solid angle. Its
// remaining travel weight is affine on the sweep, so only first moments
// of flux are needed. All sides are implicit in the original four edges.
import { interval as I, add, mul, div, sqrt, angle, pi, logRatio } from '../elementary-interval.js';
const zero = I(0),
  one = I(1),
  two = I(2);
const neg = (a) => [-a[1], -a[0]];
const sub = (a, b) => add(a, neg(b));
const diff = (a, b) => a.map((x, j) => sub(x, b[j]));
const plus = (a, b) => a.map((x, j) => add(x, b[j]));
const dot = (a, b) => a.reduce((v, x, j) => add(v, mul(x, b[j])), zero);
const cross = (a, b) =>
  a.map((_, j) => {
    const k = (j + 1) % 3,
      l = (j + 2) % 3;
    return sub(mul(a[k], b[l]), mul(a[l], b[k]));
  });
const norm = (a) => sqrt(dot(a, a));
const scale = (a, k) => a.map((x) => mul(x, k));
const full = [0, mul(two, pi)[1]];

// Twice the signed half angle. Near an uncertain branch cut the
// enclosing hemisphere is always available to the caller.
export function orientedTriangleAngle(a, b, c, A, B, C, det) {
  const x = add(mul(A, mul(B, C)), add(mul(A, dot(b, c)), add(mul(B, dot(a, c)), mul(C, dot(a, b)))));
  if (x[0] > 0) return mul(two, angle(div(det, x)));
  if (det[0] > 0) return sub(pi, mul(two, angle(div(x, det))));
  if (det[1] < 0) return sub(mul(two, angle(div(x, neg(det)))), pi);
  return [-full[1], full[1]];
}
export function orientedApertureAngle(r, length, det) {
  const half = (j, k) => orientedTriangleAngle(r[0], r[j], r[k], length[0], length[j], length[k], det);
  return add(half(1, 2), half(2, 3));
}

// On R=A+u E+t W, grad(t)=N×E/|N|² with N=E×W.
// The tangent component of R/|R|³ is -grad(1/|R|).
// Integrate it by parts. Opposite sides reuse the same conormal.
function remaining(a, b, c, d, w, lengths) {
  const e = diff(b, a),
    N = cross(e, w),
    det = dot(a, N);
  const area2 = dot(N, N);
  if (!(area2[0] > 0)) {
    // A parallel edge sweeps no angular area. Bound a nearly parallel
    // sweep by its determinant over a separated enclosing box.
    const box = a.map((_, j) => [
      Math.min(a[j][0], b[j][0], c[j][0], d[j][0]),
      Math.max(a[j][1], b[j][1], c[j][1], d[j][1]),
    ]);
    const distance = norm(box.map(([l, h]) => I(Math.max(0, l, -h))));
    if (!(distance[0] > 0)) return [-full[1], full[1]];
    return mul([0, 0.5], div(det, mul(distance, mul(distance, distance))));
  }
  const omega = orientedApertureAngle([a, b, c, d], lengths, det);
  const g = scale(cross(N, e), div(one, area2));
  // Integral over the unit edge parameter of 1/|R|.
  function edge(i, j, L) {
    const s = add(lengths[i], lengths[j]),
      lo = sub(s, L);
    return div(logRatio(lo, add(s, L), mul(two, L)), L);
  }
  const E = norm(e),
    W = norm(w);
  const sides = plus(
    scale(e, sub(edge(0, 1, E), edge(2, 3, E))),
    scale(w, sub(edge(1, 2, W), edge(3, 0, W))),
  );
  const moment = mul(div(det, area2), dot(g, cross(sides, N)));
  return add(mul(add(one, dot(g, a)), omega), moment);
}

// For an exterior observer the first-hit directions of a convex solid
// are exactly its front faces, disjoint in angular measure. Each signed
// height is affine over the flight. Integrate a face only up to its
// horizon. Opposite fluxes on common full-duration edges cancel.
export function convexFlightAngle(facets) {
  const vertices = new Map();
  function vertex(p) {
    const key = p.map((x) => x.n + '/' + x.d).join(',');
    if (!vertices.has(key)) vertices.set(key, { i: vertices.size, x: p.map(I) });
    return vertices.get(key);
  }
  const faces = facets.map((f) => ({ n: f.normal, center: f.center.map(I), points: f.points.map(vertex) }));
  return (p, q) => {
    const pending = new Map();
    let total = zero;
    function sweep(u, v, start, end, span) {
      const a = diff(u.x, start),
        b = diff(v.x, start),
        c = diff(v.x, end),
        d = diff(u.x, end);
      const value = remaining(a, b, c, d, diff(start, end), [a, b, c, d].map(norm));
      // Viewed from outside the signed solid angle is negative.
      total = add(total, mul(span, value));
    }
    for (const { n, center, points } of faces) {
      let start = p,
        end = q,
        a = dot(n, diff(p, center)),
        b = dot(n, diff(q, center));
      if (Math.max(a[1], b[1]) <= 0) continue;
      if (a[0] <= 0) {
        [a, b] = [b, a];
        start = q;
        end = p;
      }
      if (!(a[0] > 0)) return full;
      const whole = b[0] >= 0;
      let span = one;
      if (!whole) {
        // The true end is either the height zero or the flight end.
        const cut = div(a, sub(a, [b[0], Math.min(0, b[1])]));
        span = [Math.max(0, cut[0]), Math.min(1, cut[1])];
        end = plus(start, scale(diff(end, start), span));
      }
      const r = diff(center, start),
        R = norm(r);
      for (let i = 0; i < points.length; i++) {
        const u = points[i],
          v = points[(i + 1) % points.length];
        const x = diff(u.x, start),
          y = diff(v.x, start);
        const det = dot(r, cross(diff(u.x, center), diff(v.x, center)));
        const angle = orientedTriangleAngle(r, x, y, R, norm(x), norm(y), det);
        total = sub(total, mul(span, angle));
        if (!whole || start !== p) sweep(u, v, start, end, span);
        else if (!pending.delete(v.i + ',' + u.i)) pending.set(u.i + ',' + v.i, [u, v]);
      }
    }
    for (const [u, v] of pending.values()) sweep(u, v, p, q, one);
    if (!total.every(Number.isFinite) || total[1] < 0 || total[0] > full[1]) return full;
    return [Math.max(0, total[0]), Math.min(full[1], total[1])];
  };
}

export function sweptAperture(center, u, v) {
  const corners = [
    diff(diff(center, u), v),
    diff(plus(center, u), v),
    plus(plus(center, u), v),
    plus(diff(center, u), v),
  ];
  const normal = scale(cross(u, v), I(4));
  function side(p, q, det) {
    const a = corners.map((x) => diff(x, p)),
      b = corners.map((x) => diff(x, q));
    const A = a.map(norm),
      B = b.map(norm),
      w = diff(p, q);
    let value = orientedApertureAngle(a, A, det);
    for (let i = 0; i < 4; i++) {
      const j = (i + 1) % 4;
      value = sub(value, remaining(a[i], a[j], b[j], b[i], w, [A[i], A[j], B[j], B[i]]));
    }
    const [lo, hi] = det[0] > 0 ? value : neg(value);
    if (!Number.isFinite(lo + hi) || lo > hi || hi < 0 || lo > full[1]) return full;
    return [Math.max(0, lo), Math.min(full[1], hi)];
  }
  return (p, q) => {
    const a = dot(diff(center, p), normal),
      b = dot(diff(center, q), normal);
    if ((a[0] > 0 && b[0] > 0) || (a[1] < 0 && b[1] < 0)) return side(p, q, a);
    // The unsigned angle changes branch at the physical plane. Approach
    // the cut from each open side. A single endpoint has zero line measure.
    if (a[1] < 0 && b[0] > 0) return crossing(q, p, b, a);
    if (a[0] > 0 && b[1] < 0) return crossing(p, q, a, b);
    if (a[0] > 0 || a[1] < 0) return nearPlane(p, q, a, b);
    if (b[0] > 0 || b[1] < 0) return nearPlane(q, p, b, a);
    return full;
  };
  function nearPlane(p, q, a, b) {
    const h = a[0] > 0 ? a[0] : -a[1],
      uncertain = Math.max(-b[0], b[1]);
    const omitted = Math.min(1, Math.max(1e-12, (2 * uncertain) / h));
    const t = I(1 - omitted),
      s = sub(one, t);
    if (add(mul(s, I(h)), mul(t, I(-uncertain)))[0] <= 0) return full;
    const end = plus(p, scale(diff(q, p), t));
    const value = add(mul(t, side(p, end, a)), mul(s, full));
    return [Math.max(0, value[0]), Math.min(full[1], value[1])];
  }
  function crossing(p, q, a, b) {
    const t = div(a, sub(a, b)),
      cut = plus(p, scale(diff(q, p), t));
    const result = add(mul(t, side(p, cut, a)), mul(sub(one, t), side(q, cut, b)));
    return [Math.max(0, result[0]), Math.min(full[1], result[1])];
  }
}

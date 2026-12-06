// Distance from an entire connector domain to a translated rounded
// core. The union of connectors between two convex apertures is their
// convex hull. Use only support points of the authored domains.
import { exact, addQ, subQ, mulQ, divQ, dotQ } from '../authored-scalar.js';
const zero = exact(0),
  one = exact(1);
const diff = (x, y) => x.map((q, j) => subQ(q, y[j]));
const scale = (x, k) => x.map((q) => mulQ(q, k));
const sum = (xs) => xs.reduce(addQ, zero);
const blend = (points, w) => points[0].map((_, j) => sum(points.map((p, i) => mulQ(p[j], w[i]))));

// The active points are affinely independent. A strictly improving
// support point lies off their affine span. Solve the Gram equations
// for the nearest point in the enlarged span (at most three unknowns).
function affine(points) {
  const v = points.slice(1).map((x) => diff(x, points[0]));
  const rows = v.map((x) => [...v.map((y) => dotQ(x, y)), subQ(zero, dotQ(x, points[0]))]);
  for (let i = 0; i < rows.length; i++) {
    const pivot = rows[i][i];
    rows[i] = rows[i].map((x) => divQ(x, pivot));
    for (let j = 0; j < rows.length; j++) if (i !== j) rows[j] = diff(rows[j], scale(rows[i], rows[j][i]));
  }
  const rest = rows.map((r) => r.at(-1));
  return [subQ(one, sum(rest)), ...rest];
}
function nearest(points, h, axis, stats) {
  const square = axis && dotQ(axis, axis);
  const project = (x) => (axis ? diff(x, scale(axis, divQ(dotQ(x, axis), square))) : x);
  function support(n) {
    if (stats) stats.supports++;
    let p = points[0],
      best = dotQ(n, p);
    for (const q of points.slice(1)) {
      const value = dotQ(n, q);
      if (subQ(value, best).n < 0n) {
        p = q;
        best = value;
      }
    }
    const original = p.map((x, j) => (n[j].n < 0n ? addQ(x, h[j]) : subQ(x, h[j])));
    return { original, x: project(original) };
  }
  let active = [support([one, zero, zero])],
    weights = [one];
  for (;;) {
    const n = blend(
      active.map((p) => p.x),
      weights,
    );
    const next = support(n);
    if (dotQ(n, diff(next.x, n)).n >= 0n) {
      const y = blend(
        active.map((p) => p.original),
        weights,
      );
      return { normal: n, distance2: dotQ(n, n), offset: axis && divQ(dotQ(y, axis), square) };
    }
    active.push(next);
    weights.push(zero);
    // Move toward the affine minimum until reaching it or dropping
    // a zero-weight constraint. Each accepted minimum strictly reduces
    // squared distance, and the support map has finitely many outputs.
    for (;;) {
      const target = affine(active.map((p) => p.x));
      if (target.every((x) => x.n >= 0n)) {
        weights = target;
        break;
      }
      let step = one;
      for (let i = 0; i < weights.length; i++)
        if (target[i].n < 0n) {
          const t = divQ(weights[i], subQ(weights[i], target[i]));
          if (subQ(t, step).n < 0n) step = t;
        }
      weights = weights.map((x, i) => addQ(x, mulQ(step, subQ(target[i], x))));
      active = active.filter((_, i) => weights[i].n);
      weights = weights.filter((x) => x.n);
    }
  }
}

// In the quotient by the translation axis a nearest point supplies
// a minimizer over all real family offsets. Convexity of distance
// then reduces the finite family to the two adjacent physical offsets.
export function intersectsFamily(g, vertices, t, stats, planes) {
  const local = (x) => g.axes.map((u) => dotQ(u, x)),
    axis = local(g.axis);
  const points = vertices.map((p) => local(diff(diff(p, g.center), scale(g.motion, t))));
  const radius2 = mulQ(g.radius, g.radius);
  const offset = (i) => addQ(g.offsets[i][0], mulQ(t, g.offsets[i][1]));
  function hit(i) {
    if (stats) stats.bodies++;
    const shift = scale(axis, offset(i));
    const q = nearest(
      points.map((p) => diff(p, shift)),
      g.h,
      undefined,
      stats,
    );
    if (subQ(q.distance2, radius2).n <= 0n) return true;
    // The supporting normal separates every offset behind this one.
    // The two nearest candidates straddle a global distance minimum.
    planes?.push({ g, normal: q.normal, index: i });
    return false;
  }
  if (g.offsets.length === 1) return hit(0);
  const q = nearest(points, g.h, axis, stats);
  if (subQ(q.distance2, radius2).n > 0n) {
    planes?.push({ g, normal: q.normal, index: 0 });
    return false;
  }
  let lo = 0,
    hi = g.offsets.length;
  while (lo < hi) {
    const mid = Math.floor((lo + hi) / 2);
    if (subQ(offset(mid), q.offset).n < 0n) lo = mid + 1;
    else hi = mid;
  }
  return (lo > 0 && hit(lo - 1)) || (lo < g.offsets.length && hit(lo));
}

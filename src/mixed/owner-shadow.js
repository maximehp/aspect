// Full umbra of a finite owner behind a convex sheet. Choose height h
// positive on the observer side. For each inward affine edge e, every
// line from X crosses inside iff e(X)+h(X) min_Y e(Y)/(-h(Y)) > 0.
// A box needs only its extreme supports. A ball uses the tangent of
// the joint height and edge projection. Strict tests preserve seams.
import { interval as I, add, mul, div, sqrt } from '../elementary-interval.js';
import { flightEdges, flightPoint } from './flight-admission.js';
const neg = (a) => [-a[1], -a[0]];
const sub = (a, b) => add(a, neg(b));
const dot = (a, b) => a.reduce((s, v, j) => add(s, mul(v, b[j])), I(0));
const sq = (a) => mul(a, a);
const zero = [I(0), I(0), I(0)];
function affine(edge) {
  const origin = edge(zero);
  const gradient = zero.map((_, j) => sub(edge(zero.map((_, k) => I(Number(k === j)))), origin));
  return [...gradient, origin];
}
const value = (row, p) => p.reduce((s, v, j) => add(s, mul(row[j], v)), row[3]);
function ballSlope(edge, center, radius, depth) {
  // e and h have orthogonal gradients. The smaller root solves
  // e(C)-lambda*d = R sqrt(|grad e|²+lambda²).
  const gradient = edge.slice(0, 3);
  const v = value(edge, center),
    r = I(radius),
    D = sub(sq(depth), sq(r));
  if (!(D[0] > 0)) return -Infinity;
  const root = sqrt(add(sq(v), mul(D, dot(gradient, gradient))));
  return div(sub(mul(v, depth), mul(r, root)), D)[0];
}
function shadow(owner, g) {
  const signed = [...g.unit, neg(dot(g.unit, g.origin))];
  const side = value(signed, owner.box);
  if (!(side[0] > 0 || side[1] < 0)) return;
  const height = side[1] < 0 ? signed : signed.map(neg);
  const cuts = flightEdges(g).map((f) => {
    const edge = affine(f);
    // The ratio of affine forms with positive denominator reaches its
    // minimum on a box at a corner. A spherical owner admits the tighter
    // joint support without choosing any contacts on it.
    let slope =
      owner.box.sphere && g.chart
        ? ballSlope(edge, owner.center, owner.radius, neg(value(height, owner.center)))
        : -Infinity;
    if (!Number.isFinite(slope)) {
      slope = Infinity;
      for (const x of owner.box[0])
        for (const y of owner.box[1])
          for (const z of owner.box[2]) {
            const p = [I(x), I(y), I(z)];
            slope = Math.min(slope, div(value(edge, p), neg(value(height, p)))[0]);
          }
    }
    return edge.map((v, j) => add(v, mul(I(slope), height[j])));
  });
  return [height, ...cuts];
}
function interval(cone, p, q) {
  let lo = 0,
    hi = 1;
  function requirePositive(x, y) {
    if (!Number.isFinite(x) || !Number.isFinite(y)) return false;
    if (x <= 0 && y <= 0) return false;
    if (x <= 0) lo = Math.max(lo, div(I(-x), sub(I(y), I(x)))[1]);
    if (y <= 0) hi = Math.min(hi, div(I(x), sub(I(x), I(y)))[0]);
    return lo < hi;
  }
  for (const row of cone) if (!requirePositive(value(row, p)[0], value(row, q)[0])) return;
  return [lo, hi];
}
export function ownerShadow(owner, opaque) {
  const cones = opaque.map((g) => shadow(owner, g)).filter(Boolean);
  return {
    count: cones.length,
    blocked(cell) {
      return cones.some((cone) => cone.every((row) => value(row, cell)[0] > 0));
    },
    // Integrate only the complement of the union. Endpoints have zero
    // longitudinal mass. Each span inherits its own angular measure.
    mean(p, q, measure) {
      const spans = [];
      for (const cone of cones) {
        const cut = interval(cone, p, q);
        if (cut) spans.push(cut);
      }
      if (!spans.length) return Infinity;
      spans.sort((a, b) => a[0] - b[0]);
      let left = 0,
        total = 0;
      function include(right) {
        if (right <= left) return;
        const mass = measure(flightPoint(p, q, left), flightPoint(p, q, right));
        if (mass > 0) total = add(I(total), mul(sub(I(right), I(left)), I(mass)))[1];
        else if (mass !== 0) total = Infinity;
      }
      for (const [a, b] of spans) {
        include(a);
        left = Math.max(left, b);
      }
      include(1);
      return total;
    },
  };
}

// At virtual eye X (signed real height a) and predecessor Y (height b)
// the crossing is (b X + a Y)/(a+b). Each finite edge therefore
// supplies an affine inequality along the entire flight, for every Y.
// Intersect the necessary times before charging any incident owner.
import { interval as I, add, mul, div, sqrt } from '../elementary-interval.js';
import { crossQ, dotQ, divQ } from '../authored-scalar.js';
const neg = (x) => [-x[1], -x[0]];
const sub = (a, b) => add(a, neg(b));
const dot = (a, b) => a.reduce((s, x, j) => add(s, mul(x, b[j])), I(0));
const relative = (x, o) => x.map((v, j) => sub(v, o[j]));
function chartNormals(g) {
  if (g.chart) {
    const { axisU: u, axisV: v } = g.chart,
      n = crossQ(u, v),
      d = dotQ(n, n);
    if (d.n)
      return [crossQ(v, n), crossQ(n, u)].flatMap((axis) => {
        const a = axis.map((x) => I(divQ(x, d)));
        return [a, a.map(neg)];
      });
  }
}
export function flightEdges(g) {
  const normals = chartNormals(g);
  if (normals) return normals.map((normal) => (p) => sub(I(1), dot(normal, relative(p, g.origin))));
  return g.box.flatMap(([l, h], j) => [(p) => sub(p[j], I(l)), (p) => sub(I(h), p[j])]);
}

// At a reflection the tangential crossing coordinate is a convex
// combination of the two endpoint projections, weighted by opposite
// heights. A common separating aperture edge excludes every winding.
export function reflectedAdmission(g) {
  const edges = chartNormals(g)?.map((normal) => ({ normal, length: sqrt(dot(normal, normal)) }));
  if (!edges) return () => true;
  function offset(node, { normal, length }) {
    const ball = node.box.sphere;
    const point = ball?.centre ?? node.box;
    const distance = sub(I(1), dot(normal, relative(point, g.origin)));
    return ball ? add(distance, mul(length, ball.radius))[1] : distance[1];
  }
  return (a, b) => edges.every((edge) => !(offset(a, edge) < 0 && offset(b, edge) < 0));
}
export function admittedFlight(edges, p, q, x, y) {
  const start = edges.map((f) => f(p)),
    end = edges.map((f) => f(q));
  return (offsets, h) => {
    let lo = 0,
      hi = 1;
    function restrict(a, b) {
      if (a < 0 && b < 0) return false;
      if (a < 0) {
        const span = sub(I(b), I(a));
        const lower = span[1] > 0 ? div(I(-a), I(span[1]))[0] : 0;
        if (lower > lo && Number.isFinite(lower)) lo = lower;
      } else if (b < 0) {
        const span = sub(I(a), I(b));
        const upper = span[0] > 0 ? div(I(a), I(span[0]))[1] : 1;
        if (upper < hi && Number.isFinite(upper)) hi = upper;
      }
      return hi > lo;
    }
    if (!restrict(x[1], y[1])) return;
    const b = [Math.max(0, h[0]), h[1]];
    for (let j = 0; j < edges.length; j++) {
      const a = add(mul(b, start[j]), mul(x, offsets[j]))[1];
      const z = add(mul(b, end[j]), mul(y, offsets[j]))[1];
      if (!restrict(a, z)) return;
    }
    return [lo, hi];
  };
}
export function flightPoint(p, q, t) {
  if (!t) return p;
  if (t === 1) return q;
  return p.map((x, j) => add(x, mul(I(t), sub(q[j], x))));
}

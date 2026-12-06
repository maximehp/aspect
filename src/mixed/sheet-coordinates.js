import { add, at, cross, dot, sub } from './geometry.js';
export function uvPoint(s, u, v) {
  const [a, b, c, d] = s.vertices;
  return at(at(a, sub(b, a), u), sub(at(d, sub(c, d), u), at(a, sub(b, a), u)), v);
}
export function uvOf(s, p) {
  // Solve the in-plane bilinear map, including the trapezoid on a deformed wedge.
  const [a, b, c, d] = s.vertices,
    e = sub(b, a),
    f = sub(d, a),
    g = add(sub(a, b), sub(c, d)),
    q = sub(p, a);
  const det = (x, y) => dot(cross(x, y), s.n);
  const A = -det(e, g),
    B = det(q, g) - det(e, f),
    C = det(q, f);
  const disc = Math.sqrt(Math.max(0, B * B - 4 * A * C));
  // The derivative of this quadratic is minus the oriented chart Jacobian.
  // On a convex face the root with negative derivative is the physical one.
  const u = B > 0 && A !== 0 ? (-B - disc) / (2 * A) : (-2 * C) / (B - disc),
    h = at(f, g, u);
  return [u, dot(at(q, e, -u), h) / dot(h, h)];
}

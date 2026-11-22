// Homogeneous integer coordinates for incidence of authored rational geometry.
import { exact } from './authored-scalar.js';
export const dot = (a, b) => a.reduce((s, x, i) => s + x * b[i], 0n);
export const cross = (a, b) => [
  a[1] * b[2] - a[2] * b[1],
  a[2] * b[0] - a[0] * b[2],
  a[0] * b[1] - a[1] * b[0],
];
export const abs = (x) => (x < 0n ? -x : x);
function gcd(a, b) {
  a = abs(a);
  b = abs(b);
  while (b) {
    const r = a % b;
    a = b;
    b = r;
  }
  return a;
}
export function primitive(v, sign = 1n) {
  const g = v.reduce(gcd, 0n);
  return g ? v.map((x) => (x * sign) / g) : v;
}
export function point(x) {
  const v = x.map(exact),
    w = v.reduce((s, q) => (s / gcd(s, q.d)) * q.d, 1n);
  return primitive([...v.map((q) => q.n * (w / q.d)), w]);
}
export function plane(n, p) {
  return primitive([...n.map((x) => x * p[3]), -dot(n, p)]);
}

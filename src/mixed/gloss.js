// Heitz, Dupuy, Hill and Neubelt, SIGGRAPH 2016. The fitted coefficients
// represent a unit-reflectance GGX conductor. See assets/ltc/LICENSE.
import { add, at, cross, dot, frame, scale, unit } from './geometry.js';
export function ltcProfile(alpha, table) {
  const x = 63 * Math.sqrt(alpha),
    i = Math.min(62, Math.floor(x)),
    f = x - i;
  return Array.from({ length: 64 }, (_, j) =>
    Array.from({ length: 5 }, (_, k) => {
      const t = table[k < 4 ? 0 : 1],
        p = 4 * (64 * j + i) + (k % 4);
      return (1 - f) * t[p] + f * t[p + 4];
    }),
  );
}
export function ltcTransform(n, view, profile) {
  const c = Math.max(0, Math.min(1, dot(n, view))),
    y = 63 * Math.sqrt(1 - c),
    i = Math.min(62, Math.floor(y)),
    f = y - i;
  const t = profile[i].map((v, k) => v + (profile[i + 1][k] - v) * f);
  const u = c > 1 - 1e-10 ? frame(n)[0] : unit(at(view, n, -c)),
    v = cross(n, u);
  return {
    map: (d) => [t[0] * dot(d, u) + t[2] * dot(d, n), dot(d, v), t[1] * dot(d, u) + t[3] * dot(d, n)],
    magnitude: t[4],
  };
}
export function ggx(n, wo, wi, alpha) {
  const co = dot(n, wo),
    ci = dot(n, wi);
  if (co <= 0 || ci <= 0) return 0;
  const h = unit(add(wi, wo)),
    ch = Math.max(0, dot(n, h)),
    a = alpha * alpha;
  const D = a / (Math.PI * (1 + (a - 1) * ch * ch) ** 2);
  const G1 = (c) => (2 * c) / (c + Math.sqrt(a + (1 - a) * c * c));
  return (D * G1(ci) * G1(co)) / (4 * co);
}

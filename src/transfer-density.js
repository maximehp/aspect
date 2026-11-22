import { rationalField } from './quadratic-scalar.js';
// Direct lamp and reciprocal diffuse exchange use exact directional signs.
// The physical cosines are homogeneous in each supplied normal. This also
// avoids rounding a grazing dot product before its geometric sign is known.
import { mutuallyObstructed } from './optical-incidence.js';
import { roundedPositive } from './rounded-elementary.js';
export function squaredLamp(p, n, support, lamp, rho, intensity, field = rationalField) {
  const { from, add, sub, mul, div, sign } = field;
  const dot = (a, b) => a.reduce((s, x, k) => add(s, mul(x, b[k])), from(0));
  const d = lamp.map((x, k) => sub(from(x), from(p[k])));
  let normal = n.map(from);
  if (support) {
    const a = support.map((v) => from({ n: v, d: 1n }));
    normal = sign(dot(a, normal)) > 0 ? a : a.map((v) => sub(from(0), v));
  }
  const h = dot(normal, d);
  if (sign(h) <= 0) return null;
  const r2 = dot(d, d),
    den = mul(dot(normal, normal), mul(r2, mul(r2, r2)));
  return rho.map((x, k) => {
    const gain = mul(h, mul(from(x), from(intensity[k])));
    return div(mul(gain, gain), den);
  });
}
// The nonnegative unit kernel is sqrt(squaredCosineDensity) / pi.
export function squaredCosineDensity(geometry, i, p, n, j, q, m, extension) {
  if (i === j) return null;
  const field = extension ?? rationalField,
    { from, add, sub, mul, div, sign } = field;
  const dot = (a, b) => a.reduce((s, x, k) => add(s, mul(x, b[k])), from(0));
  const d = q.map((v, k) => sub(from(v), from(p[k])));
  const a = n.map(from),
    b = m.map(from),
    h = dot(a, d),
    w = dot(b, d);
  if (sign(h) <= 0 || sign(w) >= 0 || mutuallyObstructed(geometry, i, p, j, q, extension)) return null;
  const r2 = dot(d, d),
    z = div(mul(h, w), mul(r2, r2));
  return div(mul(z, z), mul(dot(a, a), dot(b, b)));
}
export function kernelExpression(geometry, i, p, n, j, q, m, extension) {
  const field = extension ?? rationalField;
  const k2 = squaredCosineDensity(geometry, i, p, n, j, q, m, extension);
  if (k2 === null) return null;
  return (ctx) => {
    const v = field.enclose(k2, ctx);
    return v[0] < 0n ? null : ctx.ratio(ctx.sqrt(v), ctx.pi);
  };
}

export function visibleKernel(...args) {
  const expression = kernelExpression(...args);
  return expression ? roundedPositive(expression) : 0;
}

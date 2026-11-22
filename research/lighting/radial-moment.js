import { transferIntegral } from '../../src/light-work.js';
// Closed area moments of one or two affine heights divided by a power of
// s + |p-a|². All integrations finish at scene compilation.
import { cross, dot, sub, unit } from '../../src/cpu-geometry.js';

export const addScaled = (p, n, h) => p.map((x, k) => x + h * n[k]);
export const distance2 = (p, q) => {
  const d = sub(p, q);
  return dot(d, d);
};
const tangent = (a, n) => addScaled(a, n, -dot(a, n));
const height = (law, p) => dot(law.n, sub(p, law.origin));

export function solidAngle(poly, eye) {
  transferIntegral();
  if (poly.length < 3) return 0;
  const d = poly.map((p) => unit(sub(p, eye))),
    a = d[0];
  let sum = 0;
  for (let j = 1; j + 1 < d.length; j++)
    sum +=
      2 *
      Math.atan2(dot(a, cross(d[j], d[j + 1])), 1 + dot(a, d[j]) + dot(d[j], d[j + 1]) + dot(d[j + 1], a));
  return Math.abs(sum);
}
export function radialMoment(vertices, n, anchor, s, law, other) {
  transferIntegral();
  if (vertices.length < 3) return 0;
  const z = dot(n, sub(vertices[0], anchor)),
    origin = addScaled(anchor, n, z);
  const h2 = s + z * z,
    m = other ? 4 : 2;
  const a = tangent(law.n, n),
    A = height(law, origin);
  const b = other && tangent(other.n, n),
    B = other && height(other, origin);
  const flux = [0, 0, 0, 0],
    area = [0, 0, 0, 0, 0];
  let linearA = 0,
    linearB = 0,
    quadratic = 0;
  for (let i = 0; i < vertices.length; i++) {
    const p = sub(vertices[i], origin),
      d = sub(vertices[(i + 1) % vertices.length], vertices[i]);
    const length = Math.hypot(...d);
    if (!length) continue;
    const e = d.map((x) => x / length),
      outward = cross(e, n);
    const v = dot(p, outward),
      u = dot(p, e),
      w = u + length;
    const c = h2 + v * v,
      root = Math.sqrt(c),
      du = c + u * u,
      dw = c + w * w;
    // atan2 is stable for close endpoints as well as a segment across the origin.
    const integral = [0, Math.atan2(root * length, c + u * w) / root];
    for (let j = 2; j < m; j++)
      integral[j] =
        (w / dw ** (j - 1) - u / du ** (j - 1) + (2 * j - 3) * integral[j - 1]) / (2 * (j - 1) * c);
    for (let j = 1; j < m; j++) flux[j] += v * integral[j];
    const scale = integral[m - 1] / (2 * (m - 1));
    linearA -= dot(a, outward) * scale;
    if (other) {
      linearB -= dot(b, outward) * scale;
      const first = (du ** (2 - m) - dw ** (2 - m)) / (2 * (m - 2));
      quadratic -=
        (dot(a, outward) * (dot(b, outward) * v * integral[m - 1] + dot(b, e) * first)) / (2 * (m - 1));
    }
  }
  for (let j = 2; j <= m; j++) area[j] = (flux[j - 1] + (2 * j - 4) * area[j - 1]) / (2 * (j - 1) * h2);
  if (!other) return Math.max(0, A * area[m] + linearA);
  quadratic += (dot(a, b) * area[m - 1]) / (2 * (m - 1));
  return Math.max(0, A * B * area[m] + B * linearA + A * linearB + quadratic);
}

// Integral of an affine law over a plane polygon with radial weight D^(-7/2).
// The solid angle supplies the 3/2 moment. Two applications of Green's
// identity give the other moments and the affine boundary flux.
export function halfPowerMoment(vertices, n, o, h2, law) {
  transferIntegral();
  const H = Math.sqrt(h2);
  const area3 = solidAngle(vertices, addScaled(o, n, H)) / H;
  let flux3 = 0,
    flux5 = 0,
    linear = 0;
  const grad = tangent(law.n, n);
  for (let j = 0; j < vertices.length; j++) {
    const p = sub(vertices[j], o),
      d = sub(vertices[(j + 1) % vertices.length], vertices[j]);
    const length = Math.hypot(...d);
    if (!length) continue;
    const e = d.map((v) => v / length),
      outward = cross(e, n),
      v = dot(p, outward),
      u = dot(e, p),
      w = u + length;
    const c = h2 + v * v,
      du = c + u * u,
      dw = c + w * w;
    const edge3 = (w / Math.sqrt(dw) - u / Math.sqrt(du)) / c;
    const edge5 = (w / dw ** 1.5 - u / du ** 1.5 + 2 * edge3) / (3 * c);
    flux3 += v * edge3;
    flux5 += v * edge5;
    linear -= (dot(grad, outward) * edge5) / 5;
  }
  const area5 = (flux3 + area3) / (3 * h2),
    area7 = (flux5 + 3 * area5) / (5 * h2);
  return Math.max(0, height(law, o) * area7 + linear);
}

import { transferIntegral } from '../../src/light-work.js';
// Zeroth, first and second spatial moments of actual supplied illumination.
// The normal numerator of a destination sheet is affine on the source sheet.
import { dot, sub, cross, unit } from '../../src/cpu-geometry.js';
import { addScaled, distance2, halfPowerMoment, solidAngle } from './radial-moment.js';
export function lampMoments(poly, n, lamp, law) {
  transferIntegral();
  const h = dot(n, sub(poly[0], lamp)),
    o = addScaled(lamp, n, h),
    H = Math.abs(h);
  const a = addScaled(law.n, n, -dot(law.n, n)),
    A = dot(law.n, sub(o, law.origin));
  const omega = solidAngle(poly, lamp),
    scalar = omega / H;
  let potential = -h * h * scalar,
    first = [0, 0, 0],
    second = [0, 0, 0],
    trace = [0, 0, 0];
  for (let j = 0; j < poly.length; j++) {
    const d = sub(poly[(j + 1) % poly.length], poly[j]),
      L = Math.hypot(...d);
    if (!L) continue;
    const e = d.map((x) => x / L),
      normal = cross(e, n),
      p = sub(poly[j], o);
    const v = dot(normal, p),
      u = dot(e, p),
      w = u + L,
      c = h * h + v * v;
    const r = Math.sqrt(c + u * u),
      R = Math.sqrt(c + w * w);
    const line = 2 * Math.atanh(L / (r + R)),
      change = ((w + u) * L) / (R + r);
    potential += v * line;
    first = addScaled(first, normal, -line);
    second = addScaled(second, normal, -(dot(a, normal) * v * line + dot(a, e) * change));
    trace = addScaled(trace, normal, (w * R - u * r + c * line) / 2);
  }
  const mass = A * scalar + dot(a, first);
  if (!(mass > 0)) return null;
  const mean = first.map((x, k) => (A * x + second[k] + a[k] * potential) / mass);
  const moment = (A * potential + dot(a, trace)) / mass - h * h;
  const variance = moment - dot(mean, mean);
  if (!(variance > 0) || !Number.isFinite(variance)) return null;
  return { anchor: o.map((x, k) => x + mean[k]), scale: variance, mass: H * mass };
}
// Integrate polynomial forcing in the author's chart, including the RGB
// ceiling. A fan evaluates simplex monomial identities at physical vertices.
const factorial = [1];
for (let i = 1; i <= 12; i++) factorial.push(i * factorial[i - 1]);
function product(a, b) {
  const c = new Map();
  for (const [i, x] of a) for (const [j, y] of b) c.set(i + j, (c.get(i + j) ?? 0) + x * y);
  return c;
}
export function emissionMoments(v, s, law) {
  transferIntegral();
  const origin = s.center,
    zero = () => [0, 0, 0, 0, 0],
    totals = [zero(), zero(), zero()];
  for (let i = 1; i + 1 < v.length; i++) {
    const p = sub(v[0], origin),
      d = sub(v[i], v[0]),
      e = sub(v[i + 1], v[0]);
    const jac = Math.hypot(...cross(d, e));
    const affine = (a, b, c) =>
      new Map([
        [0, a],
        [16, b],
        [1, c],
      ]);
    const P = p.map((x, k) => affine(x, d[k], e[k]));
    const h = affine(dot(law.n, sub(v[0], law.origin)), dot(law.n, d), dot(law.n, e));
    const integral = (poly) =>
      [...poly].reduce((z, [key, x]) => {
        const j = key >> 4,
          k = key % 16;
        return z + (x * factorial[j] * factorial[k]) / factorial[j + k + 2];
      }, 0) * jac;
    for (const t of s.emission) {
      let w = h;
      for (let k = 0; k < 3; k++) for (let j = 0; j < t.powers[k]; j++) w = product(w, P[k]);
      const m = [integral(w)],
        wP = P.map((a) => product(w, a));
      m.push(
        ...wP.map(integral),
        wP.reduce((z, a, k) => z + integral(product(a, P[k])), 0),
      );
      for (let k = 0; k < 3; k++) for (let j = 0; j < 5; j++) totals[k][j] += t.rgb[k] * m[j];
    }
  }
  return totals.map(([mass, ...v]) => {
    if (!(mass > 0)) return null;
    const delta = v.slice(0, 3).map((x) => x / mass),
      scale = v[3] / mass - dot(delta, delta);
    return scale > 0 ? { mass, scale, anchor: origin.map((x, k) => x + delta[k]) } : null;
  });
}

// Source-specific positive transfer. Scale each quadratic by its normal
// distance before combining its 3/2 and 2 powers by weighted AM-GM.
export function lampRadialTest(vertices, n, lamp, pole, scale, law) {
  const a = dot(n, sub(lamp, vertices[0])),
    b = dot(n, sub(pole, vertices[0]));
  const a2 = a * a,
    b2 = scale + b * b;
  if (!a2 || !(b2 > 0)) return 0;
  const l = addScaled(lamp, n, -a),
    p = addScaled(pole, n, -b);
  const c = b2 / a2,
    D = (3 * c + 4) / 7,
    w = (3 * c) / (3 * c + 4);
  const o = addScaled(p, sub(l, p), w);
  const h2 = w * a2 + (1 - w) * b2 + w * (1 - w) * distance2(l, p);
  return ((Math.abs(a) * c ** 1.5) / D ** 3.5) * halfPowerMoment(vertices, n, o, h2, law);
}

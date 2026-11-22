// Closed endpoint primitives for a spatial polynomial on a visible plane.
import { dot, cross, unit, sub } from './cpu-geometry.js';
import { imagLi2 } from './dilogarithm.js';
import { at, cosineMeasure } from './angular-aperture.js';
import { addArcMoments } from './arc-moments.js';
import { split } from '../research/lighting/aperture-partition.js';
const indices = Array.from({ length: 5 }, (_, n) =>
  Array.from({ length: n + 1 }, (_, j) => [n - j, j]),
).flat();
const table = () => Array.from({ length: 5 }, () => new Float64Array(5));
function angularLog(u, b, h) {
  if (b === 0) return 0;
  const t = Math.atan2(u, Math.abs(b)),
    l = -2 * Math.asinh(Math.abs(b) / h),
    s = Math.exp(l),
    x = -Math.cos(2 * t),
    y = -Math.sin(2 * t);
  return (Math.sign(b) * (-t * l + imagLi2(x, y) - imagLi2(s * x, s * y))) / 2;
}
function times(a, b) {
  const c = new Float64Array(a.length + b.length - 1);
  for (let i = 0; i < a.length; i++) for (let j = 0; j < b.length; j++) c[i + j] += a[i] * b[j];
  return c;
}
export function emittedMeasure(p, n, s, polygon, arcs) {
  if (!arcs && s.emission.every((t) => t.powers.every((a) => a === 0))) {
    const m = cosineMeasure(p, n, s, polygon);
    return [0, 1, 2].map((k) => s.emission.reduce((v, t) => v + t.rgb[k] * m, 0));
  }
  const N = unit(cross(s.axisU, s.axisV)),
    U = unit(s.axisU),
    V = cross(N, U),
    height = dot(N, sub(p, s.center)),
    h = Math.abs(height);
  if (!h) return [0, 0, 0];
  const c = dot(n, sub(s.center, p)),
    a = dot(n, s.axisU),
    b = dot(n, s.axisV);
  const foot = p.map((x, i) => x - height * N[i]),
    origin = sub(s.center, foot);
  const bx = table(),
    by = table(),
    I = table(),
    J = table(),
    mom = { bx, by, I, J, area: 0, difference: 0 };
  const lines = [];
  if (arcs) {
    for (const arc of arcs) {
      const coordinate = (d) =>
        arc.w.map((w, i) => dot(origin, d) * w + dot(s.axisU, d) * arc.x[i] + dot(s.axisV, d) * arc.y[i]);
      const x = coordinate(U),
        y = coordinate(V),
        w = arc.w;
      if (!w[1] && !w[2] && !x[2] && !y[2]) {
        lines.push([(x[0] - x[1]) / w[0], (y[0] - y[1]) / w[0], (x[0] + x[1]) / w[0], (y[0] + y[1]) / w[0]]);
        continue;
      }
      if (!addArcMoments({ x, y, w }, h, mom)) return null;
    }
  } else {
    const poly = polygon.some(([x, y]) => a * x + b * y + c < 0)
      ? split(polygon, a, b, c, 0, false)[0]
      : polygon;
    if (poly.length < 3) return [0, 0, 0];
    const local = poly.map(([u, v]) => {
      const r = sub(at(s, u, v), foot);
      return [dot(r, U), dot(r, V)];
    });
    for (let k = 0; k < local.length; k++) lines.push([...local[k], ...local[(k + 1) % local.length]]);
  }
  for (const [x, y, xx, yy] of lines) {
    const len = Math.hypot(xx - x, yy - y);
    if (!len) continue;
    const A = (xx - x) / len,
      B = (yy - y) / len,
      t0 = A * x + B * y,
      t1 = t0 + len,
      dist = B * x - A * y,
      X = B * dist,
      Y = -A * dist,
      d = Math.hypot(h, dist);
    const log0 = Math.log(t0 * t0 + d * d),
      log1 = Math.log(t1 * t1 + d * d),
      angle = Math.atan2(d * len, d * d + t0 * t1);
    const L = [angle / d, (log1 - log0) / 2];
    for (let i = 2; i <= 3; i++) L[i] = (t1 ** (i - 1) - t0 ** (i - 1)) / (i - 1) - d * d * L[i - 2];
    const H = t1 * log1 - t0 * log0 - 2 * len + 2 * d * angle,
      H1 = ((t1 * t1 + d * d) * (log1 - 1) - (t0 * t0 + d * d) * (log0 - 1)) / 2;
    const HX = X * H + A * H1,
      HY = Y * H + B * H1;
    J[0][0] += angularLog(t1, dist, h) - angularLog(t0, dist, h);
    J[1][0] += (B * H) / 2;
    J[0][1] -= (A * H) / 2;
    J[1][1] += (B * HY) / 2;
    mom.difference += (B * HX + A * HY) / 2;
    mom.area += (dist * len) / 2;
    I[0][0] += (dist * L[0]) / (2 * h * h);
    const xp = [[1]],
      yp = [[1]];
    for (let i = 1; i <= 3; i++) {
      xp.push(times(xp[i - 1], [X, A]));
      yp.push(times(yp[i - 1], [Y, B]));
    }
    for (const [i, j] of indices) {
      if (i + j > 3) continue;
      const integral = times(xp[i], yp[j]).reduce((z, v, k) => z + v * L[k], 0);
      bx[i][j] += B * integral;
      by[i][j] -= A * integral;
    }
  }
  const { area, difference } = mom;
  J[2][0] = (area - h * h * J[0][0] + difference) / 2;
  J[0][2] = (area - h * h * J[0][0] - difference) / 2;
  for (const [i, j] of indices) {
    if (i) I[i][j] = ((i > 1 ? (i - 1) * J[i - 2][j] : 0) - bx[i - 1][j]) / 2;
    else if (j) I[i][j] = ((j > 1 ? (j - 1) * J[i][j - 2] : 0) - by[i][j - 1]) / 2;
  }
  const cosine = [-height * dot(n, N), dot(n, U), dot(n, V)],
    result = [0, 0, 0],
    offset = sub(foot, s.center);
  for (const term of s.emission) {
    let poly = table();
    poly[0][0] = 1;
    for (const [dim, power] of term.powers.entries())
      for (let m = 0; m < power; m++) {
        const next = table();
        for (const [i, j] of indices) {
          const v = poly[i][j];
          if (!v) continue;
          next[i][j] += v * offset[dim];
          next[i + 1][j] += v * U[dim];
          next[i][j + 1] += v * V[dim];
        }
        poly = next;
      }
    let integral = 0;
    for (const [i, j] of indices)
      if (poly[i][j])
        integral += poly[i][j] * (cosine[0] * I[i][j] + cosine[1] * I[i + 1][j] + cosine[2] * I[i][j + 1]);
    for (let k = 0; k < 3; k++) result[k] += (term.rgb[k] * h * integral) / Math.PI;
  }
  return result;
}

// At any receiver all points of a planar emitter have the same normal
// depth z. The emitter spans affine intervals in the two tangent slopes.
// Keep inverse square and normal-incidence Beer factors exact. The shared
// smooth response only depends on the two slopes and distance to the pane.
import { dot, sub, cross, scale, unit } from './geometry.js';
import { sourceMoments } from './source-moment-field.js';
const mag = (v) => Math.hypot(...v);
const choose = (n, k) => {
  let v = 1;
  for (let j = 1; j <= k; j++) v *= (n + 1 - j) / j;
  return v;
};
const rangesOf = (rows) =>
  rows[0].map((_, k) => [Math.min(...rows.map((v) => v[k])), Math.max(...rows.map((v) => v[k]))]);
export function displacementKernel(
  { points, emitters, activePoints, activeEmitters, U, V, A, B, G, lamp, gate, floor, sigma, order },
  cache,
) {
  const u = unit(U),
    v = unit(V),
    n = scale(lamp.n, -1),
    su = mag(U),
    sv = mag(V);
  if (Math.abs(dot(u, v)) > 8e-15 || Math.max(Math.abs(dot(u, n)), Math.abs(dot(v, n))) > 8e-15) return;
  const coordinates = (ps, qs) =>
    ps.flatMap((p) =>
      qs.map((q) => {
        const d = sub(q, p),
          z = dot(d, n);
        return [dot(d, u) / z, dot(d, v) / z, G - dot(p, A), z];
      }),
    );
  const bounds = rangesOf(coordinates(points, emitters));
  if (!(bounds[3][0] > 1e-8)) return;
  const ranges = bounds.slice(0, 3);
  const identity = JSON.stringify([
    order,
    U,
    V,
    A,
    B,
    n,
    gate.m.ior,
    gate.m.transmittance,
    floor.m.color,
    sigma,
  ]);
  let law = cache?.physical;
  const reused =
    law?.identity === identity && ranges.every(([l, h], i) => l >= law.ranges[i][0] && h <= law.ranges[i][1]);
  if (!reused) {
    const mid = ranges.map(([l, h]) => (l + h) / 2),
      half = ranges.map(([l, h]) => (h - l) / 2 + 2e-12);
    const J = sourceMoments(order, 3),
      C = J.constant,
      add = J.add,
      times = J.scale,
      mul = J.mul;
    const minus = (a, b) => add(a, times(b, -1)),
      sq = (a) => mul(a, a),
      inv = (a) => J.series(a, -1);
    const [x, y, h] = mid.map((m, k) => add(C(m), times(J.variable(k), half[k])));
    const projection = (e) => add(C(dot(e, n)), add(times(x, dot(e, u)), times(y, dot(e, v))));
    const length2 = add(C(1), add(sq(x), sq(y))),
      den = projection(A);
    if (den.c[0] - (den.norm - Math.abs(den.c[0])) - den.error <= 0) return;
    const sec2 = mul(length2, sq(inv(den))),
      sec = J.series(sec2, 0.5),
      sec0 = sec.c[0];
    const eta = gate.m.ior,
      w = J.series(add(C(1), times(sec2, eta * eta - 1)), 0.5);
    const polarized = (m) => sq(mul(minus(C(m), w), inv(add(C(m), w))));
    const R = times(add(polarized(1), polarized(eta * eta)), 0.5);
    const pane = mul(minus(C(1), R), inv(add(C(1), R)));
    const common = times(mul(mul(projection(B), sq(inv(length2))), pane), (su * sv) / Math.PI);
    const air = mul(h, minus(sec, C(sec0)));
    const kernels = sigma.map((s, k) =>
      times(mul(common, J.series(times(air, -s), 'exp')), floor.m.color[k] * gate.m.transmittance[k]),
    );
    const terms = J.powers
      .map(([x, y, h], i) => ({ x, y, h, c: kernels.map((f) => f.c[i]) }))
      .filter((t) => t.c.some((c) => c !== 0));
    const comb = Array.from({ length: order + 1 }, (_, i) =>
      Array.from({ length: i + 1 }, (_, j) => choose(i, j)),
    );
    const delta = [su, sv].map((l, i) => l / (bounds[3][0] * half[i]));
    // Bound accumulation after translating the clipped emitter moments.
    // A contained interval has delta <= 2 apart from endpoint rounding.
    for (let k = 0; k < 3; k++)
      kernels[k].error +=
        terms.reduce(
          (s, t) =>
            s +
            Math.abs(t.c[k]) *
              Math.max(3.0000001, 1 + delta[0]) ** t.x *
              Math.max(3.0000001, 1 + delta[1]) ** t.y,
          0,
        ) *
        (64 + 8 * terms.length) *
        Number.EPSILON;
    law = {
      identity,
      ranges: ranges.map((_, k) => [mid[k] - half[k], mid[k] + half[k]]),
      kernels,
      terms,
      comb,
      mid,
      half,
      sec0,
      stats: {
        ...J.stats,
        translatedMomentTerms: ((order + 1) * (order + 2) * (order + 3)) / 3,
        binomialProducts: 0,
      },
    };
    if (cache) cache.physical = law;
  }
  const { kernels, terms, comb, mid, half, sec0, stats } = law;
  // The coefficient law covers the whole authenticated sweep. Enclose
  // its value on the actual donor without building any new coefficients.
  const local = activePoints ? rangesOf(coordinates(activePoints, activeEmitters ?? emitters)) : bounds;
  if (local.some(([l, h], k) => l < bounds[k][0] - 2e-12 || h > bounds[k][1] + 2e-12)) return;
  const [z0, z1] = local[3],
    [h0, h1] = local[2];
  const amp = (k, h, z) => Math.exp(-sigma[k] * h * sec0) / (z * z);
  const limits = [0, 1].map(() => [0, 0, 0]);
  if (activePoints) {
    const powers = local.slice(0, 3).map(([l, h], k) => {
      const a = (l - mid[k]) / half[k] - 2e-10,
        b = (h - mid[k]) / half[k] + 2e-10;
      return Array.from({ length: order + 1 }, (_, m) => {
        const x = a ** m,
          y = b ** m;
        return [m > 0 && m % 2 === 0 && a < 0 && b > 0 ? 0 : Math.min(x, y), Math.max(x, y)];
      });
    });
    for (const { x, y, h, c } of terms) {
      const products = powers[0][x].flatMap((a) =>
        powers[1][y].flatMap((b) => powers[2][h].map((d) => a * b * d)),
      );
      const lo = Math.min(...products),
        hi = Math.max(...products);
      for (let k = 0; k < 3; k++) {
        limits[0][k] += Math.min(c[k] * lo, c[k] * hi);
        limits[1][k] += Math.max(c[k] * lo, c[k] * hi);
      }
    }
  }
  const boundsKernels = kernels.map((f, k) => {
    const width = f.norm - Math.abs(f.c[0]) + f.error;
    const slack = f.error + 2e-10 * f.norm;
    const l = activePoints ? Math.max(f.c[0] - width, limits[0][k] - slack) : f.c[0] - width;
    const h = activePoints ? Math.min(f.c[0] + width, limits[1][k] + slack) : f.c[0] + width;
    const low = Math.max(0, l) * amp(k, h1, z1) * (1 - 2e-12),
      high = h * amp(k, h0, z0) * (1 + 2e-12);
    return { c: [(low + high) / 2], norm: high, error: 0 };
  });
  const errors = kernels.map((f, k) => amp(k, h0, z0) * (f.error + 2e-12 * f.norm));
  function evaluate(M, D, h) {
    const z = dot(n, D),
      invZ = 1 / z;
    const args = [dot(u, D) * invZ, dot(v, D) * invZ, h].map((x, i) => (x - mid[i]) / half[i]);
    const powers = [...args, (su * invZ) / half[0], (sv * invZ) / half[1]].map((x) => {
      const p = [1];
      for (let i = 1; i <= order; i++) p.push(p[i - 1] * x);
      return p;
    });
    const stride = order + 1,
      first = new Float64Array(stride * stride),
      shifted = new Float64Array(stride * stride);
    for (let i = 0; i <= order; i++)
      for (let m = 0; m <= i; m++) {
        const a = comb[i][m] * powers[0][i - m] * powers[3][m];
        for (let j = 0; j + i <= order; j++) first[i * stride + j] += a * M[m][j];
      }
    for (let j = 0; j <= order; j++)
      for (let m = 0; m <= j; m++) {
        const a = comb[j][m] * powers[1][j - m] * powers[4][m];
        for (let i = 0; i + j <= order; i++) shifted[i * stride + j] += a * first[i * stride + m];
      }
    const rgb = [0, 0, 0];
    for (const q of terms) {
      const a = shifted[q.x * stride + q.y] * powers[2][q.h];
      for (let k = 0; k < 3; k++) rgb[k] += a * q.c[k];
    }
    return rgb.map((v, k) => v * amp(k, h, z));
  }
  return {
    value: {
      kernels: boundsKernels,
      terms,
      stats,
      errors,
      evaluate,
      coefficientBytes: 3 * kernels[0].c.byteLength,
      restrictedTerms: activePoints ? terms.length : 0,
    },
    reused,
  };
}

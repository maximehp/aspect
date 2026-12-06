// Exterior diffuse response on a filleted box. The weights extend each flat
// face onto its circular edges and spherical corners using the true normal.
import { at, dot, scale, sub, unit } from './geometry.js';

export function roundedNormal(s, p) {
  const q = sub(p, s.center);
  return unit(
    s.axes.reduce(
      (v, axis, k) => {
        const x = dot(q, axis),
          core = s.halfSize[k] - s.fillet;
        return at(v, axis, Math.sign(x) * Math.max(0, Math.abs(x) - core));
      },
      [0, 0, 0],
    ),
  );
}
export function roundedRows(s, rows) {
  s.bas = true;
  s.nd = 1;
  s.base = [rows.length, -1];
  for (let face = 0; face < 6; face++) {
    const k = face >> 1,
      u = (k + 1) % 3,
      v = (k + 2) % 3,
      sign = face % 2 ? -1 : 1;
    const n = scale(s.axes[k], sign),
      c = at(s.center, n, s.halfSize[k]);
    for (let j = -1; j <= 1; j++)
      for (let i = -1; i <= 1; i++) {
        const p = at(
          at(c, s.axes[u], i * (s.halfSize[u] - s.fillet)),
          s.axes[v],
          j * (s.halfSize[v] - s.fillet),
        );
        rows.push({ s, p, n, wo: n, side: 0 });
      }
  }
}
export function roundedWeights(s, p, n, visit) {
  const q = sub(p, s.center),
    coords = s.axes.map((a, k) =>
      Math.max(0, Math.min(2, 1 + dot(a, q) / Math.max(1e-15, s.halfSize[k] - s.fillet))),
    );
  for (let k = 0; k < 3; k++) {
    const z = dot(n, s.axes[k]);
    if (Math.abs(z) < 1e-12) continue;
    const u = coords[(k + 1) % 3],
      v = coords[(k + 2) % 3],
      i = Math.min(1, Math.floor(u)),
      j = Math.min(1, Math.floor(v));
    const x = u - i,
      y = v - j,
      base = s.base[0] + (2 * k + Number(z < 0)) * 9 + 3 * j + i;
    for (const [off, w] of [
      [0, (1 - x) * (1 - y)],
      [1, x * (1 - y)],
      [3, (1 - x) * y],
      [4, x * y],
    ])
      if (w) visit(base + off, z * z * w);
  }
}

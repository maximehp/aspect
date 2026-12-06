// Integral of (n.omega)_+ over a rectangle in perspective slopes. The
// horizon cut is exact for an axial material normal. All arguments are
// physical boundary coordinates, including for a receiving domain.
import { interval as I, add, mul, div, sqrt, angle, pi } from '../elementary-interval.js';
const sub = (a, b) => add(a, [-b[1], -b[0]]);
export function projectedApertureCorner(u, v, axis, s) {
  function tangent(a, b) {
    const radius = sqrt(add(I(1), mul(a, a)));
    return div(angle(div(b, radius)), radius);
  }

  if (axis === 2) return add(mul(u, tangent(u, v)), mul(v, tangent(v, u)));
  return mul(I(-s), axis === 0 ? tangent(u, v) : tangent(v, u));
}
export function projectedAperturePrimitive(rect, normal) {
  if (!rect || rect.some((r) => r[1] <= r[0])) return I(0);
  const axis = normal.findIndex((x) => x !== 0),
    s = normal[axis];
  if (axis === 2 && s < 0) return I(0);
  const box = rect.map((r, i) =>
    i !== axis ? r : s > 0 ? [Math.max(0, r[0]), r[1]] : [r[0], Math.min(0, r[1])],
  );
  if (box.some((r) => r[1] <= r[0])) return I(0);
  let sum = I(0);
  for (let i = 0; i < 2; i++)
    for (let j = 0; j < 2; j++) {
      const u = I(box[0][i]),
        v = I(box[1][j]);
      const f = projectedApertureCorner(u, v, axis, s);
      sum = i === j ? add(sum, f) : sub(sum, f);
    }
  const result = mul(I(0.5), sum);
  return [Math.max(0, result[0]), Math.min(pi[1], Math.max(0, result[1]))];
}

// Each physical slope limit and the material horizon is a great circle.
// Integrate its oriented vector area once between its actual endpoints.
function horizonArea(rect, n) {
  const corners = [
    [0, 0],
    [1, 0],
    [1, 1],
    [0, 1],
  ].map(([i, j]) => [I(rect[0][i]), I(rect[1][j]), I(1)]);
  const dot = (a, b) => a.reduce((s, x, j) => add(s, mul(x, b[j])), I(0));
  const heights = corners.map((v) => dot(n, v));
  if (heights.some((h) => h[0] <= 0 && h[1] >= 0)) return;
  let enter,
    exit,
    sum = I(0);
  function arc(a, b) {
    const c = a.map((_, j) => {
      const u = (j + 1) % 3,
        v = (j + 2) % 3;
      return sub(mul(a[u], b[v]), mul(a[v], b[u]));
    });
    const size = sqrt(
      c.reduce((s, v) => {
        const abs = [Math.max(0, v[0], -v[1]), Math.max(-v[0], v[1])];
        return add(s, mul(abs, abs));
      }, I(0)),
    );
    if (size[0] <= 0) return false;
    const theta = sub(mul(I(0.5), pi), angle(div(dot(a, b), size)));
    sum = add(sum, mul(div(dot(n, c), size), theta));
    return true;
  }
  for (let i = 0; i < 4; i++) {
    const j = (i + 1) % 4,
      a = corners[i],
      b = corners[j],
      ha = heights[i],
      hb = heights[j];
    const front = ha[0] > 0,
      other = hb[0] > 0;
    if (front === other) {
      if (front && !arc(a, b)) return;
      continue;
    }
    const t = front ? div(ha, sub(ha, hb)) : div([-ha[1], -ha[0]], sub(hb, ha));
    const cross = a.map((x, k) => (k === 2 ? I(1) : add(x, mul(t, sub(b[k], x)))));
    if (front) {
      exit = cross;
      if (!arc(a, cross)) return;
    } else {
      enter = cross;
      if (!arc(cross, b)) return;
    }
  }
  if (enter && exit && !arc(exit, enter)) return;
  const m = mul(I(0.5), sum);
  return [Math.max(0, m[0]), Math.max(0, Math.min(pi[1], m[1]))];
}

// Integrate the signed vector area, clipping an oblique material horizon
// when it restricts one slope. Unresolved corner coincidences fall back
// to positive and negative projected components.
export function orientedProjectedAperture(rect, n) {
  if (!rect || rect.some((r) => r[1] <= r[0])) return I(0);
  function mass(box, positiveOnly = false) {
    let value = I(0);
    for (let i = 0; i < 3; i++) {
      if (n[i][0] === 0 && n[i][1] === 0) continue;
      const axis = [0, 0, 0];
      axis[i] = 1;
      const a = projectedAperturePrimitive(box, axis);
      axis[i] = -1;
      const b = i === 2 ? I(0) : projectedAperturePrimitive(box, axis);
      value = add(
        value,
        positiveOnly
          ? add(mul(I(Math.max(0, n[i][1])), a), mul(I(Math.max(0, -n[i][0])), b))
          : mul(n[i], sub(a, b)),
      );
    }
    return value;
  }
  const linear = add(n[2], add(mul(n[0], rect[0]), mul(n[1], rect[1])));
  if (linear[1] <= 0) return I(0);
  if (linear[0] >= 0) {
    const m = mass(rect);
    return [Math.max(0, m[0]), Math.max(0, Math.min(pi[1], m[1]))];
  }
  const j = n[0].every((v) => v === 0) ? 1 : n[1].every((v) => v === 0) ? 0 : -1;
  if (j >= 0 && (n[j][0] > 0 || n[j][1] < 0)) {
    const up = n[j][0] > 0,
      neg = (a) => [-a[1], -a[0]];
    const cut = up ? div(neg(n[2]), n[j]) : div(n[2], neg(n[j]));
    const [l, h] = rect[j],
      a = Math.max(l, Math.min(h, cut[0])),
      b = Math.max(l, Math.min(h, cut[1]));
    const core = rect.map((r, i) => (i !== j ? r : up ? [b, h] : [l, a]));
    const uncertain = rect.map((r, i) => (i === j ? [a, b] : r));
    const m = mass(core);
    return [Math.max(0, m[0]), Math.min(pi[1], Math.max(0, add(m, mass(uncertain, true))[1]))];
  }
  return (
    horizonArea(rect, n) ?? [Math.max(0, mass(rect)[0]), Math.min(pi[1], Math.max(0, mass(rect, true)[1]))]
  );
}

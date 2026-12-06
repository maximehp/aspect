// Projected solid angle of a finite source below any slope. Stokes
// reduces the cumulative to the four authored rim integrals and a
// single great-circle primitive on the cutting plane. The same
// cumulative prices a union of overlapping or disconnected shadows.
import { interval as I, add, mul, div } from '../elementary-interval.js';
import { boundaryCoefficient } from './projected-boundary-mass.js';
import { unionSpans } from './penumbra-moments.js';
const neg = (x) => [-x[1], -x[0]],
  sub = (a, b) => add(a, neg(b));
const diff = (a, b) => a.map((x, j) => sub(x, b[j]));
const dot = (a, b) => a.map((x, j) => mul(x, b[j])).reduce(add);
const abs = (x) => [Math.max(0, x[0], -x[1]), Math.max(-x[0], x[1])];
const overlaps = (a, b) => a[1] >= b[0] && b[1] >= a[0];

// Rays follow cyclic physical corner order. All depths and projected
// cosines must be positive. Normal is unit, mass is in steradians.
export function cumulativeProjection(rays, normal, k, sign, j) {
  const depth = rays.map((v) => mul(I(sign), v[k]));
  if (depth.some((x) => !(x[0] > 0)) || rays.some((v) => !(dot(normal, v)[0] >= 0))) return;
  const slopes = depth.map((x, i) => div(rays[i][j], x));
  const range = [Math.min(...slopes.map((x) => x[0])), Math.max(...slopes.map((x) => x[1]))];
  function arc(p, q) {
    const v = boundaryCoefficient(p, q, diff(q, p));
    return v && mul(I(0.5), dot(normal, v));
  }
  const rim = rays.map((p, i) => arc(p, rays[(i + 1) % 4]));
  if (rim.some((v) => !v)) return;
  const full = abs(rim.reduce(add));
  if (!Number.isFinite(full[1])) return;
  function below(s) {
    if (s <= range[0]) return I(0);
    if (s >= range[1]) return full;
    const h = rays.map((v, i) => sub(mul(I(s), depth[i]), v[j]));
    if (h.some((x) => !(x[0] > 0 || x[1] < 0))) return [0, full[1]];
    let enter,
      exit,
      total = I(0);
    for (let i = 0; i < 4; i++) {
      const next = (i + 1) % 4,
        a = h[i],
        b = h[next];
      const inside = a[0] > 0;
      if (inside === b[0] > 0) {
        if (inside) total = add(total, rim[i]);
        continue;
      }
      const p = rays[i],
        q = rays[next];
      const t = div(abs(a), add(abs(a), abs(b)));
      const cut = diff(q, p).map((x, j) => add(p[j], mul(t, x)));
      const part = inside ? arc(p, cut) : arc(cut, q);
      if (!part) return [0, full[1]];
      total = add(total, part);
      if (inside) exit = cut;
      else enter = cut;
    }
    if (!exit || !enter) return exit || enter ? [0, full[1]] : h[0][0] > 0 ? full : I(0);
    const close = arc(exit, enter);
    if (!close) return [0, full[1]];
    const m = abs(add(total, close));
    return [Math.min(full[1], m[0]), Math.min(full[1], m[1])];
  }
  function visible(masks) {
    let left = range[0],
      mass = I(0);
    function admit(right) {
      if (right > left) mass = add(mass, sub(below(right), below(left)));
    }
    for (const [a, b] of unionSpans(masks)) {
      if (b <= left || a >= range[1]) continue;
      admit(a);
      left = b;
      if (left >= range[1]) break;
    }
    admit(range[1]);
    return [Math.max(0, mass[0]), Math.min(full[1], mass[1])];
  }
  return { range, full, below, visible };
}

// A finite end can only remove shadow. Charge any possible overlap
// for the lower and require complete longitudinal coverage for the upper.
export function shutterProjection(rays, normal, k, sign, j, t, shadows, gate) {
  const law = cumulativeProjection(rays, normal, k, sign, j);
  if (!law) return;
  const lateral = rays.map((v) => div(v[t], mul(I(sign), v[k])));
  const extent = [Math.min(...lateral.map((x) => x[0])), Math.max(...lateral.map((x) => x[1]))];
  const possible = [],
    certain = [];
  if(gate){
    const outside=(spans,window)=>spans.push([-Infinity,window[0][0]],[window[0][1],Infinity]);
    outside(certain,gate.outer);
    if(gate.inner&&gate.inner[1][0]<=extent[0]&&gate.inner[1][1]>=extent[1])outside(possible,gate.inner);
    else possible.push([-Infinity,Infinity]);
  }
  for (const { outer, inner } of shadows) {
    if (outer && overlaps(outer[1], extent)) possible.push(outer[0]);
    if (inner && inner[1][0] <= extent[0] && inner[1][1] >= extent[1]) certain.push(inner[0]);
  }
  return [law.visible(possible)[0], law.visible(certain)[1]];
}

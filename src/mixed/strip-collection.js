import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
import { stripMeasure, restrict, product } from './strip-measure.js';
import { shadowGaps } from './strip-shadow.js';
import { longitudinalParts } from './longitudinal-opening.js';
const O = I(0),
  sub = (a, b) => add(a, [-b[1], -b[0]]),
  scale = (a, t) => mul(a, I(t)),
  sq = (a) => mul(a, a);
const positive = (x) => (x > 0 && Number.isFinite(x) ? x : 0);
function first(cells, x) {
  let l = 0,
    h = cells.length - 1;
  while (l < h) {
    const i = (l + h) >> 1;
    if (cells[i].h < x) l = i + 1;
    else h = i;
  }
  return l;
}
// Reduce any physical aperture to one shifted inverse fourth-power
// comparison per channel. For m=min M, the needed denominator is
// sqrt(m/M)*(R/M+y²). Prove a quadratic upper on each true span.
export function compress(cells, [a, b], c, work) {
  const parts = [];
  let m = Infinity,
    maxD = 0;
  for (let i = first(cells, a); i < cells.length && cells[i].l < b; i++) {
    const { l, h, values } = cells[i],
      x = Math.max(a, l),
      y = Math.min(b, h);
    if (x >= y) continue;
    const v = values[c],
      M = restrict(v.slice(0, 2), l, h, x, y),
      R = restrict(v.slice(2), l, h, x, y);
    const min = Math.min(...M.map((q) => q[0]));
    if (!(min > 0)) return;
    const W = product(M, [I(1), I(1), I(1)]);
    if (W.some((q) => !(q[0] > 0))) return;
    maxD = Math.max(maxD, ...R.map((q, j) => div(q, W[j])[1]));
    m = Math.min(m, min);
    parts.push({ x, y, M, R, W, min });
  }
  if (!parts.length || !positive(maxD)) return;
  work.restricted = (work.restricted ?? 0) + parts.length;
  const endpoint = (p, j) => (Math.sqrt(m / p.min) * p.R[j][1]) / p.W[j][0];
  // The centre only selects the comparison. Every coefficient is
  // subsequently proved with directed intervals on the whole aperture.
  const center = (a + b) / 2 - (endpoint(parts.at(-1), 3) - endpoint(parts[0], 0)) / (2 * (b - a));
  let v = 0;
  for (const p of parts) {
    const l = sub(I(p.x), I(center)),
      h = sub(I(p.y), I(center)),
      Q = product(p.M, [sq(l), mul(l, h), sq(h)]);
    const k = sqrt(div(I(m), I(p.min)));
    for (let j = 0; j < 4; j++) v = Math.max(v, div(sub(mul(k, p.R[j]), Q[j]), p.W[j])[1]);
  }
  if (!positive(v)) return;
  // For Beer the original squared distance may exceed the surrogate.
  // The length difference is largest at zero vertical height.
  let extra = 0;
  for (const p of parts) {
    const far = Math.max(...p.R.map((r, i) => div(r, p.W[i])[1]));
    const nearest = Math.max(0, sub(I(p.x), I(center))[0], sub(I(center), I(p.y))[0]);
    extra = Math.max(extra, sub(sqrt(I(far)), sqrt(add(I(v), sq(I(nearest)))))[1]);
  }
  return Number.isFinite(extra) ? { m, center, v, maxD, extra } : undefined;
}
export function stripCollection(g, donor, target, blocks, rows, uniform, color, sigma, stats, measures) {
  if (g.a === g.b) return;
  const k = 3 - g.a - g.b,
    W = target[k].slice(),
    work = (stats.strip ??= {
      tests: 0,
      pairs: 0,
      events: 0,
      spans: 0,
      roots: 0,
      unbounded: 0,
      gaps: 0,
      relations: 0,
    });
  const parts = longitudinalParts(g, { source: donor }, rows, color, uniform);
  if (!parts.length) return;
  const depth = (r) => scale(sub(r, g.targetBox[g.b]), g.sign);
  const raw = blocks
    .filter(
      (o) =>
        o[g.a][1] >= Math.min(donor[g.a][0], target[g.a][0]) &&
        o[g.a][0] <= Math.max(donor[g.a][1], target[g.a][1]),
    )
    .map((o) => ({ d: depth(o[g.b]), z: o[k] }));
  const stops = raw.filter(
    (o, i) =>
      !raw.some(
        (p, j) =>
          i !== j &&
          p.d[0] <= o.d[0] &&
          p.d[1] >= o.d[1] &&
          p.z[0] <= o.z[0] &&
          p.z[1] >= o.z[1] &&
          (j < i || p.d.join() != o.d.join() || p.z.join() != o.z.join()),
      ),
  );
  // Remove enclosing side-wall contacts from both endpoints. If an
  // obstacle touches the receiving plane inside the aperture this
  // projection alone cannot decide ownership at the endpoint.
  const Z = donor[k].slice();
  for (const { d, z } of stops)
    if (d[0] <= 0 && d[1] >= 0) {
      if (z[0] <= W[0] && z[1] >= W[0]) {
        W[0] = add(I(z[1]), O)[1];
        Z[0] = Math.max(Z[0], W[0]);
      }
      if (z[1] >= W[1] && z[0] <= W[1]) {
        W[1] = add(I(z[0]), O)[0];
        Z[1] = Math.min(Z[1], W[1]);
      }
    }
  if (!(W[0] < W[1]) || stops.some(({ d, z }) => d[0] <= 0 && d[1] >= 0 && z[0] <= W[1] && z[1] >= W[0]))
    return;
  target = target.slice();
  target[k] = W;
  // Nested lamp roles can have different owner numbers and identical
  // physical measures. Only the numerical arguments of shadowGaps and
  // stripMeasure enter the shared primitive. Bind height and air locally.
  const inputs = parts.map((p) => [
    depth(p.range),
    [Math.max(Z[0], p.z[0]), Math.min(Z[1], p.z[1])],
    p.depth,
    p.power,
  ]);
  const key = measures && JSON.stringify([W, stops, inputs]);
  const shared = key && !key.includes('null');
  let cells = shared && measures.get(key);
  if (cells) work.sharedSpans = (work.sharedSpans ?? 0) + cells.length;
  else {
    const gaps = [];
    for (const [range, z, depth, power] of inputs)
      for (const r of shadowGaps(range, z, W, stops, work)) gaps.push({ ...r, depth, power });
    if (!gaps.length) return;
    cells = stripMeasure(W, gaps);
    if (shared) measures.set(key, cells);
    work.spans += cells.length;
  }
  work.relations++;
  const height = { axis: g.a, plane: g.plane, sign: g.donorSign };
  function read(cell, counts) {
    const [a, b] = cell[k],
      Y = scale(sub(cell[g.a], g.plane), g.donorSign);
    if (
      !(
        Y[0] > 0 &&
        a >= W[0] &&
        b <= W[1] &&
        cell[g.a][0] >= target[g.a][0] &&
        cell[g.a][1] <= target[g.a][1]
      )
    )
      return [0, 0, 0];
    const m = [Infinity, Infinity, Infinity],
      d = [0, 0, 0];
    for (let i = first(cells, a); i < cells.length; i++) {
      const { l, h, values } = cells[i];
      if (l > b) break;
      if (counts) counts.stripSpans = (counts.stripSpans ?? 0) + 1;
      const x = Math.max(a, l),
        y = Math.min(b, h);
      for (let c = 0; c < 3; c++) {
        const v = values[c],
          M = restrict(v.slice(0, 2), l, h, x, y),
          R = restrict(v.slice(2), l, h, x, y);
        const lo = Math.min(...M.map((q) => q[0]));
        m[c] = Math.min(m[c], lo);
        if (lo > 0) d[c] = Math.max(d[c], div(I(Math.max(...R.map((q) => q[1]))), I(lo))[1]);
      }
      if (h >= b) break;
    }
    return m.map((v, c) => {
      if (!positive(v)) return 0;
      const D = add(sq(Y), I(d[c])),
        beer = beerEnclosure(mul(sigma[c], sqrt(D))[1]);
      return positive(div(mul(scale(Y, v), beer), sq(D))[0]);
    });
  }
  return { cells, read, height, k, box: target, sigma };
}

// The two eyes see a straight line on the source chart. Each native
// incidence decision on this line has degree at most two. Isolate its
// actual events, then evaluate the original predicate on each open interval.
import { rational, apart, compare } from '../../src/quadratic-real.js';
import { integerRoot as sqrt, exact, addQ, mulQ } from '../../src/authored-scalar.js';
import { point, dot, primitive } from '../../src/projective-geometry.js';
import { obstructed } from '../../src/optical-incidence.js';
const add = (a, b) => a.map((x, i) => x + b[i]);
const minus = (a, b) => a.map((x, i) => x - b[i]);
const scale = (p, k) => p.map((v) => v * k);
const product = (a, b) => [a[0] * b[0], a[0] * b[1] + a[1] * b[0], a[1] * b[1]];
const abs = (x) => (x < 0n ? -x : x);
const at = (p, x) => p[0] + p[1] * x + (p[2] ?? 0n) * x * x;
function solidEvents(g, q, z, event) {
  const { solid, bound } = g,
    W = q[3] * bound.w;
  const o = bound.x.map((x) => x * q[3]);
  const d = solid.rows.map((row, k) => [dot(row, q) * bound.w - o[k], dot(row, z) * bound.w]);
  const core = solid.core.map((v) => v * W),
    r = solid.radius * W,
    rs = r * r;
  for (let k = 0; k < 3; k++) {
    const h = core[k] + r,
      a = o[k] + d[k][0],
      b = abs(d[k][1]);
    if ((o[k] > h && a - b > h) || (o[k] < -h && a + b < -h)) return;
  }
  for (const feature of solid.features) {
    let A = [0n, 0n, 0n],
      B = [0n, 0n],
      C = -rs;
    const free = [];
    feature.forEach((sign, k) => {
      if (sign === null) free.push(k);
      else {
        const e = o[k] - sign * core[k];
        A = add(A, product(d[k], d[k]));
        B = add(B, scale(d[k], e));
        C += e * e;
      }
    });
    const b = [...B, 0n];
    event(A);
    event(b);
    event(add(A, b));
    event(minus(scale(A, C), product(B, B)));
    event(add(add(A, scale(b, 2n)), [C, 0n, 0n]));
    const slabs = [];
    for (const k of free)
      for (const sign of [-1n, 1n]) {
        const h = core[k] + sign * o[k],
          v = scale(d[k], sign);
        event(minus(scale(A, h), product(B, v)));
        const end = add([h, 0n], v);
        event(end);
        slabs.push([h, end]);
      }
    // Identically stationary feature, including a line on a tangent face.
    if (A.every((x) => !x) && C <= 0n)
      for (const [a, p] of slabs) for (const [b, q] of slabs) event(minus(scale(p, b), scale(q, a)));
  }
}
function events(g, q, z, event) {
  if (g.solid) {
    solidEvents(g, q, z, event);
    return;
  }
  const b = g.bound,
    linear = (l) => [dot(l, q), dot(l, z)];
  if (b.onPlane) {
    if (linear(g.sheet.support).some(Boolean)) return;
    const sides = g.sheet.sides.map(linear);
    for (const [i, a] of sides.entries()) {
      event(a);
      for (let j = 0; j < i; j++) event(minus(scale(a, b.sides[j]), scale(sides[j], b.sides[i])));
    }
  } else {
    const forms = [b.behind, ...b.sides].map(linear);
    if (forms.some(([a, b], i) => (i ? a + abs(b) < 0n : a + abs(b) <= 0n))) return;
    forms.forEach(event);
  }
}
export function visibleLine(chart, v, source, receiver, fromLamp, fromReceiver, horizon) {
  const center = chart.center.map((x, k) => addQ(x, mulQ(v, chart.axisV[k])));
  const along = chart.axisU,
    packed = point([...center, ...along]);
  const q = [...packed.slice(0, 3), packed[6]],
    z = [...packed.slice(3, 6), 0n];
  const lo = rational(-1n),
    hi = rational(1n);
  const cuts = new Map([
    [lo.key, lo],
    [hi.key, hi],
  ]);
  const keep = (r) => {
    if (!cuts.has(r.key) && compare(lo, r) < 0 && compare(r, hi) < 0) cuts.set(r.key, r);
  };
  function event(p) {
    const [c, b, a = 0n] = p;
    // The three Bernstein coefficients have the same sign throughout an open interval.
    const control = [at(p, -1n), c - a, at(p, 1n)];
    if (control.every((x) => x >= 0n) || control.every((x) => x <= 0n)) return;
    if (!a) {
      if (b) keep(rational(-c, b));
      return;
    }
    const [C, B, A] = primitive([c, b, a], a < 0n ? -1n : 1n),
      d = B * B - 4n * A * C;
    if (d < 0n) return;
    const root = sqrt(d);
    for (const s of [-1n, 1n])
      keep(
        root * root === d
          ? rational(-B + s * root, 2n * A)
          : { a: -B, s, d, c: 2n * A, key: [C, B, A, s].join(',') },
      );
  }
  event([dot(horizon, q), dot(horizon, z)]);
  for (const g of fromLamp.groups) if (g.owner !== source) events(g, q, z, event);
  for (const g of fromReceiver.groups) if (g.owner !== source && g.owner !== receiver) events(g, q, z, event);
  const sorted = [...cuts.values()].sort(compare);
  const out = [],
    segments = [];
  for (let i = 1; i < sorted.length; i++) {
    const left = sorted[i - 1],
      right = sorted[i],
      [a, b] = apart(left, right);
    const u = exact({ n: a[1] * b[2] + b[0] * a[2], d: 2n * a[2] * b[2] });
    const p = center.map((x, k) => addQ(x, mulQ(u, along[k])));
    const lit =
      dot(horizon, point(p)) > 0n && !obstructed(fromLamp, p, source) && !obstructed(fromReceiver, p, source);
    segments.push({ u, lit });
    if (!lit) continue;
    if (out.at(-1)?.[1] === left) out.at(-1)[1] = right;
    else out.push([left, right]);
  }
  return { center, along, out, segments };
}

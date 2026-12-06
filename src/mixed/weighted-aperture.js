import { apertureClearance } from './aperture-shadow.js';
// A positive change of measure on an entire physical opening. The original
// six-moment comparison uses positivity to bound three missing terms.
import { possibleFlightEnd } from './convex-flight-clearance.js';
import { openIntervals } from './illuminated-diffuse-transfer.js';
import { dominance, finish } from './spatial-landing.js';
import { interval as I, add, mul, div, pi, sqrt, beerEnclosure } from '../elementary-interval.js';
const O = I(0),
  E = I(1),
  sub = (a, b) => add(a, [-b[1], -b[0]]),
  sq = (a) => mul(a, a);
const plus = (a, b) =>
  Array.from({ length: Math.max(a.length, b.length) }, (_, i) => add(a[i] ?? O, b[i] ?? O));
const scale = (a, k) => a.map((x) => mul(x, k)),
  minus = (a, b) => plus(a, scale(b, I(-1)));
const prod = (a, b) => a.reduce((v, x, i) => plus(v, [...Array(i).fill(O), ...scale(b, x)]), []);
const dot = (p, m) => p.reduce((v, x, i) => add(v, mul(x, m[i])), O);
const avg = (p) => p.reduce((v, x, i) => add(v, div(x, I(i + 1))), O);

const mid = ([l, h]) => l / 2 + h / 2;
const proposal = (x) => I(Number.isFinite(x) ? x : 0);
// For a positive measure on [l,h], integrate (z-t)^2 and
// (z-l)(h-z) to bound its unknown second moment.
function second([m, n], l, h) {
  const t = proposal(mid(n) / mid(m));
  return [
    Math.max(0, sub(mul(add(t, t), n), mul(sq(t), m))[0]),
    sub(mul(add(l, h), n), mul(mul(l, h), m))[1],
  ];
}
// Integrate (z²-u-vz)² and (z-l)(h-z)(z-t)². The floating
// coefficients select valid inequalities even for nearly atomic mass.
export function fourth(m, l, h) {
  const [a, b, c, d] = m.map(mid);
  const v = proposal((a * d - b * c) / (a * c - b * b)),
    u = proposal((c - v[0] * b) / a);
  const n = prod([u, v], [u, v, I(-2)]);
  const L = dot(scale(n, I(-1)), m)[0];
  const r = [mul(I(-1), mul(l, h)), add(l, h), I(-1)];
  const t = proposal(mid(dot(r, m.slice(1))) / mid(dot(r, m)));
  const U = dot(prod(r, [sq(t), mul(I(-2), t), E]).slice(0, 4), m)[1];
  return [Math.max(0, L), U];
}
function raw(target, x, z, G, box, center, width, mom) {
  const [L, U] = target[x],
    W = sub(I(U), I(L));
  const [a, b] = box[x],
    [l, h] = box[z];
  if (!(a < b && l < h && G.a !== G.b)) return;
  const dx = sub(I(b), I(a)),
    X = [I(a), dx],
    Z = [O, E];
  function weight(j, Y) {
    const d = minus(Y, [I(center[j])]),
      w = scale(d, div(E, I(width[j])));
    if (j === G.b) {
      const depth = scale(minus(Y, [G.targetBox[j]]), I(G.sign));
      const t = mul(sub(box[j], I(center[j])), I(G.sign));
      if (mul(sub(box[j], G.targetBox[j]), I(G.sign))[0] < 0 || t[1] > width[j]) return;
      const g = minus([E], scale(w, I(G.sign)));
      return [prod(g, depth), prod(prod(g, g), depth)];
    }
    const t = sub(box[j], I(center[j]));
    if (Math.max(-t[0], t[1]) > width[j]) return;
    const g = minus([E], prod(w, w));
    return [g, prod(g, g)];
  }
  const wx = weight(x, X),
    wz = weight(z, Z);
  if (!wx || !wz) return;

  const P = (p, k = 0) => dot(p, mom.slice(k)),
    Xm = avg(wx[0]),
    Zm = P(wz[0]),
    m = mul(Xm, Zm);
  const q = mul(avg(wx[1]), P(wz[1]));
  if (!(m[0] > 0 && q[0] > 0)) return;
  const u = minus(X, [I(L)]),
    xu = div(avg(prod(wx[0], u)), W);
  const correction = avg(prod(wx[0], prod(u, minus([I(U)], X))));
  const R = sub(add(mul(sub(Xm, xu), P(wz[0], 5)), mul(xu, P(wz[0], 8))), mul(correction, Zm));
  const firstX = mul(avg(prod(wx[0], X)), Zm);
  const firstZ = mul(Xm, P(prod(wz[0], Z)));
  const second = add(mul(avg(prod(wx[0], prod(X, X))), Zm), mul(Xm, P(prod(wz[0], prod(Z, Z)))));
  return scale([m, q, R, firstX, firstZ, second], dx);
}
function action(target, H, x, z, sigma, [m, q, R, X, Z, N]) {
  if (!(m[0] > 0 && q[0] > 0)) return;
  const D = add(sq(H), div(R, m));
  if (!(D[0] > 0)) return;
  const mean = target.slice();
  mean[x] = div(X, m);
  mean[z] = div(Z, m);
  const variance = sub(div(N, m), add(sq(mean[x]), sq(mean[z])));
  const amplitude = div(mul(H, mul(sq(m), beerEnclosure(mul(sigma, sqrt(D))[1]))), mul(pi, mul(q, sq(D))));
  return { mean, variance, amplitude };
}
// Project possible shadows over the WHOLE next aperture. Select a
// clear rectangle by projected area. Selection never proves visibility.
function clear(g, box, dest, counts) {
  const [x, z] = g.uv,
    holes = [];
  for (const b of g.blocks) {
    counts.shadowTests = (counts.shadowTests ?? 0) + 1;
    const m = possibleFlightEnd(dest, box, b, g.uv);
    if (m) holes.push(m);
  }
  const ends = [...new Set([...box[x], ...holes.flatMap((h) => h[0])])].sort((a, b) => a - b);
  let best = 0,
    cut;
  for (let i = 0; i < ends.length; i++)
    for (let j = i + 1; j < ends.length; j++) {
      const l = ends[i],
        h = ends[j];
      const masks = holes.filter((q) => q[0][0] < h && l < q[0][1]).map((q) => q[1]);
      for (const span of openIntervals(...box[z], masks)) {
        const b = box.slice();
        b[x] = [l, h];
        b[z] = span;
        const score = (h - l) * (span[1] - span[0]) * g.sign * (mid(b[g.b]) - mid(dest[g.b]));
        if (score > best) {
          best = score;
          cut = b;
        }
      }
    }
  if (!cut) return;
  // Along a physical shadow edge only the exposed spans change. Carry
  // each span until it closes. Add raw measures before pricing either
  // distance. There is one outgoing law even for disconnected support.
  const exposed = [];
  let prior = new Map();
  for (let i = 1; i < ends.length; i++) {
    const l = ends[i - 1],
      h = ends[i],
      next = new Map();
    const masks = holes.filter((q) => q[0][0] < h && l < q[0][1]).map((q) => q[1]);
    for (const span of openIntervals(...box[z], masks)) {
      const key = span.join(',');
      let b = prior.get(key);
      if (b) b[x][1] = h;
      else {
        b = box.slice();
        b[x] = [l, h];
        b[z] = span;
        exposed.push(b);
      }
      next.set(key, b);
    }
    prior = next;
  }
  return { cut, exposed };
}
export function weightedAperture(target, H, x, z, left, right, sigma, g, ranges, destination, color, counts) {
  if (g.a === g.b || !g.blocks) return;
  const dest = g.targetBox.map((v, j) =>
    j === g.b ? v : [Math.max(v[0], destination[j][0]), Math.min(v[1], destination[j][1])],
  );
  if (dest.some(([a, b], j) => j !== g.b && !(a < b))) return;
  const h = g.donorSign * (mid(dest[g.a]) - mid(g.plane));
  if (!(h > 0)) return;
  const center = dest.map(mid),
    width = center.map((_, j) => h * (j === g.b ? 2 : Math.sqrt(3)));
  const source = target.slice();
  for (const [t, j] of g.uv.entries()) {
    // Width is a choice of density. Check its sign over the
    // actual clipped interval independently inside launch.
    const w = width[j] * (1 - 2 ** -40),
      lo = j === g.b && g.sign > 0 ? add(I(dest[j][1]), O)[1] : center[j] - w;
    const hi = j === g.b && g.sign < 0 ? add(I(dest[j][0]), O)[0] : center[j] + w;
    source[j] = [
      Math.max(target[j][0], lo, ranges?.[t][0] ?? -Infinity),
      Math.min(target[j][1], hi, ranges?.[t][1] ?? Infinity),
    ];
    if (!(source[j][0] < source[j][1])) return;
  }
  const visible = clear(g, source, dest, counts);
  if (!visible) return;
  const cache = new Map();
  function end(t) {
    if (!cache.has(t)) {
      counts.prefixPairs = (counts.prefixPairs ?? 0) + 1;
      cache.set(t, [left(t), right(t)]);
    }
    return cache.get(t);
  }
  function terms(box) {
    counts.weightedCuts = (counts.weightedCuts ?? 0) + 1;
    const [l, h1] = box[z].map(I);
    const [p, q] = box[z].map(end);
    return color.map((_, c) => {
      const [a, b] = p.map((row, k) => q[k][c].map((v, j) => sub(v, row[c][j])));
      const M = a.slice(0, 4),
        R = a.slice(4, 6),
        S = b.slice(4, 6);
      const mom =
        a.length === 8
          ? [...M, a[6], ...R, a[7], ...S, b[7]]
          : [...M, fourth(M, l, h1), ...R, second(R, l, h1), ...S, second(S, l, h1)];
      if (mom.some(([p, q]) => !(p <= q && Number.isFinite(p) && Number.isFinite(q)))) return;
      return raw(target, x, z, g, box, center, width, mom);
    });
  }
  function price(rows) {
    return color.map((_, c) => {
      const positive = rows.map((r) => r[c]).filter(Boolean);
      if (positive.length) return action(target, H, x, z, sigma[c], positive.reduce(plus));
    });
  }
  const primary = broadcast(visible.cut, price([terms(visible.cut)]), g, dest, color, sigma, counts);
  if (visible.exposed.length === 1) return primary;
  const joint = broadcast(source, price(visible.exposed.map(terms)), g, dest, color, sigma, counts);
  if (!joint) return primary;
  if (!primary) return joint;
  // Overlapping proofs compete. A new observer can also reuse each.
  const result = [...primary, ...joint];
  result.reuse = (...args) => [primary.reuse(...args), joint.reuse(...args)].filter(Boolean);
  return result;
}

// The launch is a measure on the donor, independent of the next observer.
// For the original receiving height A the probability law is g A dM/m.
// Another positive receiving height B changes the integrand by B/A.
// exp E log(B/A) >= 1/(E A E(1/B)). The secant on [l,h] bounds
// E(1/B) by (l+h-E B)/(lh). All the required means are already stored.
function broadcast(box, actions, original, dest, color, sigma, counts) {
  const height = { axis: original.a, sign: original.donorSign, plane: original.plane };
  const depth = (g, x) => mul(I(g.sign), sub(x[g.b], g.targetBox[g.b]));
  function bind(g, region, rho) {
    const laws = actions.map((q, c) => {
      if (!q || !rho[c]) return;
      let gain = q.amplitude;
      if (g !== original) {
        const [l, h] = depth(g, box).map(I);
        if (!(l[0] > 0)) return;
        const factor = div(mul(l, h), mul(depth(original, q.mean), sub(add(l, h), depth(g, q.mean))));
        gain = mul(gain, factor);
      }
      return finish(region, height, q.mean, q.variance, mul(I(rho[c]), gain), sigma[c]);
    });
    const first = laws.find(Boolean);
    if (!first) return;
    const common = { ...first, gain: 1 };
    return {
      ...common,
      power: laws.map((q) => (!q ? 0 : q === first ? q.gain : (dominance(common, q) ?? 0))),
    };
  }
  function reuse(g, rho, work) {
    if (!g.blocks) return;
    const whole = bind(g, g.targetBox, rho);
    if (!whole) return;
    const visible = apertureClearance(box, g.targetBox, g.blocks, work);
    if (!visible) return;
    return { box: g.targetBox, restrict: (cell, counts) => (visible(cell, counts) ? whole : undefined) };
  }
  const local = bind(original, dest, color);
  if (!local) return;
  const extension = reuse(original, color, counts);
  const laws = extension ? [local, extension] : [local];
  laws.reuse = reuse;
  return laws;
}

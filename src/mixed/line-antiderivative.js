import { interval as I, add, mul, div, sqrt, angle, logRatio } from '../elementary-interval.js';
const zero = I(0),
  one = I(1),
  two = I(2);
const neg = (x) => [-x[1], -x[0]],
  sub = (a, b) => add(a, neg(b));
function logChange(a, b) {
  function value(x, y) {
    if (!(x > 0 && y > 0)) return [-Infinity, Infinity];
    if (x === y) return zero;
    if (y < x) return neg(value(y, x));
    return logRatio(I(x), I(y), sub(I(y), I(x)));
  }
  return [value(a[1], b[0])[0], value(a[0], b[1])[1]];
}
// Integral of alpha + beta D'/D + gamma H/D for D=A cos+B sin,
// H²=A²+B². Combining logarithms first removes exact grazing poles.
export function ratioIntegral(l, h, A, B, H, alpha, beta, gamma, skip) {
  let result = mul(alpha, sub(h.theta, l.theta));
  for (const sign of [-1, 1]) {
    if (skip?.(sign)) continue;
    const coefficient = mul(I(0.5), add(beta, mul(I(sign), gamma)));
    const argument = (t) => sub(H, mul(I(sign), sub(mul(B, t.cos), mul(A, t.sin))));
    result = add(result, mul(coefficient, logChange(argument(l), argument(h))));
  }
  return result;
}
const hull = (a, b) => [Math.min(a[0], b[0]), Math.max(a[1], b[1])];
const square = (x) => mul(x, x);
function value(edge, t, p) {
  return sub(sub(mul(sub(p[1], edge.y), t.cos), mul(sub(p[0], edge.x), t.sin)), edge.r);
}
function clamp(t, b, low) {
  const d = low ? sub(t.sin, b.sin) : sub(b.sin, t.sin);
  if (d[1] <= 0) return b;
  if (d[0] >= 0) return t;
  const cut = low ? Math.max : Math.min;
  return {
    theta: t.theta.map((x, i) => cut(x, b.theta[i])),
    sin: t.sin.map((x, i) => cut(x, b.sin[i])),
    cos: hull(t.cos, b.cos),
  };
}
function tangent(edge, p) {
  const x = sub(p[0], edge.x),
    y = sub(p[1], edge.y);
  const length2 = add(square(x), square(y)),
    d = sqrt(sub(length2, square(edge.r)));
  const sin = div(sub(mul(y, d), mul(x, edge.r)), length2);
  const cos = div(add(mul(x, d), mul(y, edge.r)), length2);
  return { sin, cos, theta: mul(two, angle(div(sin, add(one, cos)))) };
}
function limit(term, p) {
  const { edge, l, h, fixed } = term;
  if (fixed) return fixed;
  if (value(edge, l, p)[1] <= 0) return l;
  if (value(edge, h, p)[0] >= 0) return h;
  return clamp(clamp(tangent(edge, p), l, true), h, false);
}
function count(map, key, w) {
  const next = (map.get(key) ?? 0) + w;
  if (next) map.set(key, next);
  else map.delete(key);
}
function sum(map, read) {
  let result = zero;
  for (const [t, w] of map) result = add(result, mul(I(w), read(t)));
  return result;
}
const positive = (x) => x.map((v) => Math.max(0, v));

// Downstream of the entire support disk, the offset test is exactly
// theta below a single clipped tangent. A linearly moving observer has
// a monotone threshold: two crossings of one angle imply coincidence
// along the entire chord. Integration by parts leaves just its inverse.
export function lineAntiderivative(terms, domain) {
  const fixed = new Map(),
    active = [];
  for (const term of terms) {
    const { l, h, edge, weight } = term;
    if (sub(domain[0], edge.x)[0] <= Math.max(-edge.r[0], edge.r[1])) return;
    if (value(edge, l, domain)[1] <= 0) continue;
    count(fixed, l, -weight);
    if (value(edge, h, domain)[0] >= 0) count(fixed, h, weight);
    else active.push(term);
  }
  const inside = (p) =>
    p.length === 2 && p.every((v, j) => Number.isFinite(v) && v >= domain[j][0] && v <= domain[j][1]);
  const field = {
    terms: active.length,
    constants: fixed.size,
    across(p, q) {
      if (!inside(p) || !inside(q)) return;
      const a = p.map(I),
        b = q.map(I),
        A = sub(b[1], a[1]),
        B = sub(a[0], b[0]);
      // The projected cosine times segment length is the positive
      // part of D. It cancels the denominator of the crossing time.
      // Clip angles once at the receiving horizon.
      let clip = (t) => t;
      if (p[0] === q[0]) {
        if (q[1] <= p[1]) return zero;
      } else {
        const H = sqrt(add(square(A), square(B)));
        if (!(H[0] > 0)) return;
        const increasing = p[0] > q[0];
        const cos = div(increasing ? B : neg(B), H),
          sin = div(increasing ? neg(A) : A, H);
        const horizon = { cos, sin, theta: mul(two, angle(div(sin, add(one, cos)))) };
        clip = (t) => clamp(t, horizon, increasing);
      }
      const ends = new Map();
      for (const [t, w] of fixed) count(ends, clip(t), w);
      let correction = zero;
      for (const term of active) {
        const l = clip(limit(term, a)),
          h = clip(limit(term, b));
        count(ends, h, term.weight);
        if (l === h) continue;
        const x = sub(term.edge.y, a[1]),
          y = sub(a[0], term.edge.x);
        const integral = add(
          add(mul(x, sub(h.sin, l.sin)), mul(y, sub(l.cos, h.cos))),
          mul(term.edge.r, sub(h.theta, l.theta)),
        );
        correction = add(correction, mul(I(term.weight), integral));
      }
      const projected = sum(ends, (t) => sub(mul(A, t.sin), mul(B, t.cos)));
      return positive(sub(projected, correction));
    },
    at(p) {
      if (!inside(p)) return;
      const ends = new Map(fixed),
        point = p.map(I);
      for (const term of active) count(ends, limit(term, point), term.weight);
      return {
        mass: positive(sum(ends, (t) => t.theta)),
        cos: positive(sum(ends, (t) => t.sin)),
        sin: sum(ends, (t) => neg(t.cos)),
      };
    },
    along(p, q) {
      if (!inside(p) || !inside(q)) return;
      if (p[0] === q[0] && p[1] === q[1]) return field.at(p).mass;
      return field.alongIntervals(p.map(I), q.map(I));
    },
    alongIntervals(a, b) {
      const box = a.map((v, i) => hull(v, b[i]));
      if (box.some(([l, h], i) => !(l >= domain[i][0] && h <= domain[i][1]))) return;
      const A = sub(b[1], a[1]),
        B = sub(a[0], b[0]);
      const H2 = add(square(A), square(B)),
        H = sqrt(H2);
      if (!(H2[0] > 0)) {
        const ends = new Map(fixed);
        for (const term of active) count(ends, limit(term, box), term.weight);
        return positive(sum(ends, (t) => t.theta));
      }
      const ends = new Map(fixed);
      let correction = zero;
      for (const term of active) {
        const l = limit(term, a),
          h = limit(term, b);
        count(ends, h, term.weight);
        if (l === h) continue;
        const x = sub(term.edge.y, a[1]),
          y = sub(a[0], term.edge.x);
        const alpha = div(add(mul(x, A), mul(y, B)), H2);
        const beta = div(sub(mul(x, B), mul(y, A)), H2);
        const gamma = div(term.edge.r, H);
        const integral = ratioIntegral(l, h, A, B, H, alpha, beta, gamma);
        if (!integral.every(Number.isFinite)) return;
        const width = sub(h.theta, l.theta);
        const bound = [
          Math.max(integral[0], Math.min(0, width[0])),
          Math.min(integral[1], Math.max(0, width[1])),
        ];
        if (bound[0] > bound[1]) return;
        correction = add(correction, mul(I(term.weight), bound));
      }
      return positive(
        sub(
          sum(ends, (t) => t.theta),
          correction,
        ),
      );
    },
  };
  return field;
}

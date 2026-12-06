// Cumulative integrals of the surviving donor measure. A restriction
// subtracts two endpoint primitives. No visibility or transfer search.
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
import { restrict } from './strip-measure.js';
import { finish, dominance } from './spatial-landing.js';
import { movingOpening } from './moving-opening.js';
import { compress } from './strip-collection.js';
const O = I(0),
  one = I(1),
  sub = (a, b) => add(a, [-b[1], -b[0]]),
  scale = (a, t) => mul(a, I(t)),
  sq = (a) => mul(a, a);
const clip = ([l, h], [a, b]) => [Math.max(l, a), Math.min(h, b)];
// Integral of linear M times powers of T through degree three,
// and cubic R times 1,T. The extended law includes the next power for each. In normalized coordinates u, the integral
// of u^k times the i-th Bernstein polynomial of degree n is
// (i+1)...(i+k) / ((n+1)...(n+1+k)).
function integral(v, l, h, extended) {
  const L = I(l),
    W = sub(I(h), L),
    M = v.slice(0, 2),
    R = v.slice(2);
  const moments = (p, n) => {
    const A = p.reduce(add, O),
      B = p.reduce((s, x, i) => add(s, scale(x, i + 1)), O);
    const m = div(mul(W, A), I(p.length)),
      t = div(mul(sq(W), B), I(p.length * (p.length + 1)));
    const out = [m, add(mul(L, m), t)];
    if (n) {
      const u = div(mul(mul(W, sq(W)), add(p[0], scale(p[1], 3))), I(12));
      const w = div(mul(sq(sq(W)), add(p[0], scale(p[1], 4))), I(20));
      out.push(
        add(mul(L, add(mul(L, m), scale(t, 2))), u),
        add(mul(L, add(mul(L, add(mul(L, m), scale(t, 3))), scale(u, 3))), w),
      );
      if (extended) {
        const last = div(mul(mul(W, sq(sq(W))), add(p[0], scale(p[1], 5))), I(30));
        out.push(
          add(mul(L, add(mul(L, add(mul(L, add(mul(L, m), scale(t, 4))), scale(u, 6))), scale(w, 4))), last),
        );
      }
    } else if (extended) {
      const C = p.reduce((s, x, i) => add(s, scale(x, (i + 1) * (i + 2))), O);
      out.push(add(mul(L, add(mul(L, m), scale(t, 2))), div(mul(mul(W, sq(W)), C), I(120))));
    }
    return out;
  };
  const m = moments(M, true),
    r = moments(R, false);
  return extended ? [...m.slice(0, 4), ...r.slice(0, 2), m[4], r[2]] : [...m, ...r];
}
const extendedPrefixes = new WeakMap();
export function prefix(cells, measures, extended = false, work) {
  if (extended && measures) {
    if (!extendedPrefixes.has(measures)) extendedPrefixes.set(measures, new WeakMap());
    measures = extendedPrefixes.get(measures);
  }
  // Only the preparation that owns these cells may share their integral.
  // Standalone callers can edit their input between constructions.
  if (measures?.has(cells)) return measures.get(cells);
  // Parallel redistribution also needs M z⁴ and R z². Store
  // both binary64 ends contiguously. Only the requested endpoint needs
  // interval objects, and independent primitives never mutate the cells.
  const moments = extended ? 8 : 6,
    stride = 3 * moments * 2;
  const before = new Float64Array(cells.length * stride);
  if (work) {
    work.prefixTables = (work.prefixTables ?? 0) + 1;
    work.prefixBytes = (work.prefixBytes ?? 0) + before.byteLength;
  }
  let sum = [0, 1, 2].map(() => Array(moments).fill(O));
  for (const [i, q] of cells.entries()) {
    let offset = i * stride;
    for (const channel of sum)
      for (const x of channel) {
        before[offset++] = x[0];
        before[offset++] = x[1];
      }
    sum = q.values.map((v, c) => integral(v, q.l, q.h, extended).map((x, j) => add(x, sum[c][j])));
  }
  const evaluate = (t) => {
    if (t >= cells.at(-1).h) return sum;
    let i = 0,
      j = cells.length - 1;
    while (i < j) {
      const k = (i + j) >> 1;
      if (cells[k].h <= t) i = k + 1;
      else j = k;
    }
    const { l, h, values } = cells[i];
    let offset = i * stride;
    return values.map((v) => {
      const partial =
        t === l
          ? undefined
          : integral(
              [...restrict(v.slice(0, 2), l, h, l, t), ...restrict(v.slice(2), l, h, l, t)],
              l,
              t,
              extended,
            );
      const result = [];
      for (let k = 0; k < moments; k++) {
        const prior = [before[offset++], before[offset++]];
        result.push(partial ? add(partial[k], prior) : prior);
      }
      return result;
    });
  };
  measures?.set(cells, evaluate);
  return evaluate;
}
export function transferStrip(field, measures) {
  const { cells, height, k, box, sigma } = field,
    a = height.axis,
    b = 3 - a - k,
    F = prefix(cells, measures);
  const Y = (t) => scale(sub(I(t), height.plane), height.sign);
  const ranges = (source) => {
    const T = clip(box[k], source[k]),
      A = clip(box[a], source[a]);
    if (T[1] <= T[0] || A[1] <= A[0]) return;
    const l = Y(A[+(height.sign < 0)]),
      h = Y(A[+(height.sign > 0)]);
    if (l[0] < 0 && !height.plane.every((x) => x === A[+(height.sign < 0)])) return;
    return { T, A, l, h };
  };
  function collect(source, projection, work) {
    const cut = ranges(source);
    if (!cut) return;
    const { T, A, l, h } = cut;
    let u = one,
      v = 0,
      p = one,
      q = 0;
    if (projection) {
      const { b: j, sign, targetBox } = projection,
        span = j === a ? A : j === k ? T : box[b],
        near = span[+(sign < 0)];
      if (scale(sub(I(near), targetBox[j]), sign)[0] < 0 && !targetBox[j].every((x) => x === near)) return;
      if (j === k) {
        p = scale(targetBox[j], -sign);
        q = sign;
      } else if (j === a) {
        u = scale(sub(height.plane, targetBox[j]), sign);
        v = sign * height.sign;
      } else u = scale(sub(box[b], targetBox[j]), sign);
    }
    const powers = [one],
      high = [one];
    for (let i = 1; i <= 5; i++) {
      powers.push(mul(powers[i - 1], l));
      high.push(mul(high[i - 1], h));
    }
    const J = (i) => div(sub(high[i], powers[i]), I(i)),
      G = (i) => add(mul(u, J(i)), scale(J(i + 1), v));
    const mass = G(2);
    if (!(mass[0] > 0)) return;
    const H = div(G(3), mass),
      V = div(G(4), mass),
      lo = F(T[0]),
      hi = F(T[1]);
    work.stripCuts = (work.stripCuts ?? 0) + 1;
    return hi.map((row, c) => {
      const s = row.map((x, i) => sub(x, lo[c][i])),
        P = (i) => add(mul(p, s[i]), scale(s[i + 1], q)),
        m = P(0);
      if (!(m[0] > 0)) return;
      const R = div(P(4), m),
        D = add(R, V);
      if (!(D[0] > 0 && Number.isFinite(D[1]))) return;
      // For an unprojected cut, integrate y exactly before Jensen.
      // The inverse kernel decreases in y, so the conditional mean
      // squared Beer length is at most the one under y dy alone.
      const den = projection ? sq(D) : mul(add(R, sq(l)), add(R, sq(h)));
      const power = div(mul(mul(m, mass), beerEnclosure(mul(sigma[c], sqrt(D))[1])), den);
      if (!(power[0] > 0 && Number.isFinite(power[0]))) return;
      return { power, H, V, t: div(P(1), m), r: div(P(2), m) };
    });
  }
  function onward(source, next, target, color, work, cache, out) {
    const parts = collect(source, next, work);
    if (!parts) return;
    const h2 = { axis: next.a, sign: next.donorSign, plane: next.plane };
    const laws = [];
    for (const [c, row] of parts.entries()) {
      if (!row || !color[c]) continue;
      const { power, H, V, t, r } = row,
        mean = box.slice();
      mean[k] = t;
      mean[a] = add(height.plane, scale(H, height.sign));
      const variance = add(sub(V, sq(H)), sub(r, sq(t)));
      const law = finish(target, h2, mean, variance, div(scale(power, color[c]), pi), sigma[c]);
      if (law) laws[c] = law;
    }
    const first = laws.find(Boolean);
    if (first) {
      const common = { ...first, gain: 1 };
      out.push({
        ...common,
        power: [0, 1, 2].map((c) => (laws[c] === first ? first.gain : (dominance(common, laws[c]) ?? 0))),
      });
    }
    if (!cache) return;
    const plane = next.targetBox[next.b];
    if (
      next.b !== a ||
      next.sign !== height.sign ||
      !plane.every((x, i) => x === height.plane[i]) ||
      plane[0] !== plane[1]
    )
      return;
    const { T, l, h } = ranges(source),
      key = T.join(',');
    if (!cache.has(field)) cache.set(field, new Map());
    const curves = cache.get(field);
    if (!curves.has(key))
      curves.set(
        key,
        [0, 1, 2].map((c) => compress(cells, T, c, work)),
      );
    const drive = curves.get(key).map((p, c) => {
      if (!p) return { m: O };
      const m = scale(beerEnclosure(mul(sigma[c], I(p.extra))[1]), p.m);
      return { m, t: scale(m, p.center), r: mul(m, add(I(p.v), sq(I(p.center)))) };
    });
    if (!drive.some((p) => p.m[0] > 0)) return;
    const law = movingOpening(drive, [l, h], T, next, target, color, sigma, work, cache);
    if (law) out.push(law);
  }
  const profile = {
    box,
    read: field.read,
    send(source, next, target, color, _sigma, work = {}) {
      const out = [];
      onward(source, next, target, color, work, null, out);
      return out[0];
    },
  };
  return { read: field.read, collect, onward, profile };
}

// Joint measure on a rectangular landing X and a clear rectangular gas
// volume Y. Density is H(X) |X_k-Y_k|/|X-Y|³. Integrate the conditional
// lateral overlap exactly, retaining the physical displacement. All
// partitions are changes of the two actual overlap endpoints.
import {
  interval as I,
  add,
  mul,
  div,
  sqrt,
  angle,
  logRatio,
  pi,
  beerEnclosure,
} from '../elementary-interval.js';
const axes = [0, 1, 2],
  O = I(0),
  U = I(1);
const sub = (a, b) => add(a, [-b[1], -b[0]]),
  scale = (x, k) => mul(x, I(k));
const sq = ([l, h]) => {
  const a = I(Math.max(0, l, -h)),
    b = I(Math.max(-l, h));
  return [Math.max(0, mul(a, a)[0]), mul(b, b)[1]];
};
const sum = (...xs) => xs.reduce(add),
  key = (v) => v[0] + 16 * v[1] + 256 * v[2];
const unit = (j) => axes.map((i) => Number(i === j)),
  inc = (v, j) => v.map((x, i) => x + Number(i === j));
const pos = (x) => (Number.isFinite(x) && x > 0 ? x : 0);
function power(x, n) {
  let r = U;
  while (n-- > 0) r = mul(r, x);
  return r;
}
function asinh(t, d) {
  function at(x) {
    if (!x) return O;
    const a = I(Math.abs(x)),
      r = div(add(a, sqrt(add(sq(a), sq(d)))), d);
    if (!Number.isFinite(r[1])) return [NaN, NaN];
    const b = [Math.max(1, r[0]), Math.max(1, r[1])],
      v = logRatio(U, b, sub(b, U));
    return x < 0 ? [-v[1], -v[0]] : v;
  }
  return [at(t[0])[0], at(t[1])[1]];
}
// Edge integrals of t^j/r. Relative coordinates and their intervals
// must refer to the same true endpoints throughout the identities.
function edge(h, x, [a, b]) {
  const D = add(sq(h), sq(x)),
    d = sqrt(D);
  if (!(d[0] > 0)) throw new RangeError('singular edge');
  const A = sqrt(add(D, sq(a))),
    B = sqrt(add(D, sq(b)));
  const L = [sub(asinh(b, d), asinh(a, d)), sub(B, A)];
  return (j) => {
    while (L.length <= j) {
      const m = L.length,
        T = sub(mul(power(b, m - 1), B), mul(power(a, m - 1), A));
      L.push(div(sub(T, scale(mul(D, L[m - 2]), m - 1)), I(m)));
    }
    return L[j];
  };
}
function face(h, x, y) {
  const a = [Math.max(0, h[0], -h[1]), Math.max(-h[0], h[1])];
  if (!(a[0] > 0)) throw new RangeError('face crosses origin');
  const E = x.map((t) => edge(h, t, y)),
    F = y.map((t) => edge(h, t, x));
  let omega = O;
  for (let i = 0; i < 2; i++)
    for (let j = 0; j < 2; j++) {
      const r = sqrt(sum(sq(h), sq(x[i]), sq(y[j])));
      omega = add(omega, scale(angle(div(mul(x[i], y[j]), mul(a, r))), i === j ? 1 : -1));
    }
  const X = (i, j) => sub(mul(power(x[1], i), E[1](j)), mul(power(x[0], i), E[0](j)));
  const Y = (i, j) => sub(mul(power(y[1], j), F[1](i)), mul(power(y[0], j), F[0](i)));
  const cache = new Map([[0, div(omega, a)]]);
  function V(i, j) {
    return div(sub(add(X(i + 1, j), Y(i, j + 1)), mul(sq(h), J(i, j))), I(i + j + 1));
  }
  function J(i, j) {
    const k = i + 16 * j;
    if (!cache.has(k))
      cache.set(
        k,
        i
          ? sub(i > 1 ? scale(V(i - 2, j), i - 1) : O, X(i - 1, j))
          : sub(j > 1 ? scale(V(i, j - 2), j - 1) : O, Y(i, j - 1)),
      );
    return cache.get(k);
  }
  return J;
}
export function displacementMoments(r, work) {
  const faces = axes.map((i) =>
    r[i].map((h) => (h[0] === 0 && h[1] === 0 ? null : face(h, r[(i + 1) % 3], r[(i + 2) % 3]))),
  );
  const cache = new Map();
  return (n) => {
    const k = key(n);
    if (cache.has(k)) return cache.get(k);
    const degree = n.reduce((a, b) => a + b);
    if (!degree) throw new RangeError('positive degree required');
    let value = O;
    for (const i of axes)
      for (let e = 0; e < 2; e++) {
        const J = faces[i][e];
        if (!J) continue;
        const v = mul(power(r[i][e], n[i] + 1), J(n[(i + 1) % 3], n[(i + 2) % 3]));
        value = e ? add(value, v) : sub(value, v);
      }
    const out = div(value, I(degree));
    cache.set(k, out);
    work.moments++;
    return out;
  };
}
const plus = (a, b) =>
  Array.from({ length: Math.max(a.length, b.length) }, (_, i) => add(a[i] ?? O, b[i] ?? O));
const times = (a, b) => {
  const c = Array.from({ length: a.length + b.length - 1 }, () => O);
  for (const [i, x] of a.entries()) for (const [j, y] of b.entries()) c[i + j] = add(c[i + j], mul(x, y));
  return c;
};
function lateral(X, Y, origin, weight) {
  // u=X-Y. For fixed u integrate local Y^j X^i times the possible
  // affine launch height. Equal mathematical events are coalesced only
  // when equality follows exactly from the binary endpoint operands.
  const knots = [];
  for (const x of X)
    for (const y of Y) {
      if (x === y && knots.some((q) => q.x === q.y)) continue;
      knots.push({ x, y, v: x === y ? O : sub(I(x), I(y)) });
    }
  knots.sort((a, b) => a.v[0] - b.v[0]);
  for (let i = 1; i < knots.length; i++)
    if (knots[i].v[0] <= knots[i - 1].v[1]) throw new RangeError('ambiguous overlap');
  // When the two transverse intervals coincide, simultaneous reversal
  // about their exact midpoint preserves distance and flips both local
  // coordinates. Integrate one sign of displacement. The constant and
  // linear terms in the launch height have opposite parity.
  const symmetric = X[0] === Y[0] && X[1] === Y[1];
  if (symmetric) knots.shift();
  return knots.slice(1).map(({ v: b }, index) => {
    const a = knots[index].v;
    const t = a[1] / 2 + b[0] / 2;
    if (!(a[1] < t && t < b[0])) throw new RangeError('ambiguous interior');
    const limits = Y.map((y, i) => {
      const d = sub(I(X[i]), I(y));
      const fromX = i ? t > d[1] : t < d[0];
      return fromX ? [sub(I(X[i]), origin), I(-1)] : [sub(I(y), origin)];
    });
    const cache = new Map();
    function moment(i, j) {
      const k = i * 16 + j;
      if (cache.has(k)) return cache.get(k);
      let p;
      if (i > 0) p = plus(moment(i - 1, j + 1), [O, ...moment(i - 1, j)]);
      else {
        const ends = limits.map((l) => {
          let q = [U];
          for (let n = 0; n <= j; n++) q = times(q, l);
          return q.map((x) => div(x, I(j + 1)));
        });
        p = plus(
          ends[1],
          ends[0].map((x) => [-x[1], -x[0]]),
        );
      }
      cache.set(k, p);
      return p;
    }
    if (symmetric)
      return {
        r: [a, b],
        poly(i, j) {
          const odd = (i + j) % 2;
          if (odd && !weight) return [];
          const factor = scale(weight ? weight[odd] : U, 2);
          return moment(i + odd, j).map((x) => mul(x, factor));
        },
      };
    return {
      r: [a, b],
      poly: (i, j) =>
        weight ? plus(times([weight[0]], moment(i, j)), times([weight[1]], moment(i + 1, j))) : moment(i, j),
    };
  });
}
function prepare(box, k, domain, sign, H) {
  const work = { boxes: 0, moments: 0, products: 0 };
  const center = domain.map(([l, h]) => scale(add(I(l), I(h)), 0.5));
  center[k] = box[k];
  const offset = scale(sub(center[H.axis], H.plane), H.sign);
  const uv = axes.filter((j) => j !== k),
    [a, b] = uv;
  const ys = domain[k].map((y) => (center[k][0] === y && center[k][1] === y ? O : sub(I(y), center[k])));
  const cells = [];
  try {
    const parts = uv.map((j) =>
      lateral(box[j], domain[j], center[j], j === H.axis ? [offset, I(H.sign)] : null),
    );
    for (const u of parts[0])
      for (const v of parts[1]) {
        const r = [];
        r[a] = u.r;
        r[b] = v.r;
        r[k] = ys;
        cells.push({ u, v, M: displacementMoments(r, work) });
        work.boxes++;
      }
  } catch (e) {
    if (e instanceof RangeError) return;
    throw e;
  }
  const Z = [0, 0, 0],
    cache = new Map();
  // Raw integrals in centred donor and gas coordinates. Optional D
  // supplies the square of one component of the actual displacement.
  function raw(X, Y, D = -1) {
    if (X[k]) return O;
    const code = key(X) + 4096 * (key(Y) + 4096 * (D + 1));
    if (cache.has(code)) return cache.get(code);
    let s = O;
    for (const { u, v, M } of cells) {
      const A = u.poly(X[a], Y[a]),
        B = v.poly(X[b], Y[b]);
      for (let i = 0; i < A.length; i++)
        for (let j = 0; j < B.length; j++) {
          const n = [0, 0, 0];
          n[a] = i;
          n[b] = j;
          n[k] = 1 + Y[k];
          if (D >= 0) n[D] += 2;
          s = add(s, mul(mul(A[i], B[j]), M(n)));
          work.products++;
        }
    }
    const value = scale(H.axis === k ? mul(offset, s) : s, sign);
    cache.set(code, value);
    return value;
  }
  // Store only moments consumed by an arbitrary subsequent planar
  // receiver. Every optical length uses the same positive height weight.
  function form(fn) {
    return { base: fn(Z), first: axes.map((i) => fn(unit(i))) };
  }
  const mass = form((Y) => raw(Z, Y));
  if (!(mass.base[0] > 0)) return;
  const X = uv.map((i) => form((Y) => raw(unit(i), Y)));
  const X2 = form((Y) => sum(...uv.map((i) => raw(inc(unit(i), i), Y))));
  const R = form((Y) => sum(...axes.map((i) => raw(Z, Y, i))));
  const second = axes.map((j) => form((Y) => raw(Z, inc(Y, j))));
  const radius = form((Y) => sum(...axes.map((j) => raw(Z, inc(inc(Y, j), j)))));
  return { center, mass, X, X2, R, second, radius, uv, work };
}
// Geometry carries the two linear donor coordinates and their summed
// square. Changing the incoming centre or variance is now an affine
// contraction of four rows. The visibility proof is always rerun.
export function jointAirResidence(box, k, domain, sign, law, coeff, sigma, slot = {}) {
  const signature = JSON.stringify([box, k, domain, sign, law.height]);
  const reused = slot.signature === signature;
  const shape = reused ? slot.shape : prepare(box, k, domain, sign, law.height);
  if (!shape) return;
  if (!reused) Object.assign(slot, { signature, shape });
  const { center, mass, X, X2, R, second, radius, uv } = shape;
  const work = reused ? { boxes: 0, moments: 0, products: 0, reused } : { ...shape.work, reused };
  const delta = center.map((x, j) => sub(x, law.center[j]));
  const shift = add(law.v, sum(...delta.map(sq)));
  const contract = (get) =>
    sum(mul(shift, get(mass)), get(X2), ...uv.map((i, j) => scale(mul(delta[i], get(X[j])), 2)));
  const Q = { base: contract((f) => f.base), first: axes.map((i) => contract((f) => f.first[i])) };
  function lower(cell, j, side, color) {
    const z = center.map((x, i) => sub(x, cell[i]));
    const take = (f) => scale(add(mul(z[j], f.base), f.first[j]), side);
    const W = take(mass);
    if (!(W[0] > 0)) return [0, 0, 0];
    const S = sum(
      take(radius),
      mul(sum(...z.map(sq)), W),
      ...axes.map((i) => scale(mul(z[i], take(second[i])), 2)),
    );
    const q = div(take(Q), W),
      r = sqrt(div(take(R), W)),
      s = sqrt(div(S, W));
    if (![q, r, s].every((t) => t[1] > 0 && Number.isFinite(t[1]))) return [0, 0, 0];
    const density = div(W, mul(pi, mul(sq(I(q[1])), power(I(s[1]), 3))));
    return coeff.map((p, c) =>
      pos(mul(scale(mul(p, density), color[c]), beerEnclosure(mul(sigma[c], add(r, s))[1]))[0]),
    );
  }

  // Contract once for a whole receiving plane. The angular weight
  // n.(Y-P) is independent of P on that plane. Its normalized second
  // moment about P is a squared lateral distance plus one constant.
  function plane(box, j, side, color) {
    const z = sub(center[j], box[j]);
    const take = (f) => scale(add(mul(z, f.base), f.first[j]), side);
    const W = take(mass);
    if (!(W[0] > 0)) return;
    const q = div(take(Q), W),
      r = sqrt(div(take(R), W));
    const m = second.map((f) => div(take(f), W));
    const lateral = axes.filter((i) => i !== j);
    const foot = m.map((x, i) => (i === j ? box[j] : add(center[i], x)));
    const h2 = sum(
      div(take(radius), W),
      sq(z),
      scale(mul(z, m[j]), 2),
      ...lateral.map((i) => scale(sq(m[i]), -1)),
    );
    if (![q, r, h2, ...foot].every((t) => t.every(Number.isFinite)) || !(q[0] > 0 && h2[1] > 0)) return;
    const density = div(W, mul(pi, sq(I(q[1]))));
    const power = coeff.map((p, c) =>
      pos(mul(scale(mul(p, density), color[c]), beerEnclosure(mul(sigma[c], r)[1]))[0]),
    );
    const h = I(h2[1]);
    function read(cell) {
      const S = sum(h, ...lateral.map((i) => sq(sub(cell[i], foot[i]))));
      const d = sqrt(I(S[1])),
        cube = mul(I(S[1]), d);
      return power.map((p, c) => pos(div(scale(beerEnclosure(mul(sigma[c], d)[1]), p), cube)[0]));
    }
    return { foot, h, power, read };
  }
  return { work, mass, Q, R, second, radius, lower, plane };
}

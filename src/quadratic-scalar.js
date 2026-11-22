// A native projected point has coordinates in one real quadratic field.
// Two independently projected endpoints may require two square roots.
import { exact, addQ, subQ, mulQ, divQ, roundedRoot, roundedNumber } from './authored-scalar.js';
import { integerRoot } from './authored-scalar.js';
const integer = (n) => ({ n, d: 1n });
export const rationalField = {
  from: (x) => (typeof x === 'bigint' ? integer(x) : exact(x)),
  add: addQ,
  sub: subQ,
  mul: mulQ,
  div: divQ,
  sign: (q) => (q.n < 0n ? -1 : q.n > 0n ? 1 : 0),
  round: roundedNumber,
  root: roundedRoot,
  enclose: (x, ctx) => ctx.from(x),
};
export function quadraticField(h, base = rationalField) {
  const H = base.from(h),
    zero = base.from(0);
  const lift = (x) => ({ a: x, b: zero });
  const from = (x) => (x.b ? x : lift(base.from(x)));
  const add = (x, y) => ({ a: base.add(x.a, y.a), b: base.add(x.b, y.b) });
  const sub = (x, y) => ({ a: base.sub(x.a, y.a), b: base.sub(x.b, y.b) });
  const mul = (x, y) => ({
    a: base.add(base.mul(x.a, y.a), base.mul(H, base.mul(x.b, y.b))),
    b: base.add(base.mul(x.a, y.b), base.mul(x.b, y.a)),
  });
  function div(x, y) {
    const c = { a: y.a, b: base.sub(zero, y.b) },
      n = mul(x, c),
      d = mul(y, c).a;
    return { a: base.div(n.a, d), b: base.div(n.b, d) };
  }
  function sign(x) {
    const a = base.sign(x.a),
      b = base.sign(x.b);
    if (!b || a === b) return a;
    if (!a) return b;
    return base.sign(base.sub(base.mul(x.a, x.a), base.mul(H, base.mul(x.b, x.b)))) > 0 ? a : b;
  }
  function enclose(x, ctx) {
    const a = base.enclose(x.a, ctx);
    if (!base.sign(x.b)) return a;
    return ctx.add(a, ctx.times(base.enclose(x.b, ctx), ctx.sqrt(ctx.from(integer(h)))));
  }
  function rounded(x, sqrt) {
    if (!base.sign(x.b)) return sqrt ? base.root(x.a) : base.round(x.a);
    // Directed binary intervals on a single radical. Projected RGB and
    // squared normal magnitudes reduce to this case before terminal rounding.
    for (let bits = 80n; ; bits *= 2n) {
      const w = 1n << bits,
        s = integerRoot(h * w * w);
      const ends = [s, s + 1n].map((n) => base.add(x.a, base.mul(x.b, base.from({ n, d: w }))));
      if (sqrt && ends.some((e) => base.sign(e) < 0)) continue;
      const fn = sqrt ? base.root : base.round,
        a = fn(ends[0]),
        b = fn(ends[1]);
      if (a === b) return a;
    }
  }
  return {
    h,
    from,
    lift,
    add,
    sub,
    mul,
    div,
    sign,
    enclose,
    round: (x) => rounded(x, false),
    root: (x) => rounded(x, true),
  };
}
export function commonField(a, b) {
  const same = (x) => x;
  if (!a || !b || a.h === b.h) return { field: a ?? b, left: same, right: same };
  const q = integerRoot(a.h * b.h);
  if (q * q === a.h * b.h)
    return { field: a, left: same, right: (x) => ({ a: x.a, b: mulQ(x.b, { n: q, d: a.h }) }) };
  const field = quadraticField(b.h, a);
  return { field, left: field.lift, right: (x) => ({ a: a.from(x.a), b: a.from(x.b) }) };
}

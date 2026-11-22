// Independent parametric segment clipping for pairs of quadratic native charts.
// On each interval between core planes, squared distance to the solid's core
// is a scalar quadratic. Only a point strictly between the endpoints can block.
import { commonField, quadraticField, rationalField } from '../src/quadratic-scalar.js';
import { exact } from '../src/authored-scalar.js';
import { firstBlocker } from './reference-segment.mjs';
export function algebraicBlocker(geometry, a, b, skipA, skipB) {
  const scalar = (x) => (x?.a === undefined ? exact(x) : { a: exact(x.a), b: exact(x.b) });
  const X = a.radical ? quadraticField(BigInt(a.radical)) : undefined,
    Y = b.radical ? quadraticField(BigInt(b.radical)) : undefined;
  if (!X && !Y) return firstBlocker(geometry, a.p.map(exact), b.p.map(exact), skipA, skipB);
  const c = commonField(X, Y),
    R = c.field,
    { from, add, sub, mul, div, sign } = R,
    one = from(1),
    zero = from(0),
    two = from(2);
  const start = a.p
    .map(scalar)
    .map((X ?? rationalField).from)
    .map(c.left)
    .map(from);
  const end = b.p
    .map(scalar)
    .map((Y ?? rationalField).from)
    .map(c.right)
    .map(from);
  const cmp = (x, y) => sign(sub(x, y));
  function form(l, p) {
    return p.reduce((s, v, k) => add(s, mul(from(l[k]), v)), from(l[3]));
  }
  function sheet(s) {
    const ha = form(s.support, start),
      hb = form(s.support, end),
      sa = sign(ha),
      sb = sign(hb);
    if (sa || sb) {
      if (sa * sb >= 0) return false;
      const t = div(ha, sub(ha, hb)),
        p = start.map((v, k) => add(v, mul(t, sub(end[k], v))));
      return s.sides.every((l) => sign(form(l, p)) >= 0);
    }
    let lo = zero,
      hi = one;
    for (const l of s.sides) {
      const v = form(l, start),
        d = sub(form(l, end), v);
      if (!sign(d)) {
        if (sign(v) < 0) return false;
        continue;
      }
      const t = div(sub(zero, v), d);
      if (sign(d) > 0 && cmp(t, lo) > 0) lo = t;
      if (sign(d) < 0 && cmp(t, hi) < 0) hi = t;
    }
    return cmp(lo, hi) <= 0 && cmp(lo, one) < 0 && cmp(hi, zero) > 0;
  }
  function solid(s) {
    const o = s.rows.map((l) => form(l, start)),
      d = s.rows.map((l, k) => sub(form(l, end), o[k]));
    const cuts = [zero, one],
      h = s.core.map(from);
    for (let k = 0; k < 3; k++) {
      if (!sign(d[k])) continue;
      for (const face of [h[k], sub(zero, h[k])]) {
        const t = div(sub(face, o[k]), d[k]);
        if (sign(t) > 0 && cmp(t, one) < 0) cuts.push(t);
      }
    }
    cuts.sort(cmp);
    for (let i = 1; i < cuts.length; i++) {
      const lo = cuts[i - 1],
        hi = cuts[i];
      if (!cmp(hi, lo)) continue;
      const mid = div(add(lo, hi), two);
      let A = zero,
        B = zero,
        C = sub(zero, mul(from(s.radius), from(s.radius)));
      for (let k = 0; k < 3; k++) {
        const pos = add(o[k], mul(mid, d[k])),
          side = sign(pos);
        if (cmp(mul(from(side), pos), h[k]) <= 0) continue;
        const v = sub(o[k], mul(from(side), h[k]));
        A = add(A, mul(d[k], d[k]));
        B = add(B, mul(v, d[k]));
        C = add(C, mul(v, v));
      }
      if (!sign(A)) {
        if (sign(C) <= 0) return true;
        continue;
      }
      let t = div(sub(zero, B), A);
      if (cmp(t, lo) < 0) t = lo;
      if (cmp(t, hi) > 0) t = hi;
      const v = sign(add(C, mul(t, add(mul(two, B), mul(A, t)))));
      if (v < 0 || (v === 0 && sign(t) > 0 && cmp(t, one) < 0)) return true;
    }
    return false;
  }
  return (
    geometry.find(
      (g) => g.owner !== skipA && g.owner !== skipB && (g.sheet ? sheet(g.sheet) : solid(g.solid)),
    )?.owner ?? -1
  );
}

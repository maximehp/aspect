// A translating rounded box cuts a fixed oriented line for a single
// closed interval of time. Work in the authored distance coordinates.
// After quotienting by the line direction the core is the sum of three
// projected segments. Inflate it by the physical fillet radius.
import { exact, addQ, subQ, mulQ, divQ, absQ, dotQ, crossQ } from '../authored-scalar.js';
import { compare, quadratic, rational, limits } from '../quadratic-real.js';
import { interval as I } from '../elementary-interval.js';
import { exactBoxGeometry } from '../rounded-box.js';

const axes = [0, 1, 2],
  zero = exact(0),
  one = exact(1);
const neg = (x) => subQ(zero, x),
  diff = (a, b) => a.map((x, j) => subQ(x, b[j]));
export const root = (q) => rational(q.n, q.d);
export const start = root(zero),
  end = root(one);
export const later = (a, b) => (compare(a, b) > 0 ? a : b);
export const earlier = (a, b) => (compare(a, b) < 0 ? a : b);
export function bracket(t) {
  const [a, b, d] = limits(t, 80n);
  return [I({ n: a, d })[0], I({ n: b, d })[1]];
}
function positive(span, a, b) {
  if (!b.n) return a.n >= 0n;
  const t = root(divQ(neg(a), b));
  if (b.n > 0n) span[0] = later(span[0], t);
  else span[1] = earlier(span[1], t);
  return compare(...span) <= 0;
}
// ||a+t b||² <= limit, on an already restricted interval.
function inside(span, a, b, limit) {
  const A = dotQ(b, b),
    B = dotQ(a, b),
    C = subQ(dotQ(a, a), limit);
  if (!A.n) return C.n <= 0n;
  const coefficients = [A.n * B.d * C.d, B.n * A.d * C.d, C.n * A.d * B.d];
  const lo = quadratic(...coefficients, -1n);
  if (!lo) return false;
  span[0] = later(span[0], lo);
  span[1] = earlier(span[1], quadratic(...coefficients, 1n));
  return compare(...span) <= 0;
}

export function roundedLineTime(shape, to) {
  const g = exactBoxGeometry(shape),
    h = g.halfSize.map((x) => subQ(x, g.radius));
  const local = (v) => g.axes.map((u) => dotQ(u, v));
  const velocity = local(diff(g.center, exactBoxGeometry({ ...shape, center: to }).center));
  const edges = [];
  for (const i of axes)
    for (const j of [-1, 1])
      for (const k of [-1, 1]) {
        const point = [zero, zero, zero];
        point[(i + 1) % 3] = mulQ(exact(j), h[(i + 1) % 3]);
        point[(i + 2) % 3] = mulQ(exact(k), h[(i + 2) % 3]);
        edges.push({ i, point });
      }
  return function interval(p, w) {
    const d = local(w),
      o = local(diff(p, g.center));
    const length = dotQ(d, d);
    if (!length.n) return;
    const a = crossQ(o, d),
      b = crossQ(velocity, d),
      limit = mulQ(length, mulQ(g.radius, g.radius));
    let result;
    function include(span) {
      result = result ? [earlier(result[0], span[0]), later(result[1], span[1])] : span;
    }
    // The three cross coordinates are the separating covectors of
    // the core projection. Parallel generators give redundant strips.
    const core = [start, end];
    if (
      axes.every((i) => {
        const j = (i + 1) % 3,
          k = (i + 2) % 3;
        const width = addQ(mulQ(h[j], absQ(d[k])), mulQ(h[k], absQ(d[j])));
        return positive(core, addQ(width, a[i]), b[i]) && positive(core, subQ(width, a[i]), neg(b[i]));
      })
    )
      include(core);
    if (result && compare(result[0], start) === 0 && compare(result[1], end) === 0) return result;
    // Outside the core the closest projected point belongs to a
    // physical edge or vertex. Their inflated supports and the core
    // cover the convex projection, so the two extreme times suffice.
    const basis = axes.map((i) =>
      crossQ(
        axes.map((j) => (i === j ? one : zero)),
        d,
      ),
    );
    for (const { i, point } of edges) {
      const v = basis[i],
        x = diff(a, crossQ(point, d)),
        v2 = dotQ(v, v);
      if (v2.n) {
        const y = divQ(dotQ(x, v), v2),
          z = divQ(dotQ(b, v), v2),
          span = [start, end];
        if (positive(span, addQ(h[i], y), z) && positive(span, subQ(h[i], y), neg(z))) {
          const normal = (u, k) =>
            diff(
              u,
              v.map((t) => mulQ(t, k)),
            );
          if (inside(span, normal(x, y), normal(b, z), limit)) include(span);
        }
      }
      // Each vertex appears on one edge parallel to the first axis.
      if (i === 0)
        for (const sign of [h[i], neg(h[i])]) {
          const span = [start, end];
          if (
            inside(
              span,
              diff(
                x,
                v.map((t) => mulQ(t, sign)),
              ),
              b,
              limit,
            )
          )
            include(span);
        }
    }
    return result;
  };
}

// A directed line has direction (cos theta,sin theta) with cos theta>0
// and invariant offset y cos theta - x sin theta. Every convex hull of
// disks admits one interval of offsets. In u=tan(theta/2) each support
// comparison is quadratic, including common tangencies of curved screens.
import { exact, addQ, subQ, mulQ } from '../authored-scalar.js';
import { rational, quadratic, compare, limits } from '../quadratic-real.js';
import { interval as I, add, mul, div, angle, sqrt } from '../elementary-interval.js';
import { lineAntiderivative, ratioIntegral } from './line-antiderivative.js';
const first = rational(-1n),
  last = rational(1n),
  whole = [first, last];
const zero = I(0),
  one = I(1),
  two = I(2);
const neg = (x) => [-x[1], -x[0]],
  sub = (a, b) => add(a, neg(b));
const earlier = (a, b) => (compare(a, b) < 0 ? a : b);
const later = (a, b) => (compare(a, b) > 0 ? a : b);
function overlap([a, b], [c, d]) {
  const l = later(a, c),
    h = earlier(b, d);
  if (compare(l, h) < 0) return [l, h];
}
function support([x, y, r = 0], side) {
  x = exact(x);
  y = exact(y);
  r = exact(r);
  if (r.n < 0n) throw RangeError('Expected a nonnegative radius');
  if (side < 0) r = subQ(exact(0), r);
  return { x, y, r, a: subQ(r, y), b: subQ(exact(0), x), c: addQ(r, y) };
}
// Open angular spans suffice for integration. An identical offset over
// an entire span needs a unique owner even though isolated ties have zero mass.
function above(p, q, ties) {
  const a = subQ(p.a, q.a),
    b = subQ(p.b, q.b),
    c = subQ(p.c, q.c);
  const A = a.n * b.d * c.d,
    B = b.n * a.d * c.d,
    C = c.n * a.d * b.d;
  if (!A) {
    if (!B) return C > 0n || (!C && ties) ? [whole] : [];
    const root = rational(-C, 2n * B);
    return [overlap(whole, B > 0n ? [root, last] : [first, root])].filter(Boolean);
  }
  if (B * B <= A * C) return A > 0n ? [whole] : [];
  const l = quadratic(A, B, C, -1n),
    h = quadratic(A, B, C, 1n);
  return (
    A > 0n
      ? [
          [first, l],
          [h, last],
        ]
      : [[l, h]]
  )
    .map((s) => overlap(whole, s))
    .filter(Boolean);
}
function restrict(spans, allowed) {
  return spans.flatMap((s) => allowed.map((t) => overlap(s, t)).filter(Boolean));
}
function envelope(disks, side) {
  const edges = disks.map((p) => support(p, side));
  return edges.flatMap((edge, i) => {
    let spans = [whole];
    for (const [j, other] of edges.entries()) {
      if (i === j) continue;
      spans = restrict(spans, side > 0 ? above(edge, other, i < j) : above(other, edge, i < j));
      if (!spans.length) break;
    }
    return spans.map((span) => ({ span, edge }));
  });
}
function strip(disks) {
  const upper = envelope(disks, 1);
  return envelope(disks, -1).flatMap((l) =>
    upper.flatMap((h) => {
      const span = overlap(l.span, h.span);
      return span ? [{ span, low: l.edge, high: h.edge }] : [];
    }),
  );
}
function choose(span, a, b, max) {
  return [
    [a, b, true],
    [b, a, false],
  ].flatMap(([p, q, ties]) =>
    restrict([span], max ? above(p, q, ties) : above(q, p, ties)).map((s) => ({ span: s, edge: p })),
  );
}
function clipped(span, low, high) {
  return restrict([span], above(high, low, false)).map((s) => ({ span: s, low, high }));
}
function combine(rows, disks, block) {
  const mask = strip(disks),
    out = [];
  for (const a of rows)
    for (const b of mask) {
      const common = overlap(a.span, b.span);
      if (!common) continue;
      if (block) {
        for (const h of choose(common, a.high, b.low, false)) out.push(...clipped(h.span, a.low, h.edge));
        for (const l of choose(common, a.low, b.high, true)) out.push(...clipped(l.span, l.edge, a.high));
      } else {
        for (const l of choose(common, a.low, b.low, true))
          for (const h of choose(l.span, a.high, b.high, false)) out.push(...clipped(h.span, l.edge, h.edge));
      }
    }
  return merge(out);
}
function merge(rows) {
  const groups = new Map();
  for (const row of rows) {
    let byUpper = groups.get(row.low);
    if (!byUpper) groups.set(row.low, (byUpper = new Map()));
    let spans = byUpper.get(row.high);
    if (!spans) byUpper.set(row.high, (spans = []));
    spans.push(row);
  }
  const result = [];
  for (const group of groups.values())
    for (const rows of group.values()) {
      let prior;
      for (const row of rows.sort((a, b) => compare(a.span[0], b.span[0]))) {
        if (prior && !compare(prior.span[1], row.span[0])) prior.span[1] = row.span[1];
        else result.push((prior = row));
      }
    }
  return result;
}
function trig(root) {
  const [l, h, d] = limits(root, 80n);
  const u = [I({ n: l, d })[0], I({ n: h, d })[1]],
    v = mul(u, u),
    den = add(one, v);
  return { theta: mul(two, angle(u)), sin: div(mul(two, u), den), cos: div(sub(one, v), den) };
}
function arc([l, h]) {
  const a = trig(l),
    b = trig(h);
  return { angle: sub(b.theta, a.theta), cos: sub(b.sin, a.sin), sin: sub(a.cos, b.cos) };
}
function projected(rows) {
  let mass = zero;
  for (const { span, low, high } of rows) {
    const w = arc(span);
    const value = add(
      sub(mul(I(subQ(high.y, low.y)), w.cos), mul(I(subQ(high.x, low.x)), w.sin)),
      mul(I(subQ(high.r, low.r)), w.angle),
    );
    mass = add(mass, value);
  }
  return mass.map((x) => Math.max(0, x));
}
function difference(high, low) {
  return [subQ(high.y, low.y), subQ(low.x, high.x), subQ(high.r, low.r)];
}
const square = (x) => mulQ(x, x);
// After clipping by a receiving segment the fraction of its length at
// each direction is an offset width divided by D=A cos+B sin. Write
// the numerator as alpha D + beta D' + c. Combine both logarithms
// before evaluation so removable poles at grazing incidence disappear.
function residence(row, receiver) {
  const [A, B] = difference(receiver.high, receiver.low);
  const [a, b, c] = difference(row.high, row.low);
  const H2 = addQ(square(A), square(B)),
    H = sqrt(I(H2));
  const alpha = div(I(addQ(mulQ(a, A), mulQ(b, B))), I(H2));
  const turn = subQ(mulQ(a, B), mulQ(b, A));
  const beta = div(I(turn), I(H2)),
    gamma = div(I(c), H);
  const [l, h] = row.span.map(trig),
    width = sub(h.theta, l.theta);
  const cancels = !subQ(square(turn), mulQ(square(c), H2)).n;
  const result = ratioIntegral(
    l,
    h,
    I(A),
    I(B),
    H,
    alpha,
    beta,
    gamma,
    (sign) => cancels && BigInt(sign) * turn.n * c.n <= 0n,
  );
  if (!result.every(Number.isFinite)) return [0, Math.max(0, width[1])];
  return [Math.max(0, result[0]), Math.min(width[1], result[1])];
}
export function orientedLineWindow(openings, screens = []) {
  if (!openings.length || [...openings, ...screens].some((shape) => !shape.length)) return;
  let rows = strip(openings[0]).flatMap(({ span, low, high }) => clipped(span, low, high));
  for (const shape of openings.slice(1)) rows = combine(rows, shape, false);
  for (const shape of screens) rows = combine(rows, shape, true);
  return bind(rows);
}
// Cancel equal jumps across adjacent openings before binding an observer.
function jumps(rows) {
  const events = new Map(),
    ends = new Map(),
    terms = [];
  function endpoint(t) {
    if (!ends.has(t.key)) ends.set(t.key, trig(t));
    return ends.get(t.key);
  }
  for (const { span, low, high } of rows)
    for (const [edge, w] of [
      [low, 1],
      [high, -1],
    ]) {
      const key = [edge.x, edge.y, edge.r].map((x) => x.n + '/' + x.d).join(',');
      if (!events.has(key))
        events.set(key, { edge: { x: I(edge.x), y: I(edge.y), r: I(edge.r) }, changes: new Map() });
      const { changes } = events.get(key);
      for (const [i, t] of span.entries()) {
        const weight = (changes.get(t.key)?.weight ?? 0) + (i ? -w : w);
        if (weight) changes.set(t.key, { t, weight });
        else changes.delete(t.key);
      }
    }
  for (const { edge, changes } of events.values()) {
    let l,
      weight = 0;
    for (const change of [...changes.values()].sort((a, b) => compare(a.t, b.t))) {
      const h = endpoint(change.t);
      if (weight) terms.push({ edge, l, h, weight });
      weight += change.weight;
      l = h;
    }
  }
  return terms;
}
function bind(rows) {
  let terms;
  const field = {
    terms: rows.length,
    downstream: (domain) => lineAntiderivative((terms ??= jumps(rows)), domain),
    measure: () => projected(rows),
    through: (shape) => bind(combine(rows, shape, false)),
    facing(p, q) {
      const allowed = above(support(q, 1), support(p, 1), false);
      return bind(rows.flatMap((row) => restrict([row.span], allowed).map((span) => ({ ...row, span }))));
    },
    excluding: (shape) => bind(combine(rows, shape, true)),
    along(p, q) {
      if (p.every((x, i) => !subQ(exact(x), exact(q[i])).n)) return field.at(p).mass;
      const receiver = [p, q],
        cuts = strip(receiver);
      let mass = zero;
      for (const row of combine(rows, receiver, false))
        for (const cut of cuts) {
          const span = overlap(row.span, cut.span);
          if (span) mass = add(mass, residence({ ...row, span }, cut));
        }
      return mass;
    },
    at(point) {
      const target = support(point, 1);
      let mass = zero,
        cos = zero,
        sin = zero,
        count = 0;
      for (const row of rows) {
        const spans = restrict(
          restrict([row.span], above(target, row.low, false)),
          above(row.high, target, false),
        );
        for (const span of spans) {
          const w = arc(span);
          mass = add(mass, w.angle);
          cos = add(cos, w.cos);
          sin = add(sin, w.sin);
          count++;
        }
      }
      return { mass, cos, sin, count };
    },
  };
  return field;
}

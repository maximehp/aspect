// Area of the slat union projected onto the pane with one shared incoming
// direction. Integrate the affine area between actual edge-order changes.
import { exact, addQ, subQ, mulQ, absQ } from '../authored-scalar.js';
import { interval as I, add, mul } from '../elementary-interval.js';
import { projectedApertureCorner } from './projected-aperture-primitive.js';
const zero = exact(0);
const sign = (n) => (n < 0n ? -1 : n > 0n ? 1 : 0);
const cmp = (a, b) => sign(a.n * b.d - b.n * a.d);
const min = (a, b) => (cmp(a, b) < 0 ? a : b),
  max = (a, b) => (cmp(a, b) > 0 ? a : b);
const key = (q) => q.n + '/' + q.d;
const sub = (a, b) => add(a, [-b[1], -b[0]]);
export function directionalShutterArea(cores, uv, frame, slopes, g, k) {
  if (!slopes.flat().every(Number.isFinite)) return;
  let best = 0,
    branches = 0;
  for (const [axis, y] of uv.entries()) {
    const z = 1 - axis,
      vertical = slopes[axis].map(exact),
      long = slopes[z].map(exact);
    const lines = [],
      unique = new Map();
    function line(b, m = zero) {
      const id = key(b) + ',' + key(m);
      if (!unique.has(id)) {
        unique.set(id, lines.length);
        lines.push({ b, m, B: b.n * m.d, M: m.n * b.d, D: b.d * m.d });
      }
      return unique.get(id);
    }
    const [bottom, top] = frame[axis].map((q) => line(q));
    const bodies = cores
      .filter((c) => c.y === y)
      .flatMap(({ core, loZ, hiZ }) => {
        const dx = core.map((p) => absQ(subQ(p[k], g)));
        const left = dx.flatMap((h) => long.map((n) => subQ(loZ, mulQ(h, n)))).reduce(max, frame[z][0]);
        const right = dx.flatMap((h) => long.map((n) => subQ(hiZ, mulQ(h, n)))).reduce(min, frame[z][1]);
        return cmp(left, right) < 0
          ? [{ left, right, edges: core.map((p, i) => line(p[y], subQ(zero, dx[i]))) }]
          : [];
      });
    if (!bodies.length) continue;
    // Keep homogeneous integer numerators throughout the angular sweep.
    // Edge order requires only cross products, even when the physical
    // slat frame has a non-dyadic inverse. Reduce only retained measures.
    const values = (u) => lines.map((v) => v.B * u.d + v.M * u.n);
    const compare = (v, a, b) => sign(v[a] * lines[b].D - v[b] * lines[a].D);
    const ends = vertical.map(values),
      cuts = vertical.slice();
    for (let i = 1; i < lines.length; i++)
      for (let j = 0; j < i; j++) {
        if (compare(ends[0], i, j) * compare(ends[1], i, j) >= 0) continue;
        const a = lines[i],
          b = lines[j],
          n = b.B * a.D - a.B * b.D,
          d = a.M * b.D - b.M * a.D;
        cuts.push(d > 0n ? { n, d } : { n: -n, d: -d });
      }
    cuts.sort(cmp);
    const points = cuts.filter((v, i) => !i || cmp(v, cuts[i - 1]) !== 0),
      longs = [...new Map(bodies.flatMap((b) => [b.left, b.right]).map((q) => [key(q), q])).values()].sort(
        cmp,
      );
    const slices = longs
      .slice(1)
      .map((h, i) => ({
        width: subQ(h, longs[i]),
        differences: new Map(),
        active: bodies.filter((b) => cmp(b.left, h) < 0 && cmp(b.right, longs[i]) > 0),
      }))
      .filter((r) => r.active.length);
    const programs = [];
    for (let i = 1; i < points.length; i++) {
      const l = points[i - 1],
        h = points[i],
        value = values({ n: l.n + h.n, d: l.d + h.d });
      const order = (a, b) => compare(value, a, b);
      let B = zero,
        M = zero;
      for (const slice of slices) {
        const spans = slice.active
          .map((b) => {
            const e = b.edges.slice().sort(order);
            return [order(e[0], bottom) > 0 ? e[0] : bottom, order(e.at(-1), top) < 0 ? e.at(-1) : top];
          })
          .filter(([a, b]) => order(a, b) < 0)
          .sort((a, b) => order(a[0], b[0]));
        let edge = bottom;
        for (const [l, r] of spans) {
          const a = order(edge, l) > 0 ? edge : l;
          if (order(a, r) >= 0) continue;
          const id = r * lines.length + a;
          if (!slice.differences.has(id))
            slice.differences.set(id, [
              mulQ(slice.width, subQ(lines[r].b, lines[a].b)),
              mulQ(slice.width, subQ(lines[r].m, lines[a].m)),
            ]);
          const [intercept, slope] = slice.differences.get(id);
          B = addQ(B, intercept);
          M = addQ(M, slope);
          edge = r;
        }
      }
      const old = programs.at(-1);
      if (old && cmp(old.b, B) === 0 && cmp(old.m, M) === 0) old.h = h;
      else programs.push({ l, h, b: B, m: M });
    }
    // Integrate 1 and signed slope against the projected-solid-angle
    // density. The latter is the tangent component of the same vector area.
    const memo = new Map();
    function primitive(q) {
      const id = key(q);
      if (!memo.has(id)) {
        const u = I(q);
        const p = [2, 0].map((a) =>
          mul(
            I(0.5),
            sub(
              projectedApertureCorner(u, I(slopes[z][1]), a, 1),
              projectedApertureCorner(u, I(slopes[z][0]), a, 1),
            ),
          ),
        );
        memo.set(id, p);
      }
      return memo.get(id);
    }
    let sum = I(0);
    for (const { l, h, b, m } of programs) {
      if (!b.n && !m.n) continue;
      const a = primitive(l),
        z = primitive(h);
      sum = add(sum, add(mul(I(b), sub(z[0], a[0])), mul(I(m), sub(z[1], a[1]))));
    }
    best = Math.max(best, sum[0]);
    branches += programs.length;
  }
  return { blocked: best, branches };
}

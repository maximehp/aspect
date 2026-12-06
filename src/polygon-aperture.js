// Projected cosine measure of a finite, unobstructed skew sheet. Compile the
// four oriented spherical edge expressions in physical receiver coordinates.
import { exact, addQ, subQ, mulQ, divQ, absQ, dotQ, crossQ } from './authored-scalar.js';
import * as range from './elementary-interval.js';
import { sheetChart } from './sheet-geometry.js';
import { subtractFootprint } from './optical-topology.js';
import { chordBlockers } from './optical-reachability.js';
import { dot as integerDot } from './projective-geometry.js';
import { transferIntegral } from './light-work.js';

const zero = exact(0);
const diff = (a, b) => a.map((x, k) => subQ(x, b[k]));
const add = (a, b) => a.map((x, k) => addQ(x, b[k]));
const min = (a, b) => (subQ(a, b).n <= 0n ? a : b);
const max = (a, b) => (subQ(a, b).n >= 0n ? a : b);
const bounds = (a) => [a.reduce(min), a.reduce(max)];
const squared = (x) => mulQ(x, x);
const sign = (q) => (q.n < 0n ? -1 : q.n > 0n ? 1 : 0);

function vertices(c) {
  const minus = (a) => a.map((q) => subQ(zero, q));
  return [
    [minus(c.axisU), minus(c.axisV)],
    [c.axisU, minus(c.axisV)],
    [c.axisU, c.axisV],
    [minus(c.axisU), c.axisV],
  ].map(([u, v]) => add(add(c.center, u), v));
}
export function skewAperture(receiver, source) {
  if (source.axes || receiver.axes) return null;
  const from = sheetChart(source),
    to = sheetChart(receiver);
  const ns = crossQ(from.axisU, from.axisV),
    nr = crossQ(to.axisU, to.axisV);
  const A = vertices(from),
    B = vertices(to);
  const srcHeight = A.map((q) => dotQ(nr, diff(q, to.center)));
  const dstHeight = B.map((p) => dotQ(ns, diff(from.center, p)));
  const facing = sign(srcHeight[0]),
    winding = sign(dstHeight[0]);
  if (
    !facing ||
    !winding ||
    srcHeight.some((q) => sign(q) !== facing) ||
    dstHeight.some((q) => sign(q) !== winding)
  )
    return null;
  const norm2 = dotQ(nr, nr);
  // Bound the true entire view factor. The receiver-normal numerator is
  // affine on the source, hence integrates to its exact value at the center.
  const rmax = A.flatMap((a) =>
    B.map((b) => {
      const v = diff(a, b);
      return dotQ(v, v);
    }),
  ).reduce(max);
  const h1 = absQ(dotQ(nr, diff(from.center, to.center)));
  const [lo, hi] = bounds(dstHeight.map(absQ));
  let rmin = max(divQ(squared(srcHeight.map(absQ).reduce(min)), norm2), divQ(squared(lo), dotQ(ns, ns)));
  rmin = max(rmin, separationSquared(A, B));
  function fraction(height, r2) {
    const weight = divQ(mulQ(exact(4), mulQ(h1, height)), squared(r2));
    return range.div(range.sqrt(range.interval(divQ(squared(weight), norm2))), range.pi);
  }
  const low = Math.max(0, fraction(lo, rmax)[0]),
    high = Math.min(1, fraction(hi, rmin)[1]);
  if (!Number.isFinite(low) || !Number.isFinite(high) || low > high) return null;
  return polygonExpression(A, nr, facing, winding, low, high);
}

function separationSquared(A, B) {
  const axisGaps = [0, 1, 2].map((k) => {
    const [l, r] = bounds(A.map((a) => a[k])),
      [s, t] = bounds(B.map((b) => b[k]));
    return max(zero, max(subQ(l, t), subQ(s, r)));
  });
  return dotQ(axisGaps, axisGaps);
}

function polygonExpression(A, nr, facing, winding, low, high) {
  const normal = nr.map((q) => (facing * winding > 0 ? q : subQ(zero, q))),
    norm2 = dotQ(nr, nr);
  const edges = A.map((a, k) => {
    const b = A[(k + 1) % A.length],
      v = diff(a, b),
      u = crossQ(a, b),
      w = add(a, b),
      d = dotQ(a, b);
    return {
      u,
      v,
      w,
      d,
      U: u.map(range.interval),
      V: v.map(range.interval),
      W: w.map(range.interval),
      D: range.interval(d),
    };
  });

  transferIntegral();
  return {
    kind: 'polygon-aperture',
    receivingSide: facing > 0 ? 0 : 1,
    normal,
    norm2,
    edges,
    N: normal.map(range.interval),
    norm: range.sqrt(range.interval(norm2)),
    bounds: [exact(low), exact(high)],
  };
}

// The receiver hemisphere clips the donor once. The donor hemisphere clips
// the allowed receiver domain independently. Positive separation excludes the
// singular edge and vertex contact measures.
export function horizonApertures(shapes, geometry, receiver, source) {
  const a = geometry[receiver],
    b = geometry[source];
  if (!a.sheet || !b.sheet) return null;
  const coordinates = (poly) => poly.map((p) => p.slice(0, 3).map((n) => ({ n, d: p[3] })));
  const gap2 = separationSquared(coordinates(a.vertices), coordinates(b.vertices));
  if (!gap2.n) return null;
  const key = (row, side) => (side ? row.map((v) => -v) : row);
  const clip = (g, row) =>
    g.vertices.some((p) => integerDot(row, p) > 0n)
      ? subtractFootprint(g.vertices, { edges: [row] }, g.sheet.support).inside
      : [];
  const from = sheetChart(shapes[source]),
    to = sheetChart(shapes[receiver]);
  const ns = crossQ(from.axisU, from.axisV),
    nr = crossQ(to.axisU, to.axisV);
  const laws = [];
  for (const receiverSide of [0, 1]) {
    const donor = clip(b, key(a.sheet.support, receiverSide));
    if (!donor.length) continue;
    const A = coordinates(donor);
    if (dotQ(crossQ(diff(A[1], A[0]), diff(A[2], A[0])), ns).n < 0n) A.reverse();
    const heights = A.map((p) => absQ(dotQ(nr, diff(p, to.center))));
    // Integral of the affine receiver-height numerator on the clipped donor,
    // divided by the length of the donor normal. Each triangle uses its centroid.
    let firstMoment = zero;
    for (let t = 1; t + 1 < A.length; t++) {
      const area2 = absQ(dotQ(crossQ(diff(A[t], A[0]), diff(A[t + 1], A[0])), ns));
      const sum = addQ(heights[0], addQ(heights[t], heights[t + 1]));
      firstMoment = addQ(firstMoment, divQ(mulQ(area2, sum), mulQ(exact(6), dotQ(ns, ns))));
    }
    for (const sourceSide of [0, 1]) {
      const row = key(b.sheet.support, sourceSide);
      const target = clip(a, row);
      if (!target.length) continue;
      if (chordBlockers(geometry, receiver, source, target, donor).length) return null;
      const B = coordinates(target);
      const [minimum, maximum] = bounds(B.map((p) => absQ(dotQ(ns, diff(p, from.center)))));
      const near = separationSquared(A, B);
      const far = A.flatMap((p) =>
        B.map((q) => {
          const v = diff(p, q);
          return dotQ(v, v);
        }),
      ).reduce(max);
      const bound = (height, r2) => {
        const weight = divQ(mulQ(firstMoment, height), squared(r2));
        return range.div(range.sqrt(range.interval(divQ(squared(weight), dotQ(nr, nr)))), range.pi);
      };
      const low = Math.max(0, bound(minimum, far)[0]);
      const high = Math.min(1, bound(maximum, near)[1]);
      if (!Number.isFinite(high)) return null;
      const law = polygonExpression(A, nr, receiverSide ? -1 : 1, sourceSide ? 1 : -1, 0, high);
      law.sourceSide = sourceSide;
      law.domain = target;
      law.activeBounds = [exact(low), exact(high)];
      law.gate = row.map((n) => ({ n, d: 1n }));
      law.gateInterval = law.gate.map(range.interval);
      laws.push(law);
    }
  }
  return laws;
}

export function polygonGain(law, point) {
  const p = point.map(exact),
    p2 = dotQ(p, p);
  if (law.gate && addQ(dotQ(p, law.gate), law.gate[3]).n <= 0n) return null;
  const terms = law.edges.flatMap((e) => {
    const c = add(e.u, crossQ(p, e.v)),
      w = dotQ(law.normal, c);
    if (!w.n) return [];
    const cc = dotQ(c, c),
      d = addQ(subQ(p2, dotQ(p, e.w)), e.d);
    return [{ cc, d, sign: sign(w), weight2: divQ(squared(w), mulQ(law.norm2, cc)) }];
  });
  return (ctx) => {
    let sum = ctx.from(zero);
    for (const t of terms) {
      const c = ctx.from(t.cc);
      if (c[0] <= 0n) return null;
      const acute = ctx.acute(ctx.sqrt(c), ctx.from(absQ(t.d)));
      const theta = t.d.n < 0n ? ctx.sub(ctx.pi, acute) : acute;
      const a = ctx.times(theta, ctx.sqrt(ctx.from(t.weight2)));
      sum = t.sign > 0 ? ctx.add(sum, a) : ctx.sub(sum, a);
    }
    return sum[0] >= 0n ? ctx.ratio(sum, ctx.add(ctx.pi, ctx.pi)) : null;
  };
}

const minus = (a, b) => range.add(a, [-b[1], -b[0]]);
const plus = (a, b) => a.map((v, k) => range.add(v, b[k]));
const cross = (a, b) =>
  [0, 1, 2].map((k) => {
    const i = (k + 1) % 3,
      j = (k + 2) % 3;
    return minus(range.mul(a[i], b[j]), range.mul(a[j], b[i]));
  });
const dot = (a, b) => a.reduce((s, v, i) => range.add(s, range.mul(v, b[i])), [0, 0]);
const norm2 = (a) =>
  a.reduce(
    (s, v) => {
      const sq = range.mul(v, v);
      return range.add(s, [Math.max(0, sq[0]), sq[1]]);
    },
    [0, 0],
  );

export function polygonRange(law, p) {
  let crosses = false;
  if (law.gateInterval) {
    const h = range.add(dot(p, law.gateInterval), law.gateInterval[3]);
    if (h[1] <= 0) return [0, 0];
    crosses = h[0] <= 0;
  }
  const p2 = norm2(p);
  let sum = [0, 0];
  for (const e of law.edges) {
    const c = plus(e.U, cross(p, e.V)),
      len = range.sqrt(norm2(c));
    if (!(len[0] > 0)) return [0, 1];
    const d = range.add(minus(p2, dot(p, e.W)), e.D);
    // atan2(y,x) = pi/2 - atan(x/y), y strictly positive.
    const theta = minus(range.mul(range.pi, [0.5, 0.5]), range.angle(range.div(d, len)));
    const proj = range.div(dot(law.N, c), range.mul(law.norm, len));
    sum = range.add(sum, range.mul(proj, theta));
  }
  const [lo, hi] = range.div(sum, range.add(range.pi, range.pi));
  return [crosses ? 0 : Math.max(0, lo), Math.min(1, Math.max(0, hi))];
}

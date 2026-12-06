// Integrate a finite rectangular emitter across a moving shadow edge.
// Every physical vertex gives A(x)+B(x)u+C(x)v > 0 on [-1,1]^2.
// Divide by the signed x slope. Enclose the resulting rational threshold
// between two parallel affine functions of u,v, retaining their common
// slope when several vertices compete for the same silhouette.
import { interval as I, add, mul, div } from '../elementary-interval.js';
const neg = (t) => [-t[1], -t[0]],
  sub = (a, b) => add(a, neg(b));
const size = (t) => Math.max(-t[0], t[1]),
  mid = (t) => t[0] + (t[1] - t[0]) / 2;
const one = I(1),
  zero = I(0);
function threshold(sites, base, high, shift = {}) {
  let sign;
  const ends = [];
  for (const { c, m } of sites) {
    const radius = add(I(size(m[1])), I(size(m[2])))[1];
    const denominator = add(m[0], [-radius, radius]);
    const direction = denominator[0] > 0 ? 1 : denominator[1] < 0 ? -1 : 0;
    if (!direction || (sign && sign !== direction)) return;
    sign = direction;
    // Divide the constant part exactly before bounding the varying
    // denominator. This cancels the arbitrary choice of depth origin.
    const divide = (v, d) => (direction > 0 ? div(neg(v), d) : div(v, neg(d)));
    const t = divide(c[0], m[0]);
    const d = [1, 2].map((j) => divide(add(c[j], mul(t, m[j])), denominator));
    const slopes = (shift.slopes ??= d.map(mid));
    const r = add(...d.map((q, j) => I(size(sub(q, I(slopes[j]))))))[1];
    ends.push(add(add(base, t), [-r, r]));
  }
  if (!ends.length) return;
  // high is the largest illuminated half-plane, hence the earliest
  // threshold for positive slope and the latest for negative slope.
  const increasing = sign > 0;
  const choose = high === increasing ? Math.min : Math.max;
  return {
    sign,
    slopes: shift.slopes.map(Math.abs),
    edge: [0, 1].map((e) => choose(...ends.map((r) => r[e]))),
  };
}

// In either the receiving coordinate or a common cumulative source
// measure, an overlap is charged once. Keep disconnected spans separate.
export function unionSpans(spans) {
  const result = [];
  for (const [l, h] of spans.sort((a, b) => a[0] - b[0])) {
    if (!(h > l)) continue;
    const last = result.at(-1);
    if (last && l <= last[1]) last[1] = Math.max(last[1], h);
    else result.push([l, h]);
  }
  return result;
}

// Pull every shadow back by ONE source-dependent translation. The
// residual slope mismatch is enclosed over the entire finite emitter.
// Union commutes with translation, even where physical masks exchange
// order. The two-coordinate box integral now acts only on exposed ends.
export function jointShadowMoments(groups, base, tilt, range, origin, whole, upper) {
  const mask = translatedMask(groups, base, upper);
  if (!mask) return;
  const { slopes, spans } = mask;
  const at = (t) => cumulative({ sign: 1, slopes, edge: I(t) }, true, range, origin, whole);
  let blocked = whole.map(() => zero);
  for (const [l, h] of spans) {
    const start = at(l),
      end = at(h);
    blocked = blocked.map((v, i) => add(v, sub(start[i], end[i])));
  }
  return { blocked, tilt: add(...tilt.map((q) => I(size(q))))[1] };
}
function translatedMask(groups, base, upper) {
  const shift = {},
    spans = [];
  for (const sides of groups) {
    const [a, b] = sides.map((sites, j) => threshold(sites, base, !!j, shift));
    if (!a || !b || a.sign !== b.sign) return;
    const [left, right] = a.sign > 0 ? [b, a] : [a, b];
    spans.push([left.edge[upper ? 0 : 1], right.edge[upper ? 1 : 0]]);
  }
  return { shift: shift.slopes, slopes: shift.slopes.map(Math.abs), spans: unionSpans(spans) };
}

// Preserve each edge's own source motion if every ordering follows
// over the whole source square. Testing independent depth ranges would
// reject even two closely spaced edges that translate together.
function movingBands(groups, base) {
  const bands = [];
  const before = (a, b) =>
    sub(I(b.t), I(a.t))[0] > add(...a.shift.map((x, j) => I(size(sub(I(x), I(b.shift[j]))))))[1];
  for (const sides of groups) {
    const pair = sides.map((sites, j) => {
      const frame = {},
        q = threshold(sites, base, !!j, frame);
      return q && { ...q, shift: frame.slopes };
    });
    if (pair.some((q) => !q) || pair[0].sign !== pair[1].sign) return;
    if (pair[0].sign > 0) pair.reverse();
    bands.push(pair.map(({ edge, shift }, j) => ({ t: edge[j], shift })));
  }
  bands.sort((a, b) => a[0].t - b[0].t);
  const list = bands.flat();
  if (list.every((p, i) => !i || before(list[i - 1], p))) return { bands, independent: true };
  // If ownership can change, charge a common outer union, never the
  // sum of overlapping shadows.
  const mask = translatedMask(groups, base, true);
  if (mask)
    return {
      bands: mask.spans.map((span) => span.map((t) => ({ t, shift: mask.shift }))),
      independent: false,
    };
}

// Outside the moving outer union the corresponding ray is clear.
// Both bounds are for the same positive spatial submeasure, even
// where the true finite end exposes additional emitter area.
export function translatedExposure(groups, base, tilt) {
  if (!groups.length) return;
  const mask = movingBands(groups, base);
  if (!mask) return;
  const weight = sub(one, add(...tilt.map((q) => I(size(q)))))[0];
  if (!(weight > 0)) return;
  const terms = mask.bands.flatMap((pair) =>
    pair.map(({ t, shift }, j) => [t, j ? 1 : -1, shift.map(Math.abs)]),
  );
  // If a depth is blocked everywhere on the connected source square,
  // the blocking band is constant by strict separation. Enlarge each
  // such dark core outward for use by the positive reach test.
  const cores = mask.bands.map((pair) =>
    pair.map(({ t, shift }, j) => {
      const radius = Math.max(0, add(...shift.map((x) => I(Math.abs(x))))[0]);
      return add(I(t), I(j ? -radius : radius))[j];
    }),
  );
  // Some consumers need the upper as well when the lower vanishes.
  // Keep that distinction out of the positive-support admission test.
  function enclose(range) {
    const origin = range[0],
      width = sub(I(range[1]), I(origin));
    let p = one;
    const whole = [1, 2, 3, 4].map((k) => div((p = mul(p, width)), I(k)));
    let m = whole;
    for (const [t, sign, slopes] of terms) {
      const values = cumulative({ sign: 1, slopes, edge: I(t) }, true, range, origin, whole);
      m = m.map((v, i) => add(v, mul(I(sign), values[i])));
    }
    const result = m.map((v, i) => mul(I(weight), [Math.max(0, v[0]), Math.min(whole[i][1], v[1])]));
    if (result.every(([a, b]) => a <= b)) return result;
  }
  function restrict(range) {
    const result = enclose(range);
    if (result?.[0][0] > 0) return result;
  }
  // Integrate the two uniform source coordinates analytically. This
  // point read is used for independent checks of the same spatial law.
  function at(x) {
    const cdf = (t, slopes) => {
      const [a, b] = [...slopes].sort((a, b) => b - a);
      const y = x - t;
      if (y <= -a - b) return 0;
      if (y >= a + b) return 1;
      if (Math.abs(y) <= a - b) return (y + a) / (2 * a);
      const z = (a + b - Math.abs(y)) ** 2 / (8 * a * b);
      return y > 0 ? 1 - z : z;
    };
    return (
      weight *
      Math.max(
        0,
        terms.reduce((s, [t, k, slopes]) => s + k * cdf(t, slopes), 1),
      )
    );
  }
  return { restrict, enclose, at, ...mask, cores, weight };
}
// CDF of the sum of two independent uniform coordinates. Corner
// differences of truncated powers include both partial triangles and
// the central trapezoid. Drop a zero width before taking differences.
function cumulative({ sign, slopes, edge }, upper, range, origin, whole) {
  const increasing = sign > 0;
  const t = edge[upper === increasing ? 0 : 1];
  let corners = [[I(t), one]],
    degree = 0;
  for (const d of slopes)
    if (d) {
      degree++;
      const scale = mul(I(2 * degree), I(d));
      corners = corners.flatMap(([x, w]) => [
        [sub(x, I(d)), div(w, scale)],
        [add(x, I(d)), neg(div(w, scale))],
      ]);
    }
  const sums = whole.map(() => zero);
  for (const [x, w] of corners) {
    // Integrate (s-origin)^i (s-x)_+^degree by expanding about x.
    const powers = range.map((s) => {
      const d = sub(I(s), x),
        p = [one],
        positive = d.map((v) => Math.max(0, v));
      for (let j = 1; j <= degree + whole.length; j++) p.push(mul(p[j - 1], positive));
      return p;
    });
    const moment = whole.map((_, j) => {
      const k = j + degree + 1;
      return div(sub(powers[1][k], powers[0][k]), I(k));
    });
    const delta = sub(x, I(origin));
    let poly = [one];
    for (let i = 0; i < whole.length; i++) {
      const v = poly.reduce((s, b, j) => add(s, mul(b, moment[j])), zero);
      sums[i] = add(sums[i], mul(w, v));
      poly = Array.from({ length: i + 2 }, (_, j) => add(poly[j - 1] ?? zero, mul(delta, poly[j] ?? zero)));
    }
  }
  return sign > 0 ? sums : sums.map((v, i) => sub(whole[i], v));
}
export function shadowMoments(sides, base, tilt, range, origin, whole, upper) {
  const [low, high] = sides.map((sites, j) => threshold(sites, base, !!j));
  if (!low || !high) return;
  const a = cumulative(high, upper, range, origin, whole),
    b = cumulative(low, !upper, range, origin, whole);
  // Weight the visible complement below, so narrow dark residuals do
  // not pay the cosine error of a whole bright emitter.
  const r = add(...tilt.map((q) => I(size(q))))[1];
  return { blocked: a.map((v, i) => sub(v, b[i])), tilt: r };
}

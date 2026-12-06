// Positive all-order transfer on opposite, congruent, mutually visible ports.
// The intermediate hit is distributed over the real receiving sheet. Keep
// its first and second spatial moments bounded until the next aperture.
import {
  interval as I,
  add,
  mul,
  div,
  sqrt,
  angle,
  pi,
  logRatio,
  beerEnclosure,
} from '../elementary-interval.js';
import { rectanglePupil } from './sheet-pupil.js';

const zero = I(0),
  one = I(1);
const neg = (x) => [-x[1], -x[0]];
const sub = (x, y) => add(x, neg(y));
const sq = (x) => {
  const near = Math.max(0, x[0], -x[1]),
    far = Math.max(-x[0], x[1]);
  return [Math.max(0, mul(I(near), I(near))[0]), mul(I(far), I(far))[1]];
};
const midpoint = (r) => mul(I(0.5), add(I(r[0]), I(r[1])));
const width = (r) => sub(I(r[1]), I(r[0]));
const pos = (q) => Math.max(0, q[0]);

// d_xx d_yy F = h² / (pi (h²+x²+y²)²). The additive log(h²)
// cancels in the oriented corner differences. Normalize by h before
// differencing so the primitive also works in translated small rooms.
export function parallelExchange(h, source, receiver) {
  const ends = (a, b) =>
    [0, 1].flatMap((i) =>
      [0, 1].map((j) => ({
        v: div(sub(I(a[i]), I(b[j])), h),
        sign: i === j ? -1 : 1,
      })),
    );
  const X = ends(source[0], receiver[0]),
    Y = ends(source[1], receiver[1]);
  const term = (x, y) => {
    const d = sqrt(add(one, sq(y)));
    return mul(mul(x, d), angle(div(x, d)));
  };
  let total = zero;
  for (const x of X)
    for (const y of Y) {
      const r = add(sq(x.v), sq(y.v));
      const log = logRatio(one, add(one, r), r);
      const value = sub(add(term(x.v, y.v), term(y.v, x.v)), mul(I(0.5), log));
      total = add(total, x.sign === y.sign ? value : neg(value));
    }
  const result = mul(div(sq(h), mul(I(2), pi)), total);
  return [pos(result), Math.max(0, result[1])];
}

// A radial decreasing kernel restricted to an interval is a positive
// mixture of uniform intervals about its pole, clipped at the two ends.
// The mean lies between the pole and midpoint. The second moment about
// the midpoint is maximal when the nearer or farther end is just reached.
// Between those events it is convex in the moving endpoint.
function coordinate(port, source) {
  const mid = midpoint(port),
    half = mul(I(0.5), width(port));
  const u = sub(source, mid),
    far = Math.max(-u[0], u[1]);
  const v = I(Math.min(far, half[1]));
  const second = Math.max(div(sq(half), I(3))[1], add(sq(v), div(sq(sub(half, v)), I(3)))[1]);
  return { first: [Math.min(0, u[0]), Math.max(0, u[1])], second };
}
const density = (law, distance) => pos(add(I(law.tail), div(I(law.scale), sq(I(distance)))));
export function parallelSpatialReturn(op, face, box, albedo, loop) {
  if (!op.operands || op.geometry.a !== op.geometry.b) return;
  const { foot, color, sigma } = op.operands,
    g = op.geometry,
    uv = g.uv;
  const h = g.height(face);
  if (!(h[0] > 0)) return;
  const h2 = sq(h),
    area = uv.map((j) => box[j]),
    origin = area.map(midpoint);
  const range2 = area.reduce((a, r) => add(a, sq(width(r))), h2);
  const maxLength = sqrt(range2)[1];
  const center = face.map((r, j) => (j === g.a ? r : midpoint(r)));
  const peak = rectanglePupil(box, g.a, g.b, g.sign, center, h)[1];
  const sums = color.map(() => ({ mass: zero, first: [zero, zero], second: zero }));
  let rectangles = 0;
  for (const row of foot.lower) {
    const source = uv.map((j) => [Math.max(box[j][0], row.box[j][0]), Math.min(box[j][1], row.box[j][1])]);
    if (source.some((r) => r[1] <= r[0])) continue;
    rectangles++;
    const flux = parallelExchange(h, source, area);
    const position = area.map((r, j) => coordinate(r, source[j]));
    for (const [c, s] of sums.entries()) {
      if (!row.unit[c]) continue;
      const m = mul(flux, I(row.unit[c]));
      s.mass = add(s.mass, m);
      for (const j of [0, 1]) {
        s.first[j] = add(s.first[j], mul(m, position[j].first));
        s.second = add(s.second, mul(m, I(position[j].second)));
      }
    }
  }
  if (!rectangles) return;
  const laws = sums.map((s, c) => {
    if (!(s.mass[0] > 0 && color[c] > 0 && albedo[c] > 0)) return;
    const T = beerEnclosure(mul(sigma[c], I(maxLength))[1]);
    const factor = mul(mul(I(color[c]), I(albedo[c])), div(h2, pi));
    const scale = pos(mul(mul(factor, s.mass), sq(T)));
    // The loop minimum holds for total returning power by reciprocity.
    // A later arrival anywhere on the port pays at least the far kernel.
    const tail =
      loop[c] > 0 && loop[c] < 1
        ? pos(div(mul(I(scale), I(loop[c])), mul(sub(one, I(loop[c])), sq(range2))))
        : 0;
    const maxLoop = mul(mul(I(color[c]), I(albedo[c])), sq(I(peak)));
    const upper = maxLoop[1] < 1 ? div(mul(factor, s.mass), mul(sub(one, maxLoop), sq(h2)))[1] : Infinity;
    return {
      scale,
      tail,
      upper,
      first: s.first.map((x) => div(x, s.mass)),
      second: div(s.second, s.mass)[1],
    };
  });
  if (!laws.some(Boolean)) return;
  // Independent endpoints Y and W share the same intervening flight.
  // Jensen on (h²+|Y-W|²)^-2 preserves the joint distance. A later
  // receiver can supply either a position or its projected distribution.
  function distance(law, first, second) {
    let q = add(h2, add(I(law.second), I(second)));
    for (const j of [0, 1]) q = sub(q, mul(I(2), mul(law.first[j], first[j])));
    return Math.min(range2[1], q[1]);
  }
  function at(cell, angular = false) {
    if (!uv.every((j, k) => cell[j][0] >= area[k][0] && cell[j][1] <= area[k][1])) return;
    const coords = area.map((r, k) =>
      angular
        ? coordinate(r, cell[uv[k]])
        : {
            first: sub(cell[uv[k]], origin[k]),
            second: sq(sub(cell[uv[k]], origin[k]))[1],
          },
    );
    const second = add(I(coords[0].second), I(coords[1].second))[1];
    return laws.map((l) =>
      l
        ? density(
            l,
            distance(
              l,
              coords.map((x) => x.first),
              second,
            ),
          )
        : 0,
    );
  }
  // For an arbitrary final sheet, charge a blocked subset its minimum
  // squared distance. The rest retains its weighted spatial moment.
  function onSheet(centre, spread) {
    const first = uv.map((j, k) => sub(centre[j], origin[k]));
    const second = first.reduce((v, x) => add(v, sq(x)), I(spread))[1];
    const bounds = laws.map((l) => l && distance(l, first, second));
    return (mass, left, c) => {
      const law = laws[c];
      if (!law || !(left > 0)) return 0;
      const excess = sub(I(bounds[c]), I(h2[0]));
      const q = add(I(h2[0]), div(mul(mass, excess), I(left)))[1];
      return density(law, Math.min(range2[1], q));
    };
  }
  return { rectangles, laws, at, onSheet };
}

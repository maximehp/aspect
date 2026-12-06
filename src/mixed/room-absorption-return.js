// One entering power pays for all wall absorption. At a given receiver,
// distant wall emissions share that power; near walls also have finite
// angular support and a pointwise outgoing radiance limit.
import { wallAndAir } from './shared-scattering-budget.js';
import { facingFraction, normalDensity } from './finite-pupil-measure.js';
import { interval as I, add, mul, div, sqrt, pi } from '../elementary-interval.js';
import { crossQ, dotQ, subQ } from '../authored-scalar.js';
const axes = [0, 1, 2],
  sub = (a, b) => add(a, [-b[1], -b[0]]);
const times = (a, b) => (a && b ? mul(I(a), I(b))[1] : 0);
const plus = (a, b) => (a && b ? add(I(a), I(b))[1] : a || b);
function height(n, point, origin) {
  return axes.reduce(
    (s, j) => (n[j][0] === 0 && n[j][1] === 0 ? s : add(s, mul(n[j], sub(point[j], origin[j])))),
    I(0),
  );
}
export function orientedUnit(geom, side) {
  const len = sqrt(I(dotQ(geom.normal, geom.normal)));
  return geom.normal.map((q) => (q.n ? div(mul(I(side), I(q)), len) : I(0)));
}
function planeMatch(a, b) {
  return (
    crossQ(a.normal, b.normal).every((q) => !q.n) &&
    !dotQ(
      a.normal,
      a.chart.center.map((q, j) => subQ(q, b.chart.center[j])),
    ).n
  );
}
export function lastWallGeometry(target, sides, mirror) {
  const n = target.unit,
    plane = target.geom.chart.center.map(I);
  const donors = sides.flatMap((s, i) => {
    if (planeMatch(target.geom, s.geom)) return [];
    const h = height(n, s.geom.box, plane)[1];
    const alignment = -n.reduce((v, q, j) => add(v, mul(q, s.unit[j])), I(0))[0];
    return h > 0 ? [{ i, s, h, alignment }] : [];
  });
  function kernel(cell, geom, h, signed, alignment = 1) {
    const gap = axes.reduce((a, j) => {
      const v = sub(cell[j], geom.box[j]),
        l = Math.max(0, v[0], -v[1]);
      return l ? add(a, mul(I(l), I(l))) : a;
    }, I(0))[0];
    const v = height(signed ?? geom.unit, cell, geom.origin);
    const donor = signed ? v[1] : Math.max(-v[0], v[1]);
    if (donor <= 0 || h <= 0) return [0, 0];
    const fraction = facingFraction(alignment);
    if (gap <= 0) return [Infinity, fraction];
    const density = Math.min(
      div(I(fraction), mul(pi, I(gap)))[1],
      normalDensity(alignment, v[0]),
      div(mul(I(h), I(donor)), mul(pi, mul(I(gap), I(gap))))[1],
    );
    return [density, Math.min(fraction, times(geom.area, density))];
  }
  const mh = mirror ? height(n, mirror.box, plane)[1] : 0;
  return (cell) => ({
    rows: donors
      .map(({ i, s, h, alignment }) => [i, ...kernel(cell, s.geom, h, s.unit, alignment)])
      .filter((r) => r[2] > 0),
    mirror: mirror ? kernel(cell, mirror, mh)[1] : 0,
  });
}
export function sharedWallReturn(available, rows, limits, c) {
  const sorted = [];
  for (const [i, k, f] of rows) {
    const { charge, peak } = limits[i][c];
    if (!peak) continue;
    sorted.push({ density: times(k, charge), part: times(peak, f), peak });
  }
  sorted.sort((a, b) => b.density - a.density);
  let best = Infinity,
    integral = 0,
    peak = 0;
  for (const row of sorted) {
    best = Math.min(best, plus(Math.min(integral, peak), times(available, row.density)));
    integral = plus(integral, row.part);
    peak = Math.max(peak, row.peak);
  }
  return Math.min(best, integral, peak);
}

// Sort only the source-independent physical absorption rewards. Every
// external spectrum uses the same ordering at this receiving point.
export function orderedWallMeasures(rows, sides, c) {
  return rows
    .filter(([i]) => sides[i].color[c] > 0)
    .map(([i, k, f]) => ({ i, f, density: times(k, sides[i].price[c]) }))
    .sort((a, b) => b.density - a.density);
}
export function sharedLastEvents(available, ordered, limits, c, fullAir, cappedAir) {
  let best = Infinity,
    sumPeak = 0,
    highest = 0;
  const air = Math.min(fullAir, cappedAir);
  let pending;
  // The joint wall/air maximum increases with the wall reward. For
  // identical near light, only the last (smallest) remaining reward can
  // win. Even there, all-wall and all-air are admissible allocations.
  function finish() {
    if (!pending) return;
    const { near, density } = pending,
      wall = times(available, density);
    if (plus(near, Math.max(wall, air)) < best)
      best = Math.min(best, plus(near, wallAndAir(wall, fullAir, cappedAir)));
  }
  for (const { i, f, density } of ordered) {
    const limit = limits[i][c].peak;
    if (!limit) continue;
    const near = Math.min(highest, sumPeak);
    if (pending && near !== pending.near) {
      finish();
      if (plus(near, air) >= best) return best;
    }
    pending = { near, density };
    sumPeak = plus(sumPeak, times(limit, f));
    highest = Math.max(highest, limit);
  }
  finish();
  return Math.min(best, plus(Math.min(sumPeak, highest), air));
}

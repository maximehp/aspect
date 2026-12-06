// Last isotropic scatter at an arbitrary oriented receiver. On an oriented
// line with transverse offset b*u and tangent v, the integral along the
// entire line of (n.x)+ / |x|^3 is h/b, where
// h = hypot(n.u,n.v) + n.u. Over rotations E[h²]=1. The line measure
// above threshold k is therefore 4*pi²/k². Filling the largest kernels
// first, with brightness L and integrated line supremum P, gives at most
// 4*pi*sqrt(L*P). Isotropic scattering and projected averaging divide
// by 4*pi². Shorter, attenuated, or occulted flights can only reduce it.
import { exact, addQ, subQ } from '../authored-scalar.js';
import { reversalLimit, launchRenewal } from './redirect-reversal.js';
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';

const axes = [0, 1, 2];
const minus = (x, y) => add(I(x), I(-y))[0];
const upperRatio = (x, y) => (y > 0 ? div(I(x), I(y))[1] : Infinity);

// A segment joining two convex redirectors lies in their convex hull.
// For every axis and sign, separation from the observation cell is
// bounded below by the linear interpolation of its two endpoint gaps.
// Two such inequalities can eliminate the common interpolation parameter.
// This covers skew connectors whose enclosing box touches the observation.
function connectorPlanes(a, b) {
  const end = (box) => box.flatMap(([l, h]) => [l, -h]);
  const x = end(a),
    y = end(b);
  // Any unit (or shorter) vector gives a distance minorant by projection.
  // Include the coordinate supports and the common external tangents of
  // each pair of projected boxes. The normal need only be approximate.
  const planes = [];
  for (let i = 0; i < 6; i++) {
    planes.push({ i, j: i, s: 1, t: 0, h: Math.min(x[i], y[i]) });
    if (x[i] <= y[i]) continue;
    for (let j = 0; j < 6; j++) {
      if (y[j] <= x[j] || Math.floor(i / 2) === Math.floor(j / 2)) continue;
      const u = y[j] - x[j],
        v = x[i] - y[i];
      const length = sqrt(add(mul(I(u), I(u)), mul(I(v), I(v))))[1];
      if (!(length > 0 && Number.isFinite(length))) continue;
      const s = div(I(u), I(length))[0],
        t = div(I(v), I(length))[0];
      if (!(s > 0 && t > 0)) continue;
      const height = (z) => add(mul(I(s), I(z[i])), mul(I(t), I(z[j])))[0];
      planes.push({ i, j, s, t, h: Math.min(height(x), height(y)) });
    }
  }
  return planes;
}

// A clear connector between distinct convex redirectors lies in the
// medium when both ends do. Use exact sheet extents for flush windows.
function separation(medium, redirectors) {
  const air = axes.map((j) => {
    const x = exact(medium.center[j]),
      h = exact(medium.half[j]);
    return [subQ(x, h), addQ(x, h)];
  });
  let distance = Infinity;
  let other = Infinity,
    closest;
  for (const [i, a] of redirectors.entries()) {
    const range = a.range ?? a.box.map((r) => r.map(exact));
    if (axes.some((j) => subQ(range[j][0], air[j][0]).n < 0n || subQ(air[j][1], range[j][1]).n < 0n))
      return 0;
    for (let k = 0; k < i; k++) {
      const b = redirectors[k].box;
      const gaps = axes.map((j) => Math.max(0, minus(a.box[j][0], b[j][1]), minus(b[j][0], a.box[j][1])));
      const d2 = gaps.reduce((s, x) => add(s, mul(I(x), I(x))), I(0));
      const d = sqrt(d2)[0];
      if (d < distance) {
        other = distance;
        distance = d;
        closest = [a, redirectors[k]];
      } else other = Math.min(other, d);
    }
  }
  if (!(distance > 0)) return;
  const limit =
    closest && distance < other && (reversalLimit(...closest) ?? reversalLimit(closest[1], closest[0]));
  return { distance, pair: limit ? { distance, other, ...limit } : undefined };
}

// Start with one unit leaving a first redirector. A diffuse or air reset
// launches one flight and may fund the next redirector. Between consecutive
// redirectors at least d metres of air are traversed. Each surviving unit
// costs at least sigma_a*d in absorption along that flight. Internal returns
// are included in the total escaping power of their convex owner.
export function prepareAirLines(medium, donors, redirectors) {
  const gaps = separation(medium, redirectors);
  if (!gaps) return;
  return (redirectFraction) => lineBudget(medium, donors, redirectors, gaps, redirectFraction);
}

export function airLinePower(medium, donors, redirectors) {
  return prepareAirLines(medium, donors, redirectors)?.();
}

function lineBudget(medium, donors, redirectors, { distance, pair }, redirectFraction) {
  const terminal = [];
  const launches = axes.map((c) => {
    const albedo = donors.reduce((v, d) => Math.max(v, d.rho[c]), 0);
    const diffuse = upperRatio(albedo, minus(1, albedo));
    const absorption = medium.absorption[c];
    const scatter = upperRatio(medium.scattering[c], absorption);
    terminal[c] = add(I(1), mul(I(2), I(Math.max(diffuse, scatter))))[1];
    const consecutive = distance === Infinity ? 0 : upperRatio(1, mul(I(absorption), I(distance))[0]);
    if (![diffuse, scatter, consecutive].every(Number.isFinite)) return Infinity;
    const air = add(mul(I(2), I(scatter)), I(consecutive));
    const budget = add(I(1), I(Math.max(mul(I(2), I(diffuse))[1], air[1])))[1];
    return redirectFraction === undefined
      ? budget
      : Math.min(
          budget,
          launchRenewal(distance, medium.scattering[c], absorption, albedo, redirectFraction, pair),
        );
  });
  function projected(power, brightness, c, count = launches[c]) {
    if (!power || !brightness || !medium.scattering[c]) return 0;
    if (!Number.isFinite(count)) return Infinity;
    const mass = mul(I(power), I(count));
    const value = div(mul(I(medium.scattering[c]), sqrt(mul(I(brightness), mass))), pi)[1];
    return Number.isFinite(value) ? value : Infinity;
  }
  const pairs = redirectors.flatMap((a, i) =>
    redirectors.slice(0, i).map((b) => connectorPlanes(a.box, b.box)),
  );
  return {
    distance,
    pair,
    launches,
    terminal,
    projected,
    planes: pairs.reduce((s, p) => s + p.length, 0),
    clearance(cell) {
      let gap = Infinity;
      const p = cell.flatMap(([l, h]) => [h, -l]);
      for (const planes of pairs) {
        let distance = 0;
        for (const { i, j, s, t, h } of planes) {
          const top = i === j ? p[i] : add(mul(I(s), I(p[i])), mul(I(t), I(p[j])))[1];
          distance = Math.max(distance, minus(h, top));
          if (distance >= gap) break;
        }
        gap = Math.min(gap, distance);
        if (!gap) break;
      }
      return gap;
    },
    // Count every reset launch. Among redirector launches whose next
    // geometric destination is not another redirector, the full launch
    // pays for a reset, absorption or escape, even if air intervenes.
    // Their sum is at most initial power plus one copy of all reset power.
    // The only remaining flights are on the connector hulls. All air
    // scatter there spends the same absorption budget at distance >= gap.
    prepareSeparated(power, brightness, c) {
      const ordinary = projected(power, brightness, c);
      const near = projected(power, brightness, c, terminal[c]);
      const cost = mul(I(4 * medium.absorption[c]), mul(pi, pi));
      if (!(near < ordinary) || cost[0] <= 0) return () => ordinary;
      const far = div(mul(I(power), I(medium.scattering[c])), cost);
      return (gap) => {
        if (gap === Infinity) return near;
        if (!(gap > 0)) return ordinary;
        const d2 = mul(I(gap), I(gap));
        if (d2[0] <= 0) return ordinary;
        return Math.min(ordinary, add(I(near), div(far, d2))[1]);
      };
    },
  };
}

import { unitCrossing } from './unit-crossing.js';
// Straight diffuse donation after arbitrary previous room interactions. Charge
// the absorption on both physical sides to one entering flux for all visits.
import { interval as I, add, mul, div, sqrt, pi } from '../elementary-interval.js';
import { dotQ, crossQ, subQ } from '../authored-scalar.js';
import { finitePupilMeasure } from './finite-pupil-measure.js';
const channels = [0, 1, 2];
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const product = (a, b, e) => (a && b ? Math.max(0, mul(I(a), I(b))[e]) : 0);
const sum = (a, b, e) => (a && b ? Math.max(0, add(I(a), I(b))[e]) : a || b);
export function sheetAperture(s, u, v) {
  if (
    ![u, v].every(
      (r) => r?.length === 2 && r.every(Number.isFinite) && r[0] >= -1 && r[1] <= 1 && r[0] < r[1],
    )
  )
    return;
  const g = s.geom,
    chart = g.chart;
  const box = chart.center.map((x, j) => {
    if (!chart.axisU[j].n && !chart.axisV[j].n) return I(x);
    return add(I(x), add(mul(I(chart.axisU[j]), u), mul(I(chart.axisV[j]), v)));
  });
  const area = mul(sqrt(I(dotQ(g.normal, g.normal))), mul(sub(I(u[1]), I(u[0])), sub(I(v[1]), I(v[0]))));
  // Only integrate over an inscribed physical rectangle. An enclosing
  // chart box is fine for a pointwise infimum but can add nonexistent area.
  const dirs = [chart.axisU, chart.axisV];
  let inner;
  if (dirs.every((d) => d.filter((q) => q.n).length === 1)) {
    inner = box.map((r, j) => {
      const k = dirs.findIndex((d) => d[j].n);
      if (k < 0) return r;
      const ends = [u, v][k].map((t) => add(I(chart.center[j]), mul(I(dirs[k][j]), I(t))));
      return [Math.min(...ends.map((q) => q[1])), Math.max(...ends.map((q) => q[0]))];
    });
  }
  return {
    ...g,
    box,
    inner,
    whole: [u, v].every((r) => r[0] === -1 && r[1] === 1),
    area: area[1],
    minimumArea: Math.max(0, area[0]),
  };
}
export function settledDiffuseCollection(
  target,
  aperture,
  sides,
  owners,
  measure,
  weights,
  ingress,
  bridges,
  obstacles,
  reachByEmitter,
  excursions,
  crossing,
  nextLanding,
) {
  const scattered = [0, 0, 0];
  const rows = [],
    eligible = new Set(owners),
    reward = [0, 0, 0];
  let angular = 0;
  for (const s of sides) {
    if (s.id === target.id || s.law || !s.within || !eligible.has(s.id)) continue;
    const g = s.geom;
    if (
      crossQ(g.normal, target.geom.normal).every((q) => !q.n) &&
      !dotQ(
        g.normal,
        g.chart.center.map((q, j) => subQ(q, target.geom.chart.center[j])),
      ).n
    )
      continue;
    const half = (plane, box) =>
      plane.unit.reduce((h, n, j) => add(h, mul(n, sub(box[j], plane.geom.origin[j]))), I(0))[1];
    if (half(s, aperture.box) <= 0 || half(target, g.box) <= 0) continue;
    const f = finitePupilMeasure(aperture, g.box, s.unit),
      back = finitePupilMeasure(g, aperture.box, target.unit);
    if (!(f > 0 && back > 0)) continue;
    for (const c of channels) reward[c] = Math.max(reward[c], product(f, s.price[c], 1));
    rows.push({ id: s.id, side: s.side, f, back });
    for (const gap of bridges?.get(s)?.gaps ?? []) {
      const light = gap.collect(target, aperture.box, obstacles);
      for (const c of channels) scattered[c] = sum(scattered[c], light[c], 0);
    }
    angular = Math.min(1, sum(angular, back, 1));
  }
  const lower = [0, 0, 0],
    repeated = [0, 0, 0];
  const landings = [];
  const crossingWork = { tests: 0, intersections: 0, endpoints: 0, terms: 0, declines: 0 },
    crossingArea = [0, 0, 0];
  const mixedArea = [0, 0, 0];
  const spatialWork = {},
    areaFirst = [0, 0, 0],
    areaLater = [0, 0, 0];
  const admitted = new Set(rows.map((r) => r.id + ',' + r.side));
  for (const [i, { t }] of target.lamps.entries()) {
    const mass = crossing?.(target, i, aperture.inner, admitted, crossingWork, landings);
    const mean = channels.map((c) => (mass?.[c] ? Math.max(0, div(I(mass[c]), I(aperture.area))[0]) : 0));
    for (const c of channels) crossingArea[c] = sum(crossingArea[c], product(weights[i][c], mean[c], 0), 0);
    const mixed = excursions?.area(target, i, aperture.inner, aperture.area, admitted);
    if (mixed)
      for (const c of channels) mixedArea[c] = sum(mixedArea[c], product(weights[i][c], mixed[c], 0), 0);
    const reached = reachByEmitter?.get(i)?.material(target, aperture.box, admitted);
    const integrated = reachByEmitter
      ?.get(i)
      ?.aperture(target, aperture.inner, aperture.area, admitted, spatialWork, aperture.whole, true);
    const later = t.donatedReturn?.(aperture.box, admitted);
    const first = [0, 0, 0];
    for (const donor of t.sheetDonors) {
      if (!rows.some((r) => r.id === donor.id && r.side === donor.side)) continue;
      const value = donor.op.lower(aperture.box);
      for (const c of channels) first[c] = sum(first[c], value[c], 0);
    }
    for (const c of channels) {
      const direct = Math.max(first[c], reached?.first[c] ?? 0);
      const returned = Math.max(later?.[c] ?? 0, reached?.later[c] ?? 0);
      areaFirst[c] = sum(
        areaFirst[c],
        product(Math.max(direct, integrated?.first[c] ?? 0, mean[c]), weights[i][c], 0),
        0,
      );
      areaLater[c] = sum(
        areaLater[c],
        product(Math.max(returned, integrated?.later[c] ?? 0), weights[i][c], 0),
        0,
      );
      lower[c] = sum(lower[c], product(direct, weights[i][c], 0), 0);
      repeated[c] = sum(repeated[c], product(returned, weights[i][c], 0), 0);
    }
  }
  const upper = target.color.map((rho, c) => {
    if (!rho || !reward[c]) return 0;
    // Along all eligible last flights, P <= reward * absorption at donors.
    // Absorption at the receiver costs an additional (1-rho)*P.
    const inverse = Number.isFinite(reward[c]) ? Math.max(0, div(I(1), I(reward[c]))[0]) : 0;
    const cost = add(I(inverse), sub(I(1), I(rho)))[0];
    const denominator = product(product(pi[0], aperture.minimumArea, 0), Math.max(0, cost), 0);
    const power = (q) => (denominator > 0 ? div(I(product(rho, q, 1)), I(denominator))[1] : Infinity);
    const clean = measure.source?.clean[c];
    return Math.min(
      product(rho, product(angular, measure.peak[c], 1), 1),
      power(ingress.upper[c]),
      clean === undefined
        ? Infinity
        : sum(product(rho, product(angular, clean, 1), 1), power(measure.source.exceptional[c]), 1),
    );
  });
  const linked = new Map();
  return {
    bounds: [lower.map((v, c) => sum(sum(v, repeated[c], 0), scattered[c], 0)), upper],
    meanBounds: [
      areaFirst.map((v, c) => sum(sum(v, areaLater[c], 0), sum(scattered[c], mixedArea[c], 0), 0)),
      upper,
    ],
    mixedArea,
    crossingOnto(id, side) {
      const key = [id, side].join(',');
      if (!linked.has(key))
        linked.set(key, unitCrossing(crossing, target, landings, id, side, weights, nextLanding));
      return linked.get(key);
    },
    crossingArea,
    crossingWork,
    areaFirst,
    areaLater,
    spatialWork,
    scattered,
    repeated,
    rows,
    reward,
    angular,
    area: aperture.minimumArea,
  };
}

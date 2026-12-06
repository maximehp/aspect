// A uniformly illuminated part of a matte donor can serve every point
// of another face through the same visible area and squared-distance
// moment. Use physical blocker silhouettes to remove uncertain strips.
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
import { clearBoxFlight, possibleFlightOrigin, possibleFlightEnd } from './convex-flight-clearance.js';
import { clearMatteInterior } from './clear-matte-interior.js';
import { openIntervals } from './illuminated-diffuse-transfer.js';
import { sheetChart } from '../sheet-geometry.js';
import { subQ } from '../authored-scalar.js';
import { exchangeScope } from './sheet-donation.js';
import { sameBox } from './extent-snapshot.js';
const axes = [0, 1, 2];
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const supplies = new WeakMap();
export function visibleMatteSupply(room, donor, target, lit, id, obstacles, sigma, charts, work) {
  const a = donor.axis,
    b = target.axis;
  if (a === b && donor.sign === target.sign) return;
  if (mul(I(donor.sign), sub(target.box[a], I(donor.qbox[a][0])))[1] <= 0) return;
  const activeRows = lit.filter((row) => row.emitter === id);
  if (!activeRows.length) return;
  // Exclude a blocker for the entire illuminated support before restricting
  // either endpoint. The hull is used only for rejection, preserving gaps.
  const hull = axes.map((j) =>
    activeRows.reduce(
      ([lo, hi], row) => [Math.min(lo, row.box[j][0]), Math.max(hi, row.box[j][1])],
      [Infinity, -Infinity],
    ),
  );
  // From this side onward only the admitted extent and unit density
  // matter. Compare both even for the same lamp. Bind current owners,
  // reflectance and extinction after recovering the spatial moments.
  const scope = exchangeScope(charts, obstacles, donor, target);
  let directory;
  if (scope && axes.every((j) => hull[j][0] >= donor.box[j][0] && hull[j][1] <= donor.box[j][1])) {
    directory = supplies.get(scope.laws);
    if (!directory) supplies.set(scope.laws, (directory = new Map()));
    const prior = directory.get(scope.address);
    if (
      prior &&
      sameBox(prior.box, target.box) &&
      prior.rows.length === activeRows.length &&
      prior.rows.every(({ box, unit, longitudinal }, i) => {
        const row = activeRows[i];
        return (
          longitudinal === row.longitudinal &&
          sameBox(box, row.box) &&
          unit.every((v, c) => v === row.unit[c])
        );
      })
    ) {
      if (work) work.sharedVisible = (work.sharedVisible ?? 0) + 1;
      return bindSupply(prior.data, donor, target, sigma);
    }
  }
  const data = projectSupply(room, donor, target, activeRows, obstacles, hull);
  if (directory)
    directory.set(scope.address, {
      box: target.box,
      rows: activeRows.map(({ box, unit, longitudinal }) => ({ box, unit, longitudinal })),
      data,
    });
  return bindSupply(data, donor, target, sigma);
}
function projectSupply(room, donor, target, activeRows, obstacles, hull) {
  const a = donor.axis,
    b = target.axis;
  const origin = target.box.map(([l, h]) => I(l + (h - l) / 2));
  const screens = obstacles.filter((o) => {
    if (o.receiver === donor.receiver || o.receiver === target.receiver) return false;
    if (activeRows.length > 1 && clearBoxFlight(hull, target.box, [o])) return false;
    if (o.receiver === undefined) return true;
    const c = sheetChart(room.rectangles[o.receiver]);
    return !axes.some(
      (j) =>
        !(c.axisU[j].n || c.axisV[j].n) &&
        [-1, 1].some((s) => {
          const k = s > 0 ? 0 : 1,
            side = BigInt(s);
          const d = side * subQ(donor.qbox[j][k], c.center[j]).n;
          const t = side * subQ(target.qbox[j][k], c.center[j]).n;
          return d >= 0n && t >= 0n && (d > 0n || t > 0n);
        }),
    );
  });
  const empty = () => axes.map(() => ({ mass: I(0), first: axes.map(() => I(0)), second: I(0) }));
  const fixed = empty(),
    conditional = [],
    uv = axes.filter((j) => j !== b);
  let regions = 0;
  for (const row of activeRows) {
    const z = row.longitudinal;
    const cuts = [];
    for (const obstacle of screens) {
      const span = possibleFlightOrigin(row.box, target.box, obstacle, z);
      if (span) cuts.push({ obstacle, span });
    }
    const clear = openIntervals(
      ...row.box[z],
      cuts.map((cut) => cut.span),
    );
    const pieces = [
      ...clear.map((span) => ({ span, common: true })),
      ...openIntervals(...row.box[z], clear).map((span) => ({ span, common: false })),
    ];
    for (const {
      span: [lo, hi],
      common,
    } of pieces) {
      const patch = row.box.map((v, j) => (j === z ? [lo, hi] : v)),
        tangents = axes.filter((j) => j !== a);
      const masks = [];
      if (!common)
        for (const { obstacle, span } of cuts) {
          if (span[1] < lo || span[0] > hi) continue;
          const plane = I(target.qbox[b][0]);
          const depth = mul(I(target.sign), sub(obstacle[b], plane));
          if (depth[1] <= 0 || depth[0] >= mul(I(target.sign), sub(patch[b], plane))[1]) continue;
          const mask = possibleFlightEnd(patch, target.box, obstacle, uv);
          if (mask) masks.push(mask);
        }
      if (
        masks.some((rect) =>
          uv.every((j, k) => rect[k][0] <= target.box[j][0] && rect[k][1] >= target.box[j][1]),
        )
      )
        continue;
      const H = mul(I(target.sign), sub(patch[b], I(target.qbox[b][0])));
      if (H[0] < 0 || H[1] <= 0) continue;
      const width = patch.map(([l, h], j) => (j === a ? I(0) : sub(I(h), I(l))));
      const v = patch.map(([l, h], j) =>
        sub(j === a ? I(donor.qbox[a][0]) : mul(I(0.5), add(I(l), I(h))), origin[j]),
      );
      const centerHeight = mul(I(target.sign), add(v[b], sub(origin[b], I(target.qbox[b][0]))));
      if (centerHeight[0] <= 0) continue;
      const variance = width.map((w) => div(mul(w, w), I(12)));
      // With density proportional to signed donor height, only its
      // receiving-normal coordinate acquires a mean shift.
      const shift = div(mul(I(target.sign), variance[b]), centerHeight);
      const first = v.map((x, j) => (j === b ? add(x, shift) : x));
      const second = v.reduce((s, x, j) => add(s, add(mul(x, x), variance[j])), mul(I(2), mul(v[b], shift)));
      const mass = mul(mul(width[tangents[0]], width[tangents[1]]), centerHeight);
      const sums = masks.length ? empty() : fixed;
      if (masks.length) conditional.push({ masks, sums });
      for (const c of axes) {
        if (!row.unit[c]) continue;
        const weight = mul(I(row.unit[c]), mass),
          t = sums[c];
        t.mass = add(t.mass, weight);
        t.first = t.first.map((x, j) => add(x, mul(weight, first[j])));
        t.second = add(t.second, mul(weight, second));
      }
      regions++;
    }
  }
  if (!regions) return;
  return { regions, origin, fixed, conditional };
}
function bindSupply(data, donor, target, sigma) {
  if (!data) return;
  const { regions, origin, fixed, conditional } = data;
  const a = donor.axis,
    uv = axes.filter((j) => j !== target.axis);
  const height = (cell) => mul(I(donor.sign), sub(cell[a], I(donor.qbox[a][0])));
  function moments(sums) {
    return sums.map((t, c) =>
      t.mass[0] > 0
        ? {
            mass: div(mul(t.mass, I(target.color[c])), pi),
            first: t.first.map((v) => div(v, t.mass)),
            second: div(t.second, t.mass),
          }
        : undefined,
    );
  }
  const initial = moments(fixed);
  return {
    regions,
    areaMoments: { origin, fixed, conditional, donor },
    interiors() {
      const masks = conditional.map((t) => t.masks);
      if (initial.some(Boolean)) masks.push([]);
      return masks.map((m) => clearMatteInterior(target, m, donor)).filter(Boolean);
    },
    lower(cell) {
      const h = height(cell);
      if (h[0] <= 0) return [0, 0, 0];
      const offset = cell.map((r, j) => sub(r, origin[j]));
      const active = conditional.filter(
        ({ masks }) =>
          !masks.some((rect) => uv.every((j, k) => cell[j][0] <= rect[k][1] && cell[j][1] >= rect[k][0])),
      );
      const totals = active.length
        ? moments(
            axes.map((c) =>
              active.reduce((t, r) => {
                const u = r.sums[c];
                return {
                  mass: add(t.mass, u.mass),
                  first: t.first.map((v, j) => add(v, u.first[j])),
                  second: add(t.second, u.second),
                };
              }, fixed[c]),
            ),
          )
        : initial;
      return totals.map((t, c) => {
        if (!t) return 0;
        const s = offset.reduce((v, x, j) => add(v, sub(mul(x, x), mul(I(2), mul(x, t.first[j])))), t.second);
        if (!(s[1] > 0)) return 0;
        const r2 = I(s[1]),
          tau = Math.max(0, mul(sigma[c], sqrt(r2))[1]);
        return Math.max(0, div(mul(mul(h, t.mass), beerEnclosure(tau)), mul(r2, r2))[0]);
      });
    },
  };
}

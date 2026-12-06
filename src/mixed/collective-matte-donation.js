// Combine height-weighted emission over distinct real materials before
// evaluating the radial Beer kernel. The donor-normal height is affine in
// the receiver position, including for walls on different planes.
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
import { visibleMatteSupply } from './visible-matte-supply.js';
const axes = [0, 1, 2],
  zero = () => [0, 0, 0],
  sub = (a, b) => add(a, [-b[1], -b[0]]);
const plus = (a, b) => (a && b ? Math.max(0, add(I(a), I(b))[0]) : a || b);
export function illuminatedDonationRegion(t) {
  if (!t.s.within || t.d?.axis === undefined || (!t.into.length && !t.sheetDonors?.length)) return;
  const tangent = axes.filter((j) => j !== t.d.axis);
  const candidates = [t.d.innerBox, ...t.into.flatMap(({ op }) => op.interiors())];
  let best,
    score = 0;
  for (const box of candidates) {
    const area = tangent.reduce((v, j) => v * Math.max(0, box[j][1] - box[j][0]), 1);
    if (!area || t.d.sealed?.contains(box)) continue;
    const unit = t.firstDonation?.(box) ?? t.into.reduce((v, { op }) => op.lower(box).map((x, c) => plus(v[c], x)), zero());
    const weight = area * (unit[0] + unit[1] + unit[2]);
    if (weight > score) {
      best = { box, unit, emitter: t.fields[0].emitter, longitudinal: tangent[1] };
      score = weight;
    }
  }
  return best;
}
// Coefficients of four affine coordinates (1, x, y, z) for each of the
// five source moments: mass, three first moments and squared distance.
function coefficients() {
  return axes.map(() => Array.from({ length: 5 }, () => Array.from({ length: 4 }, () => I(0))));
}
function inc(a, b) {
  return b[0] === 0 && b[1] === 0 ? a : add(a, b);
}
function combineMoments(out, sums, donor, origin) {
  const a = donor.axis,
    h = mul(I(donor.sign), sub(origin[a], I(donor.qbox[a][0])));
  for (const c of axes) {
    const s = sums[c];
    if (s.mass[0] <= 0) continue;
    [s.mass, ...s.first, s.second].forEach((m, i) => {
      const f = out[c][i];
      f[0] = inc(f[0], mul(h, m));
      f[a + 1] = inc(f[a + 1], mul(I(donor.sign), m));
    });
  }
}
function together(target, ops, sigma) {
  if (!ops.length) return;
  const origin = ops[0].areaMoments.origin,
    fixed = coefficients(),
    guarded = new Map();
  const tangent = axes.filter((j) => j !== target.axis);
  function retain(d, masks, sums) {
    if (!sums.some((s) => s.mass[0] > 0)) return;
    const a = d.axis,
      H = mul(I(d.sign), sub(target.box[a], I(d.qbox[a][0])));
    if (H[1] <= 0) return;
    const plane = H[0] <= 0 ? { a, sign: d.sign, depth: I(d.qbox[a][0]) } : undefined;
    if (!plane && !masks.length) {
      combineMoments(fixed, sums, d, origin);
      return;
    }
    const key = JSON.stringify([plane, masks]);
    let g = guarded.get(key);
    if (!g) {
      g = { plane, masks, table: coefficients() };
      guarded.set(key, g);
    }
    combineMoments(g.table, sums, d, origin);
  }
  for (const op of ops) {
    const { donor, fixed: sums, conditional } = op.areaMoments;
    retain(donor, [], sums);
    for (const g of conditional) retain(donor, g.masks, g.sums);
  }
  // Store the nonzero terms of the prepared polynomial once; material
  // coordinate changes only alter the position substituted in it.
  function compact(table) {
    return table.map((channel) =>
      channel.map((row) => row.flatMap((v, k) => (v[0] || v[1] ? [{ v, k }] : []))),
    );
  }
  const core = compact(fixed),
    groups = [...guarded.values()].map((g) => ({ ...g, table: compact(g.table) }));
  const words = (t) => t.reduce((s, row) => s + row.reduce((n, r) => n + r.length, 0), 0);
  function lower(cell) {
    const offset = cell.map((v, j) => sub(v, origin[j]));
    const active = [core];
    for (const g of groups) {
      if (g.plane) {
        const { a, sign, depth } = g.plane;
        if (mul(I(sign), sub(cell[a], depth))[0] <= 0) continue;
      }
      if (!g.masks.some((r) => tangent.every((j, k) => cell[j][0] <= r[k][1] && cell[j][1] >= r[k][0])))
        active.push(g.table);
    }
    const norm = offset.reduce((s, v) => add(s, mul(v, v)), I(0));
    return axes.map((c) => {
      if (!target.color[c]) return 0;
      const m = Array.from({ length: 5 }, () => I(0));
      for (const table of active)
        for (const [i, row] of table[c].entries())
          for (const { k, v } of row) m[i] = inc(m[i], k ? mul(v, offset[k - 1]) : v);
      const mass = m[0];
      if (mass[0] <= 0) return 0;
      const linear = axes.reduce((s, j) => add(s, mul(offset[j], m[j + 1])), I(0));
      const Q = add(sub(mul(norm, mass), mul(I(2), linear)), m[4]);
      const upper = div(Q, mass)[1];
      if (!(upper > 0)) return 0;
      const r2 = I(upper),
        T = beerEnclosure(Math.max(0, mul(sigma[c], sqrt(r2))[1]));
      return Math.max(0, div(mul(mul(I(target.color[c]), mass), T), mul(pi, mul(r2, r2)))[0]);
    });
  }
  return {
    lower,
    groups: groups.length,
    terms: words(core) + groups.reduce((s, g) => s + words(g.table), 0),
  };
}
export function collectiveMatteDonation(room, rows, emitter, obstacles, sigma) {
  // The supplied comparison tags light which has already made one diffuse
  // donation. Its next visits cannot double-count direct or first donation.
  const seeds = rows.flatMap((t) => {
    const patch = illuminatedDonationRegion(t);
    return patch ? [{ t, patch }] : [];
  });
  const fields = new Map();
  for (const r of rows) {
    if (!r.s.within || r.d?.axis === undefined) continue;
    const ops = seeds.flatMap(({ t, patch }) => {
      if (t.s.id === r.s.id) return [];
      const op = visibleMatteSupply(room, t.d, r.d, [patch], emitter, obstacles, sigma);
      return op ? [op] : [];
    });
    const field = together(r.d, ops, sigma);
    if (field) fields.set(r, field);
  }
  // T h >= gamma h on the support of h. Sum the resulting positive
  // geometric minorant on the true infinite physical response.
  const gain = axes.map((c) => {
    let active = false,
      min = Infinity;
    for (const { t, patch } of seeds)
      if (patch.unit[c]) {
        active = true;
        const v = fields.get(t)?.lower(patch.box)[c] ?? 0;
        min = Math.min(min, v ? div(I(v), I(patch.unit[c]))[0] : 0);
      }
    return active && min >= 0 && min < 1 ? min : 0;
  });
  const terms = [...fields.values()].reduce((s, f) => s + f.terms, 0),
    groups = [...fields.values()].reduce((s, f) => s + f.groups, 0);
  return {
    gain,
    terms,
    groups,
    seeds: seeds.map(({ t }) => [t.s.id, t.s.side]),
    at(t, cell) {
      return (
        fields
          .get(t)
          ?.lower(cell)
          .map((v, c) => (v ? Math.max(0, div(I(v), sub(I(1), I(gain[c])))[0]) : 0)) ?? zero()
      );
    },
  };
}

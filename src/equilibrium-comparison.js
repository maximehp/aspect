import { equilibriumSolve } from './light-work.js';
import { allocatedMass, incidentCeiling } from './transport-support.js';
import { roundedNumber } from './authored-scalar.js';
import { matchedRadiance } from './constant-domain.js';
// Enclose arbitrary-order transport using each convex owner's physical inability
// to illuminate itself. These are extremal comparisons, never field unknowns.
// In a closed domain the lower comparison uses unit total hemisphere measure.
// A zero-radiance escape destination restores that property for an open domain.
export function extremalReturn(owners, source, reflectance, maximum, escape) {
  equilibriumSolve();
  const select = maximum ? Math.max : Math.min,
    initial = maximum ? -Infinity : Infinity;
  const candidates = escape || owners.length < 2 ? [...owners, -1] : owners;
  const b = (i) => (i < 0 ? 0 : source(i)),
    r = (i) => (i < 0 ? 0 : reflectance(i));
  let value = initial,
    winner = -1;
  for (const i of candidates)
    for (const j of candidates) {
      if (i === j) continue;
      const product = r(i) * r(j);
      if (product >= 1 || !Number.isFinite(b(i)) || !Number.isFinite(b(j))) {
        const fallback = maximum ? Infinity : 0;
        return {
          global: fallback,
          incoming: new Map(owners.map((k) => [k, fallback])),
          outgoing: new Map(owners.map((k) => [k, fallback])),
        };
      }
      const pair = (b(i) + r(i) * b(j)) / (1 - product);
      if (value === initial || select(value, pair) !== value) {
        winner = i;
        value = pair;
      }
    }
  if (value === initial) value = 0;
  const outgoing = new Map(candidates.map((i) => [i, i === winner ? value : b(i) + r(i) * value]));
  const incoming = new Map(
    owners.map((i) => [i, candidates.reduce((v, j) => (j === i ? v : select(v, outgoing.get(j))), initial)]),
  );
  return { global: value, incoming, outgoing };
}

// Establish a common constant solution by exact comparison of the authored
// coefficients. Near-equality of floating enclosures is insufficient here.
export function uniformEquilibrium(domain, shapes) {
  if (domain.source.some((v) => v !== 0) || domain.high.some((e) => !Number.isFinite(e.global))) return null;
  return matchedRadiance(domain.members, shapes, domain.escape, k => domain.high[k].leakage)?.map(roundedNumber) ?? null;
}

// An extremum subject to physical per-destination angular caps. A policy is
// an ordering of possible outgoing radiances. Its linear system sums the
// entire geometric comparison at once. The residual certifies the upper
// comparison independently of whether its active ordering has stabilized.
function solveExtremum(caps, rho, base, values, groups, limits) {
  const count = caps.length;
  let iterations = 0;
  const orderOf = (v) => v.map((_, i) => i).sort((a, b) => v[b] - v[a] || a - b);
  let order = orderOf(values);
  for (; iterations <= count; iterations++) {
    equilibriumSolve();
    const rows = caps.map((row, i) => allocatedMass(order, row, groups, limits?.[i]));
    const a = rows.map((row, i) =>
      Float64Array.from({ length: count + 1 }, (_, j) =>
        j === count ? base[i] : (i === j ? 1 : 0) - rho[i] * row[j],
      ),
    );
    // A transient nonnegative transport comparison has positive pivots.
    for (let i = 0; i < count; i++)
      for (let j = i + 1; j < count; j++) {
        if (!(a[i][i] > 0)) return null;
        const f = a[j][i] / a[i][i];
        if (!f) continue;
        for (let k = i + 1; k <= count; k++) a[j][k] -= f * a[i][k];
      }
    values = Array(count);
    for (let i = count - 1; i >= 0; i--) {
      let t = a[i][count];
      for (let j = i + 1; j < count; j++) t -= a[i][j] * values[j];
      if (!(a[i][i] > 0)) return null;
      values[i] = t / a[i][i];
      if (!Number.isFinite(values[i])) return null;
    }
    const next = orderOf(values);
    if (next.every((v, i) => v === order[i])) break;
    order = next;
  }
  const orderFinal = orderOf(values);
  const residual = caps.map((row, i) => {
    const m = allocatedMass(orderFinal, row, groups, limits?.[i]);
    return values[i] - rho[i] * m.reduce((sum, x, j) => sum + x * values[j], 0);
  });
  return { values, residual, iterations: iterations + 1 };
}
export function geometricCeiling(owners, source, reflectance, capacity, coarse, ownerCaps) {
  const groups = ownerCaps && owners.map((i) => i >> 1),
    limits = groups?.map((i) => ownerCaps[i]);
  const count = owners.length,
    rho = owners.map(reflectance),
    base = owners.map(source);
  if (!count || base.some((x) => !Number.isFinite(x))) return coarse;
  const caps = owners.map((i) => Float64Array.from(owners, (j) => capacity[i][j]));
  const gain = Math.max(...rho);
  let weight = owners.map(() => 1),
    drift = 1 - gain;
  if (gain >= 1) {
    const w = solveExtremum(caps, rho, weight, weight, groups, limits);
    if (!w || w.values.some((x) => x < 1 - 1e-12)) return coarse;
    weight = w.values;
    drift = Math.min(...w.residual) - 64 * count * Number.EPSILON * Math.max(...weight);
    if (!(drift > 0)) return coarse;
  }
  const seed = Number.isFinite(coarse.global) ? owners.map((i) => coarse.outgoing.get(i)) : base;
  const solved = solveExtremum(caps, rho, base, seed, groups, limits);
  if (!solved) return coarse;
  const values = solved.values,
    defect = Math.max(0, ...base.map((b, i) => b - solved.residual[i]));
  const scale = Math.max(...values.map(Math.abs));
  const guard = (defect + 64 * count * Number.EPSILON * scale) / drift;
  const outgoing = new Map(
    owners.map((id, i) => [id, Math.min(coarse.outgoing.get(id), values[i] + guard * weight[i])]),
  );
  const ranked = owners.toSorted((a, b) => outgoing.get(b) - outgoing.get(a));
  const incoming = new Map(
    owners.map((id) => [
      id,
      Math.min(
        coarse.incoming.get(id),
        incidentCeiling(ranked, capacity[id], outgoing) * (1 + 64 * count * Number.EPSILON),
      ),
    ]),
  );
  return {
    outgoing,
    incoming,
    global: Math.max(0, ...outgoing.values()),
    policies: solved.iterations,
    leakage: gain >= 1 ? drift : null,
  };
}

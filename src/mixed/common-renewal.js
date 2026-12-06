// Continuous return on a disjoint union of material sides. F is one
// prepared first illumination on each side. Reverse all of them onto
// their shared source sheet. At a second departure the incoming density
// is their SUM restricted to the actual opening of that departure.
// No assumption that two launch windows coincide or even intersect.
import { sideRate } from './side-return.js';

import { interval as I, add, mul, div } from '../elementary-interval.js';
import { dominance, mergeLandings, transportLanding } from './spatial-landing.js';
const rgb = [0, 1, 2];
const score = ({ reverse: r, g }) => {
  const area = g.uv.reduce((a, j) => a * (r.box[j][1] - r.box[j][0]), 1);
  const h = r.height,
    p = r.box[h.axis],
    height = h.sign * ((p[0] + p[1]) / 2 - h.plane[0]);
  const q = r.box.reduce((v, t, j) => v + Math.max(...t.map((x) => (x - r.center[j][0]) ** 2)), r.v[1]);
  return (area * height * Math.max(...r.power)) / (q * q);
};
function repeated(law, rates) {
  return {
    ...law,
    power: law.power.map((x, c) => (x ? Math.max(0, div(I(x), add(I(1), I(-rates[c])))[0]) : 0)),
  };
}
export function commonRenewal(candidates, sigma, work) {
  const t = performance.now();
  const bySource = new Map(),
    results = [];
  for (const row of candidates) {
    let owners = bySource.get(row.from);
    if (!owners) bySource.set(row.from, (owners = new Map()));
    // Overlapping proofs of the same histories cannot add. Ranking only
    // chooses a lower witness. It never establishes visibility or power.
    const old = owners.get(row.to);
    if (!old || score(row) > score(old)) owners.set(row.to, row);
  }
  work.candidates = candidates.length;
  work.products = work.cross = work.empty = work.endpoints = work.retained = 0;
  work.families = [];
  for (const [source, owners] of bySource) {
    if (owners.size < 2) continue;
    const rows = [...owners.values()];
    const rates = [1, 1, 1];
    const next = [];
    for (const j of rows) {
      const terms = [j.echo];
      for (const i of rows)
        if (i !== j) {
          work.products++;
          const law = transportLanding(i.reverse, j.g, j.window, j.to.color, sigma, work);
          if (law) {
            terms.push(law);
            work.cross++;
          } else work.empty++;
        }
      const G = mergeLandings(terms, j.first.box, j.first.height);
      if (!G) break;
      // K F >= G >= r F simultaneously on every receiving side.
      // A single r applies through every subsequent choice of owner.
      const d = dominance(j.first, G) ?? 0;
      for (const c of rgb)
        if (j.first.power[c] > 0)
          rates[c] = Math.min(rates[c], Math.max(0, div(mul(I(d), I(G.power[c])), I(j.first.power[c]))[0]));
      next.push(G);
    }
    if (next.length !== rows.length) continue;
    for (const c of rgb) if (!(rates[c] < 1)) rates[c] = 0;
    work.families.push({ source: source.id, owners: rows.map((j) => j.to.id), rates });
    for (const [k, j] of rows.entries()) {
      // The sum of positive powers of K dominates G/(1-r). The
      // intervening departures dominate reverse(F)/(1-r).
      results.push({
        rates,
        from: source,
        to: j.to,
        normal: j.g.b,
        first: j.first,
        odd: repeated(next[k], rates),
        even: repeated(j.reverse, rates),
      });
      work.retained += 2;
    }
  }
  work.ms = performance.now() - t;
  return results;
}

// After any of the collectively admitted returns a ray can leave for
// a different matte without revisiting the original donor. Keep the
// last owner, so this competes only with other proofs through that owner.
// Skip an opening only if an earlier proof already covers its target.
// This rank changes the lower proof only. No radiance is sampled.
export function crossingReturns(rows, next, sigma, work, sides) {
  const start = performance.now(),
    out = [];
  Object.assign(work, { pairs: 0, admitted: 0, windows: 0, overlaps: 0, endpoints: 0, geometryMs: 0 });
  if (!next) return out;
  work.ports = next.work;
  for (const a of rows)
    for (const to of sides) {
      if (to.id === a.from.id || a.to.id === to.id) continue;
      work.pairs++;
      const t = performance.now(),
        link = next(a.to, to.id, to.side);
      work.geometryMs += performance.now() - t;
      if (!link) continue;
      const { g, support } = link;
      const options = [];
      for (const w of support.open) {
        work.windows++;
        const x = w.source.map(
          ([l, h], j) => Math.min(h, a.first.box[j][1]) - Math.max(l, a.first.box[j][0]),
        );
        if (g.uv.some((j) => !(x[j] > 0))) continue;
        work.overlaps++;
        const score = rgb.reduce(
          (s, j) => s * (j === g.a ? 1 : x[j]) * (j === g.b ? 1 : w.target[j][1] - w.target[j][0]),
          1,
        );
        options.push({ w, score });
      }
      const kept = [];
      for (const { w: chosen } of options.sort((a, b) => b.score - a.score)) {
        if (
          kept.some((box) => box.every(([l, h], j) => l <= chosen.target[j][0] && h >= chosen.target[j][1]))
        )
          continue;
        const law = transportLanding(a.first, g, chosen, to.color, sigma, work);
        if (!law) continue;
        kept.push(chosen.target);
        work.admitted++;
        out.push({ source: a.from, from: a.to, to, law, alternating: a.rates });
      }
    }
  work.covered = 0;
  work.side = [];
  for (const source of new Set(rows.map((r) => r.from))) {
    const family = out.filter((r) => r.source === source);
    const local = rows
      .filter((r) => r.from === source)
      .map((r) => ({
        id: r.to.id,
        rates: sideRate(
          r.first,
          family.filter((x) => x.to === r.to),
          r.normal,
          work,
        ),
      }));
    const rates = rgb.map((c) => Math.min(...local.map((r) => r.rates[c]))).map((r) => (r < 1 ? r : 0));
    work.side.push({ source: source.id, local, rates });
    for (const r of family) {
      // From these sides one next move either goes directly to another
      // family member or goes via the original donor. These alternatives
      // are uniquely parsed by the intervening material. Positivity gives
      // (D+R)^n F >= (d+r)^n F for every n, including arbitrary switches.
      const joint = rates.map((d, c) => Math.max(0, add(I(d), I(r.alternating[c]))[0]));
      if (rates.some(Boolean) && joint.every((v) => v < 1)) r.mixed = repeated(r.law, joint);
      r.law = repeated(r.law, r.alternating);
    }
  }
  work.ms = performance.now() - start;
  return out;
}

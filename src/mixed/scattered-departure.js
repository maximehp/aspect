// A directly illuminated side, one or more air collisions, then a matte
// landing and a clear departure. The histories are disjoint by penultimate
// side, first side and collision class. Different clear products for one
// departure can overlap. Select a single product before charging anything.
import { interval as I, add } from '../elementary-interval.js';
import { mergeLandings, readCommon } from './spatial-landing.js';
const axes = [0, 1, 2];
const clip = (a, b) => a.map(([l, h], j) => [Math.max(l, b[j][0]), Math.min(h, b[j][1])]);
const area = (box, k) => box.reduce((s, [l, h], j) => (j === k ? s : s * Math.max(0, h - l)), 1);
// Use one proof over the entire launch per collision class. Keep the
// original choice wherever it already contributes.
function openingLaw(group, source, axis, work) {
  for (const law of group) {
    work.supportTests++;
    if (area(clip(law.box, source), axis) > 0) return law;
    work.supportMisses++;
  }
}
export function scatteredDepartures(openings, sigma) {
  const work = {
    products: 0,
    supportTests: 0,
    supportMisses: 0,
    intersections: 0,
    selected: 0,
    airMoments: 0,
    inputs: 0,
    outputs: 0,
  };
  const chosen = new Map(),
    all = new Map();
  openings?.forEachOpening((from, to, source, target) => {
    work.products++;
    if (!all.has(from)) all.set(from, new Map());
    const links = all.get(from);
    if (!links.has(to)) links.set(to, []);
    links.get(to).push({ source, target });
    for (const [i, { t }] of from.lamps.entries()) {
      if (!t.airLandings.length) continue;
      const dest = to.lamps[i].t;
      const k = t.d.axis,
        j = dest.d.axis;
      // Ranking does not enter an optical bound. Prefer broad common support.
      let score = 0;
      for (const arrival of t.airLandings) {
        const law =
          openingLaw(arrival.groups[0], source, k, work) ?? openingLaw(arrival.groups[1], source, k, work);
        if (!law) continue;
        work.intersections++;
        score += area(clip(law.box, source), k);
      }
      score *= area(target, j);
      if (!(score > 0)) continue;
      if (!chosen.has(dest)) chosen.set(dest, new Map());
      const choices = chosen.get(dest);
      if (!(choices.get(from)?.score >= score)) choices.set(from, { t, source, target, score });
    }
  });
  for (const [dest, choices] of chosen) {
    dest.departures = [];
    for (const [from, { t, source }] of choices) {
      // One launch is valid across every opening containing it. The
      // enclosing box prices Beer only. Gaps stay outside support.
      const windows = all
        .get(from)
        .get(dest.s)
        .filter((e) =>
          source.every(([l, h], j) => j === t.d.axis || (e.source[j][0] <= l && h <= e.source[j][1])),
        )
        .map((e) => e.target);
      const target = axes.map((j) =>
        windows.reduce(([l, h], w) => [Math.min(l, w[j][0]), Math.max(h, w[j][1])], [Infinity, -Infinity]),
      );
      work.selected++;
      const g = {
        a: t.d.axis,
        b: dest.d.axis,
        donorSign: t.d.sign,
        sign: dest.d.sign,
        plane: t.d.box[t.d.axis],
        targetBox: dest.d.box,
      };
      const height = { axis: g.a, sign: g.donorSign, plane: g.plane };
      const rows = [];
      for (const arrival of t.airLandings)
        for (const group of arrival.groups) {
          const law = openingLaw(group, source, g.a, work);
          if (!law) continue;
          const part = clip(law.box, source);
          if (!area(part, g.a)) continue;
          const sent = law.send(part, g, target, dest.s.color, sigma, work);
          if (sent?.power.some(Boolean)) rows.push(sent);
        }
      work.inputs += rows.length;
      const law = mergeLandings(rows, target, height);
      if (law) {
        law.windows = windows;
        dest.departures.push({ from, source, law });
        work.outputs++;
        work.windows = (work.windows ?? 0) + windows.length;
      }
    }
  }
  return work;
}
export function departedAt(t, cell) {
  const sum = [0, 0, 0];
  if (!t.departures) return sum;
  const site = cell.slice();
  site[t.d.axis] = t.d.box[t.d.axis];
  for (const { law } of t.departures) {
    const value = readCommon(law, site);
    for (const c of axes) if (value[c]) sum[c] = Math.max(0, add(I(sum[c]), I(value[c]))[0]);
  }
  return sum;
}

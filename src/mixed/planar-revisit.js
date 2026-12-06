// Every visit consumes power. A flat side cannot see itself in free flight.
// A return without another external angular reset must enter and leave the
// redirector family. The two terminal legs belong to one path.
import { interval as I, add, mul, div, pi, beerEnclosure } from '../elementary-interval.js';
import { finitePupilMeasure } from './finite-pupil-measure.js';
import { residualFlight } from './terminal-aperture.js';
import { plateMass } from './redistribution-pupil.js';
const axes = [0, 1, 2],
  one = I(1);
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const cap = (x) => Math.min(1, Math.max(0, x));
const neg = (x) => [-x[1], -x[0]];

// A unit source and a first return compete on the same reverse launch.
// For source probability p and return operator K, K1+(1-loss)p <=
// 1-cycleLoss. Multiply the settled equation by 1/(1-(1-loss)u).
// Reciprocity makes the integrated difference term nonnegative. Jensen
// then prices any finite part of the face from its first-arrival budget.
export function reciprocalMean(area, rho, price, loss, power) {
  if (!rho || !power) return 0;
  if (!(area > 0 && price.den > 0 && Number.isFinite(power))) return rho;
  const supply = mul(I(rho), I(power));
  const cost = mul(mul(pi, I(area)), I(price.den));
  const den = add(cost, mul(sub(one, I(loss)), supply));
  return den[0] > 0 ? Math.min(rho, div(supply, den)[1]) : rho;
}
export function recurrencePrice(rho, loss, unreset) {
  // Outside the unreset fraction a visit to any other matte or an air
  // collision kills at least loss. Escape or prior extinction kills more.
  const cycleLoss = mul(I(loss), sub(one, I(unreset)));
  const denominator = add(sub(one, I(rho)), mul(I(rho), cycleLoss));
  if (!(denominator[0] > 0)) return { den: 0, share: 1 };
  return { den: denominator[0], share: cap(div(sub(one, I(rho)), denominator)[1]) };
}
export function planarRevisits(donors, planes, bodies, medium, ballPupil) {
  const flight = residualFlight(medium);
  const sigma = axes.map((c) => add(I(medium.absorption[c]), I(medium.scattering[c])));
  const loss = axes.map((c) =>
    Math.max(
      0,
      Math.min(
        sigma[c][1] > 0 ? div(I(medium.absorption[c]), sigma[c])[0] : 1,
        ...donors.map((d) => sub(one, I(d.rho[c]))[0]),
      ),
    ),
  );
  const redirects = [
    ...bodies,
    ...planes.map((p) => ({
      ...p,
      box: p.g.box,
      // A projected hemisphere is at most four times the isotropic mass.
      angular: p.plate ? cap(mul(I(4), I(plateMass(p.ior)))[1]) : 1,
    })),
  ];
  return donors.flatMap((d) => {
    if (!d.g || d.glossy) return [];
    const legs = redirects.map((r) => ({ r, distance: flight(d.box, r.box).distance }));
    const nearest = Math.min(Infinity, ...legs.map((l) => l.distance));
    const sides = [d.g.unit, d.g.unit.map(neg)].map((n) => {
      const limits = legs.map(({ r, distance }) => {
        const p = r.g ? Math.min(r.angular, finitePupilMeasure(r.g, d.box, n)) : ballPupil(r, d.box, n);
        const length = add(I(distance), I(nearest));
        const survival = sigma.map((s) => cap(beerEnclosure(Math.max(0, mul(s, length)[0]))[1]));
        return { id: r.i, p, distance, survival };
      });
      // These are competing first redirects. Where their pupils overlap
      // allocate the available unit measure to the largest survival first.
      const probability = axes.map((c) => {
        let left = 1,
          sum = I(0);
        for (const l of limits.slice().sort((a, b) => b.survival[c] - a.survival[c])) {
          const take = Math.min(left, l.p);
          sum = add(sum, mul(I(take), I(l.survival[c])));
          if (take === left) break;
          left = cap(sub(I(left), I(take))[1]);
        }
        return cap(sum[1]);
      });
      return { limits, probability };
    });
    const prices = axes.map((c) =>
      recurrencePrice(d.rho[c], loss[c], Math.max(...sides.map((s) => s.probability[c]))),
    );
    return [{ id: d.i, loss, sides, prices }];
  });
}
// Dual price for an arbitrary nonnegative spatial reward. A unit of
// available power can lose at most u_i on owner i. For any threshold L
// pay L on all wall absorption, then pay excess only on the allowed shares.
// Choose a threshold by rank. The proof does not depend on rounding the rank.
export function cappedRates(rates, c) {
  const rows = [];
  for (const [d, v] of rates) if (v[c]) rows.push({ rate: v[c], share: d.revisit?.[c].share ?? 1 });
  rows.sort((a, b) => b.rate - a.rate);
  let mass = 0,
    L = 0;
  for (const r of rows) {
    mass += r.share;
    if (mass >= 1) {
      L = r.rate;
      break;
    }
  }
  let extra = I(0);
  for (const r of rows) {
    if (r.rate <= L) break;
    extra = add(extra, mul(I(r.share), sub(I(r.rate), I(L))));
  }
  return { L, extra: Math.max(0, extra[1]), peak: rows[0]?.rate ?? 0 };
}

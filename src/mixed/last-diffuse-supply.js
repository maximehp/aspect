// First encounter with either dielectric after a final interior Lambertian
// reflection. The earlier history may have visited the exterior many times.
import { interval as I, add, mul, div, sqrt } from '../elementary-interval.js';
import { hiddenMatteUpper } from './first-contact-footprint.js';
import { radialCaptureBudget } from './radial-capture-budget.js';
import { relayFlightMoments } from './relay-flight-moments.js';
import { illuminatedDonationRegion } from './collective-matte-donation.js';
const axes = [0, 1, 2],
  one = I(1),
  zero = I(0);
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const plus = (x, y, e) => (x && y ? Math.max(0, add(I(x), I(y))[e]) : x || y);
const times = (x, y, e) => (x && y ? Math.max(0, mul(I(x), I(y))[e]) : 0);
function spherePupil(sheet, C, R) {
  const delta = C.map((q, j) => sub(q, sheet.sheet.box[j]));
  const D2 = delta.reduce((v, q) => {
    const d = I(Math.max(0, q[0], -q[1]));
    return add(v, mul(d, d));
  }, zero);
  const H = sheet.n.reduce((v, n, j) => add(v, mul(n, sub(C[j], sheet.sheet.origin[j]))), zero);
  if (H[1] <= -R[1]) return 0;
  if (D2[0] <= mul(R, R)[1]) return 1;
  const sine2 = Math.min(1, div(mul(R, R), I(D2[0]))[1]);
  // Among all spherical caps of this radius the normal-centred cap has
  // greatest projected measure. If the donor horizon leaves it intact,
  // the oriented pupil is exactly R² H / D³.
  if (H[0] < R[1]) return sine2;
  return Math.min(sine2, mul(I(sine2), div(I(H[1]), sqrt(I(D2[0]))))[1]);
}
export function lastDiffuseSupply(weights, ingress, sigma, jointFlights, boundaries, footprints) {
  function side(s) {
    const lit = [],
      peak = [0, 0, 0],
      lamps = [];
    for (const [i, { t, into, peak: room }] of s.lamps.entries()) {
      const W = weights[i];
      if (!W.some(Boolean)) continue;
      // Both common values bound a unit emitter at a redistributing
      // event. A common supersolution across the exterior and interior
      // admits arbitrary crossings of the boundary between them.
      for (const c of axes) {
        const M = ingress.perLamp[i].firstScatter?.coupledCommon[c] ?? Math.max(ingress.perLamp[i].common[c], room[c].previousCommon);
        const q = t.mirrorPupil;
        const upper = Math.min(1, add(I(q), mul(sub(one, I(q)), I(M)))[1]);
        peak[c] = plus(peak[c], times(W[c], times(s.color[c], upper, 1), 1), 1);
      }
      const patch = illuminatedDonationRegion(t);
      if (patch)
        lit.push({ box: patch.box, axis: t.d.axis, light: patch.unit.map((x, c) => times(x, W[c], 0)) });
      lamps.push({ t, into, W });
    }
    const field=boundaries&&boundaries.get(s);
    const normal=field&&s.unit.map(q=>q[0]);
    if(field){
      const bound=field(s.geom.box,normal).later[1];
      for(const c of axes)peak[c]=Math.min(peak[c],bound[c]);
    }
    const screens=(footprints?.get(s)??[]).map(f=>({...f,mean:hiddenMatteUpper(s,f.whole,weights,ingress,sigma)}));
    function limited(hi,cell){
      for(const screen of screens){
        const stop=screen.at(cell);
        if(stop){const upper=hiddenMatteUpper(s,stop,weights,ingress,sigma);hi=hi.map((v,c)=>Math.min(v,upper[c]));}
      }
      return hi;
    }
    function supply(cell) {
      if(field){
        const range=field(cell,normal).later;
        return [range[0],limited(range[1].map((v,c)=>Math.min(v,peak[c])),cell)];
      }
      const lo = [0, 0, 0];
      for (const { t, into, W } of lamps) {
        if (!s.within || t.d?.sealed?.contains(cell)) continue;
        const L = t.collective?.at(t, cell) ?? [0, 0, 0];
        const donation = t.firstDonation(cell);
        for (const c of axes) L[c] = plus(L[c], donation[c], 0);
        for (const c of axes) lo[c] = plus(lo[c], times(L[c], W[c], 0), 0);
      }
      return [lo, limited(peak,cell)];
    }
    return { lit, peak, supply, screens, relay: jointFlights ? relayFlightMoments(s, lamps, sigma) : undefined };
  }
  const entry=ingress.afterPrimaryAbsorption??ingress.upper;
  function sphereBudget(sides, C, R) {
    const hazard = [0, 0, 0];
    for (const s of sides) {
      const q = spherePupil(s, C, R);
      if (!q) continue;
      for (const c of axes) {
        const gain = mul(I(s.color[c]), I(q)),
          loss = sub(one, I(s.color[c]));
        const share = gain[1] > 0 ? Math.min(1, div(gain, add(loss, gain))[1]) : 0;
        hazard[c] = Math.max(hazard[c], share);
      }
    }
    const radial=radialCaptureBudget(sides,C,R,entry);
    return {share:hazard,radial,upper:hazard.map((v,c)=>Math.min(radial.upper[c],times(v,entry[c],1)))};
  }
  return {side,sphereBudget,captureBudget:(sides,C,R)=>radialCaptureBudget(sides,C,R,entry,false)};
}

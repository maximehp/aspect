// First contact with the finite exterior diffusers before ever entering a
// convex room. The facade and its aperture form a physical separating plane.
import { interval as I, add, mul, div, pi } from '../elementary-interval.js';
import { finiteIncidentFlux } from './exterior-rounded-supply.js';
import { subQ } from '../authored-scalar.js';
import { facadeComplement, returningFacade } from './facade-half-plane.js';
import { finitePupilMeasure } from './finite-pupil-measure.js';
const axes = [0, 1, 2],
  one = I(1);
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const plus = (a, b) => (a && b ? add(I(a), I(b))[1] : a || b);
const times = (a, b) => (a && b ? mul(I(a), I(b))[1] : 0);
export function exteriorFirstScatter({ ext, exterior, gate, axis, side, shell, hull, normal }) {
  if (!exterior?.bodies.length || ext.some((r) => r.facing && !(r.rounded >= 0))) return;
  const front = exterior.bodies;
  if (front.some((b) => mul(I(side), sub(b.box[axis], gate.origin[axis]))[0] <= 0)) return;
  const facade = ext.filter(
    (r) => r.sheetArea && r.sheet.range[axis].every((x) => subQ(x, gate.chart.center[axis]).n === 0n),
  );
  if (facade.some((r) => r.weight !== 1)) return;
  const transverse = axes.filter((j) => j !== axis);
  // Any ray bypassing the closed face intersects its plane in the
  // transverse hull of physical endpoints. Charge all light in the
  // excess ring, including sub-ulp protrusions of authored geometry.
  const outside = transverse.map((j) =>
    add(
      I(Math.max(0, sub(I(shell[j][0]), I(hull[j][0]))[1])),
      I(Math.max(0, sub(I(hull[j][1]), I(shell[j][1]))[1])),
    ),
  );
  const width = transverse.map((j) => sub(I(hull[j][1]), I(hull[j][0])));
  const rim = add(mul(outside[0], width[1]), mul(outside[1], width[0]))[1];
  const outsideOpening = facade.every((r) =>
    transverse.some(
      (j) =>
        subQ(r.sheet.range[j][0], gate.range[j][1]).n >= 0n ||
        subQ(gate.range[j][0], r.sheet.range[j][1]).n >= 0n,
    ),
  );
  const faces = front.map(() => []);
  const facadePupil = front.map((b, i) =>
    outsideOpening
      ? facadeComplement(b, gate, axis, -side, faces[i])
      : mul(mul(I(0.5), pi), b.measure.area)[1],
  );
  const rimPupil = front.map((b) => {
    const gap = mul(I(side), sub(b.box[axis], gate.origin[axis]));
    return Math.min(1, div(I(rim), mul(pi, mul(gap, gap)))[1]);
  });
  return function bound(source, index, common, image, reflection, interior, reflectedBudget) {
    if (mul(I(side), sub(source.box[axis], gate.origin[axis]))[0] <= 0) return;
    const terms = exterior.sources[index].terms;
    const facadeDrive = axes.map((c) =>
      Math.max(0, ...facade.map((s) => times(s.albedo[c], finitePupilMeasure(source, s.box, normal)))),
    );
    const reflectedFlux = front.map((b) =>
      finiteIncidentFlux(
        b,
        image,
        normal.map((q) => [-q[1], -q[0]]),
      ),
    );
    // Stop a backward history at its preceding interior or exterior
    // redistribution. If the two stopping values are bounded by M, the
    // unit-lamp reward is at most q+(1-q)M by passive transport.
    const sourceRewards = front.map(() => []);
    const coupledCommon = axes.map((c) => {
      const generic = Math.max(common[c], interior[c]);
      const roots = front.map((b, i) => {
        const reflected = Math.min(terms[i].reflected, times(reflection, reflectedFlux[i].direct));
        const q = Math.min(
          1,
          plus(plus(terms[i].primary.direct, reflected), plus(facadeDrive[c], times(rimPupil[i], generic))),
        );
        sourceRewards[i][c] = q;
        const rho = b.color[c],
          gain = times(rho, q);
        if (!gain) return 0;
        return Math.min(1, div(I(gain), add(sub(one, I(rho)), I(gain)))[1]);
      });
      return Math.min(generic, Math.max(interior[c], ...roots));
    });
    const exteriorPeak = axes.map((c) =>
      Math.max(
        ...front.map((b, i) => {
          const q = sourceRewards[i][c];
          return Math.min(
            coupledCommon[c],
            times(b.color[c], add(I(q), mul(sub(one, I(q)), I(coupledCommon[c])))[1]),
          );
        }),
      ),
    );
    const parts = [];
    const through = axes.map((c) => {
      const rhoMax = Math.max(...front.map((b) => b.color[c]));
      let energy = times(rhoMax, times(pi[1], times(rim, common[c])));
      const sums = { direct: 0, reflected: 0, facade: 0, priorFacade: 0 };
      const rimEnergy = energy;
      for (const [i, b] of front.entries()) {
        const t = terms[i],
          full = times(pi[1], b.measure.area[1]);
        // Direct incident power and its portion immediately directed
        // inward have shared surface-normal covariance. An outward
        // departure can enter only after another exterior redistribution.
        const charged = plus(
          times(rhoMax, t.primary.incident),
          times(sub(one, I(rhoMax))[1], t.primary.toward),
        );
        const im = reflectedFlux[i];
        const virtual = plus(times(rhoMax, im.incident), times(sub(one, I(rhoMax))[1], im.toward));
        const reflected = Math.min(times(full, t.reflected), times(reflection, virtual));
        sums.priorFacade = plus(sums.priorFacade, times(b.color[c], times(facadePupil[i], facadeDrive[c])));
        const facadeSupply = times(returningFacade(faces[i], rhoMax, facadePupil[i]), facadeDrive[c]);
        for (const [key, value] of Object.entries({ direct: charged, reflected, facade: facadeSupply }))
          sums[key] = plus(sums[key], times(b.color[c], value));
        energy = plus(energy, times(b.color[c], plus(charged, plus(reflected, facadeSupply))));
      }
      // Pane reflection must reach an outer body before entering. The
      // entire reflected bundle pays this albedo once, across all owners.
      sums.sharedReflection = Math.min(sums.reflected, times(rhoMax, reflectedBudget?.[c] ?? Infinity));
      energy = Math.min(energy, plus(rimEnergy, plus(sums.direct, plus(sums.sharedReflection, sums.facade))));
      parts.push(sums);
      return energy;
    });
    return {
      power: through,
      coupledCommon,
      exteriorPeak,
      parts,
      facadeDrive,
      facadePupil,
      bypassArea: rim,
      bodies: front.length,
      facade: facade.length,
    };
  };
}

// A specular interface either preserves a tangent component or reverses
// its normal component. A common absolute component therefore constrains
// all boundary returns up to the first volume redistribution.
import { crossQ, dotQ } from '../authored-scalar.js';
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
const one = I(1),
  zero = I(0),
  axes = [0, 1, 2];
const neg = (a) => [-a[1], -a[0]],
  sub = (a, b) => add(a, neg(b));
const dot = (a, b) => a.reduce((s, v, j) => add(s, mul(v, b[j])), zero);
const abs = (a) => [Math.max(0, a[0], -a[1]), Math.max(-a[0], a[1])];
const unit = (a) => [Math.max(0, Math.min(1, a[0])), Math.max(0, Math.min(1, a[1]))];
const sameLine = (a, b) => crossQ(a, b).every((q) => !q.n);
const overlaps = (a, b) => a[0] <= b[1] && b[0] <= a[1];
const times = (a, b) => (a && b ? mul(I(a), I(b))[1] : 0);
const plus = (a, b) => (a && b ? add(I(a), I(b))[1] : a || b);
export function conservedAxes(faces) {
  const invariants = [];
  for (const f of faces) {
    if (invariants.some((a) => sameLine(a.raw, f.raw))) continue;
    if (faces.every((g) => !dotQ(f.raw, g.raw).n || sameLine(f.raw, g.raw))) invariants.push(f);
  }
  return invariants;
}
function angularMeasure(bands) {
  const width = bands.map((q) => Math.max(0, sub(I(q[1]), I(q[0]))[1]));
  let measure = Math.min(1, ...width);
  for (const [i, a] of bands.entries())
    for (let j = 0; j < i; j++) {
      // The absolute components along two orthogonal axes have density
      // 2/(pi sqrt(1-u²-v²)) on the positive unit quarter-disc.
      const x = I(a[1]),
        y = I(bands[j][1]);
      const z = sub(one, add(mul(x, x), mul(y, y)));
      if (z[0] > 0)
        measure = Math.min(measure, div(mul(I(2), mul(I(width[i]), I(width[j]))), mul(pi, sqrt(z)))[1]);
    }
  return measure;
}
// Relative to an interior centre, (x-C)·w increases by flight length
// and drops by 2 h_f |n_f·w| at a specular encounter with face f.
// A nonorthogonal side and the next distinct transverse side have a
// joint incidence cost even arbitrarily close to their common vertex.
function exceptionalSide(faces, axis) {
  const lateral = faces.filter((f) => !sameLine(f.raw, axis.raw));
  for (const roof of lateral) {
    const others = lateral.filter((f) => f !== roof);
    if (!others.length || others.some((f) => sameLine(f.raw, roof.raw))) continue;
    if (!others.every((f) => others.every((g) => sameLine(f.raw, g.raw) || !dotQ(f.raw, g.raw).n))) continue;
    let toll = Infinity;
    for (const f of others) {
      const cos = unit(abs(dot(f.normal, roof.normal)));
      const sin = sqrt(sub(one, mul(cos, cos)));
      toll = Math.min(toll, mul(I(Math.min(f.centreDistance, roof.centreDistance)), sin)[0]);
    }
    if (toll > 0) return toll;
  }
}
export function prismAngularResponse(body, ior, components, cap, albedo, escape, sigma) {
  if (!components) return;
  const { faces } = body;
  const basis = conservedAxes(faces),
    eta = I(ior),
    eta2 = mul(eta, eta);
  const toll = basis.length === 1 && exceptionalSide(faces, basis[0]);
  function sourceBands(s) {
    const d = s.directions;
    if (!basis.length || !d) return { measure: 1 };
    const exterior = basis.map((e) => unit(abs(dot(e.normal, d))));
    const patterns = new Map();
    let directArea = 0;
    for (const f of faces)
      if (dot(f.normal, d)[1] > 0 && (!s.admitsFace || s.admitsFace(f))) {
        // Exterior-to-interior Snell maps an exterior solid angle to
        // mu_out/(eta² mu_in) times that angle; it preserves radiance/eta².
        const mu = unit(dot(f.normal, d));
        const ct = sqrt(sub(one, div(sub(one, mul(mu, mu)), eta2)));
        const jac = ct[0] > 0 ? Math.min(1, div(I(mu[1]), ct)[1]) : 1;
        directArea = plus(directArea, times(s.solidAngle ?? 1, div(I(jac), eta2)[1]));
        const end = basis.map((e) => sameLine(e.raw, f.raw)),
          key = end.join(',');
        if (patterns.has(key)) continue;
        const bands = exterior.map((v, i) =>
          end[i] ? unit(sqrt(sub(one, div(sub(one, mul(v, v)), eta2)))) : unit(div(v, eta)),
        );
        patterns.set(key, bands);
      }
    const patternsArray = [...patterns.values()];
    let measure = Math.min(
      1,
      patternsArray.reduce((s, b) => plus(s, angularMeasure(b)), 0),
    );
    if (basis.length === 1 && patternsArray.length === 2) {
      const intervals = patternsArray.map((b) => b[0]).sort((a, b) => a[0] - b[0]);
      if (overlaps(...intervals))
        measure = Math.min(measure, sub(I(Math.max(...intervals.map((q) => q[1]))), I(intervals[0][0]))[1]);
    }
    let weighted = axes.map(() => measure),
      lengthCost;
    if (basis.length === 3) weighted = weighted.map((x) => Math.min(x, times(8, directArea)));
    if (toll && patternsArray.length) {
      const end = Math.max(...patternsArray.map((b) => b[0][1]));
      const transverse = sqrt(sub(one, mul(I(end), I(end))));
      lengthCost = Math.max(0, mul(I(2 * toll), transverse)[0]);
      if (lengthCost > 0) {
        const onset = add(one, div(I(2 * body.radius), I(lengthCost)))[1];
        weighted = weighted.map((q, c) => {
          const tau = mul(sigma[c], I(lengthCost))[0];
          if (!(tau > 0) || !Number.isSafeInteger(Math.ceil(onset))) return q;
          const decay = sub(one, beerEnclosure(tau));
          if (decay[0] <= 0) return q;
          // For azimuth forms ±phi+2k theta+j*pi and either axial sign,
          // |k| requires at least |k| exceptional reflections. Sum both
          // exponentially attenuated tails exactly, including all windings.
          const multiplicity = add(I(2 * Math.ceil(onset) + 1), div(I(2), decay));
          return Math.min(q, times(times(8, directArea), multiplicity[1]));
        });
      }
    }
    return { measure, weighted, patterns: patternsArray, directArea, lengthCost };
  }
  const sources = components.map((s) => {
    const { measure, patterns, weighted, directArea, lengthCost } = sourceBands(s);
    const isotropic = s.peak.map((peak, c) => {
      if (!measure || !peak) return 0;
      const eff = weighted?.[c] ?? measure,
        q = I(eff),
        exit = I(Math.max(eff, escape[c]));
      const denominator = sub(one, mul(albedo[c], sub(one, exit)));
      return denominator[0] > 0 ? Math.min(peak, div(mul(I(peak), q), denominator)[1]) : peak;
    });
    return { ...s, measure, weighted, directArea, lengthCost, patterns, isotropic };
  });
  const collision = axes.map((c) =>
    Math.min(
      cap[c],
      sources.reduce((s, l) => plus(s, times(albedo[c][1], l.isotropic[c])), 0),
    ),
  );
  function budgets(inward) {
    const coord = basis.map((e) => unit(abs(dot(e.normal, inward))));
    const ballistic = [0, 0, 0],
      continuation = [0, 0, 0];
    for (const l of sources) {
      const eligible = !l.patterns || l.patterns.some((b) => b.every((v, i) => overlaps(v, coord[i])));
      for (const c of axes) {
        // Distinct direct emitter endpoints are exclusive. Adding bounds
        // here also handles the diffuse input without assuming exclusivity.
        if (eligible) ballistic[c] = plus(ballistic[c], l.peak[c]);
        continuation[c] = plus(continuation[c], eligible ? l.peak[c] : times(albedo[c][1], l.isotropic[c]));
      }
    }
    return {
      ballistic: ballistic.map((v, c) => Math.min(cap[c], v)),
      continuation: continuation.map((v, c) => Math.min(cap[c], v)),
    };
  }
  function external(d) {
    return axes.map((c) =>
      Math.min(
        cap[c],
        sources.reduce((s, l) => {
          return !l.directions || l.directions.every((v, i) => overlaps(v, d[i])) ? plus(s, l.peak[c]) : s;
        }, 0),
      ),
    );
  }
  function projected(pupil, mu) {
    // At a transmitting plane T_p dOmega_out/dOmega_in <= 4 eta³
    // even at grazing emergence. The ordinary Snell Jacobian is sharper
    // at finite receiver height. A plane mirror preserves solid angle.
    const grazing = mul(I(4), mul(eta2, eta))[1];
    const J = mu > 0 ? Math.min(grazing, div(eta2, I(mu))[1]) : grazing;
    return axes.map((c) =>
      Math.min(
        times(pupil, cap[c]),
        sources.reduce((total, l) => {
          if (!l.directions) return plus(total, times(pupil, l.peak[c]));
          const mirror = Math.min(pupil, times(4, l.solidAngle ?? 1));
          const transmit = Math.min(pupil, times(4 * J, l.weighted?.[c] ?? l.measure));
          const mixed = times(pupil, times(albedo[c][1], l.isotropic[c]));
          return plus(
            total,
            Math.min(times(pupil, l.peak[c]), plus(mixed, times(l.peak[c], plus(mirror, transmit)))),
          );
        }, 0),
      ),
    );
  }
  return { basis: basis.map((f) => f.normal), sources, collision, budgets, external, projected };
}

// Uniform isotropic emission in a physical ball of homogeneous air, stopped
// on first exit. Radiance below is per unit total power born in the volume.
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
const zero = I(0),
  one = I(1);
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const sq = (v) => {
  const a = [Math.max(0, v[0], -v[1]), Math.max(-v[0], v[1])];
  return mul(a, a);
};
const norm2 = (v) => v.reduce((s, x) => add(s, sq(x)), zero);
const dot = (a, b) => a.reduce((s, x, i) => add(s, mul(x, b[i])), zero);
const clamp = (r) => [Math.max(0, r[0]), Math.min(1, r[1])];
const lastCosine = Math.max(0, sub(sqrt(I(2)), one)[0]);
const positive = (r) => [Math.max(0, r[0]), Math.max(0, r[1])];
const times = (a, b) => (a[1] && b[1] ? mul(a, b) : zero);
const transmission = (t) => [beerEnclosure(Math.max(0, t[1]))[0], beerEnclosure(Math.max(0, t[0]))[1]];
const best = (a, b) => [
  Math.max(a[0], Number.isFinite(b[0]) ? b[0] : a[0]),
  Math.min(a[1], Number.isFinite(b[1]) ? b[1] : a[1]),
];
const rgb = (v) => v?.length === 3 && v.every((x) => Number.isFinite(x) && x >= 0);
function flightIntegrals(ell, sigma, interior) {
  const z = times(sigma, ell),
    T = transmission(z);
  const basic = [times(ell, T)[0], ell[1]],
    cube = div(mul(sq(ell), ell), I(6));
  const wide = [times(cube, T)[0], cube[1]];
  const triangular = div(sq(ell), I(2));
  const taper = [times(triangular, T)[0], triangular[1]];
  if (!(sigma[0] > 0)) return { base: basic, curve: add(wide, times(interior, taper)) };
  const base = best(basic, div(sub(one, T), sigma));
  // Along the visible chord R²-|x|² = (ell-t)*(t+interior).
  const curve = div(add(sub(z, I(2)), mul(add(z, I(2)), T)), mul(sq(sigma), sigma));
  const linear = interior[1] > 0 ? best(taper, div(add(sub(z, one), T), sq(sigma))) : zero;
  return { base, curve: add(best(wide, curve), times(interior, linear)) };
}
export function emittingAirBall(center, radius, medium) {
  if (
    center?.length !== 3 ||
    !center.every(Number.isFinite) ||
    !Number.isFinite(radius) ||
    !(radius > 0) ||
    !rgb(medium?.scattering) ||
    !rgb(medium.absorption) ||
    (medium.phase ?? 'isotropic') !== 'isotropic' ||
    (medium.anisotropy ?? 0) !== 0
  )
    return;
  const c = center.slice(),
    r = I(radius),
    r2 = sq(r),
    diameter = mul(I(2), r),
    fourPi = mul(I(4), pi);
  const volume = div(mul(fourPi, mul(r2, r)), I(3)),
    normal = mul(volume, fourPi);
  if (!(normal[0] > 0 && Number.isFinite(normal[1]))) return;
  const channels = medium.scattering.map((s, i) => {
    const a = medium.absorption[i],
      sigma = s || a ? add(I(s), I(a)) : zero,
      albedo = s ? (a ? best([0, 1], div(I(s), sigma)) : one) : zero;
    const t = times(diameter, sigma);
    if (!t.every(Number.isFinite)) return;
    // For uniform births the first exit distance has mean 3R/4 and lies
    // in [0,2R]. Its density is 3(1-l²/(4R²))/(4R).
    const T = transmission(t),
      loss = positive(sub(one, T));
    const p0 = best(
      [transmission(times(I(0.375), t))[0], sub(one, times(I(0.375), loss))[1]],
      t[0] > 0 ? mul(div(I(3), t), sub(I(0.5), div(sub(one, mul(add(one, t), T)), sq(t)))) : [0, 1],
    );
    const pmin = t[0] > 0 ? best([0, 1], mul(I(0.5), sub(one, div(loss, t))))[0] : 0;
    const pmax = t[1] > 0 ? Math.min(1, sub(one, transmission(times(sigma, r)))[1]) : 0;
    const sourceGain = (p) => div(one, sub(one, times(albedo, I(p))));
    const gmin = Math.max(1, sourceGain(pmin)[0]),
      upper = sourceGain(pmax)[1];
    const moment = times(I(0.5), sq(I(s))),
      offset = add(one, times(I(s), r))[1];
    function returnExit(p, edge) {
      const den = sub(one, times(albedo, I(p)));
      return den[0] > 0 ? clamp(div(sub(one, I(p)), den))[edge] : edge;
    }
    const escape = [0, 1].map((edge) => {
      const x = clamp(p0)[edge],
        post = returnExit(edge ? pmin : pmax, edge);
      return clamp(add(I(x), times(sub(one, I(x)), times(albedo, I(post)))))[edge];
    });
    // In the conservative flight generator, |x|²+2x.u/s has constant
    // drift 2/s. The exit normal cosine lies in [0,1]. Independent true
    // absorption kills that same flight, giving a Jensen escape floor.
    const meanTravel = add(r, div(times(I(s), r2), I(5)));
    escape[0] = Math.max(escape[0], transmission(times(I(a), meanTravel))[0]);
    const maxRemaining = add(diameter, times(I(0.5 * s), r2));
    const meanChord = div(mul(I(4), r), I(3));
    if (a) {
      escape[0] = Math.max(escape[0], div(one, add(one, times(I(a), maxRemaining)))[0]);
      escape[1] = best(
        escape,
        div(sub(one, transmission(times(I(a), meanChord))), times(I(a), meanChord)),
      )[1];
    }
    return {
      sigma,
      s,
      a,
      maxRemaining,
      escape: a ? escape : one,
      gmin,
      gmax: Number.isFinite(upper) ? upper : Infinity,
      moment,
      offset,
    };
  });
  if (
    !channels.every(
      (v) => v && [...v.sigma, ...v.escape, v.gmin, v.offset, ...v.moment].every(Number.isFinite),
    )
  )
    return;
  function radiance(origin, direction) {
    if (
      ![origin, direction].every((v) => v?.length === 3 && v.every(Number.isFinite)) ||
      !direction.some(Boolean)
    )
      return;
    const scale = Math.max(...direction.map(Math.abs));
    const p = c.map((x, j) => sub(I(x), I(origin[j]))),
      d = direction.map((x) => add(I(x / scale), zero));
    const len = norm2(d),
      forward = div(dot(p, d), sqrt(len)),
      cross = d.map((_, i) => {
        const j = (i + 1) % 3,
          k = (i + 2) % 3;
        return sub(mul(p[j], d[k]), mul(p[k], d[j]));
      });
    const disc = sub(r2, div(norm2(cross), len));
    if (![...forward, ...disc].every(Number.isFinite)) return;
    const dark = () => [
      [0, 0, 0],
      [0, 0, 0],
    ];
    if (disc[1] <= 0) return dark();
    const half = sqrt(positive(disc)),
      offset = [Math.min(forward[0], half[0]), Math.min(forward[1], half[1])];
    const chord = positive(add(half, offset));
    if (!chord[1]) return dark();
    // An uncertain tangent may also miss completely.
    if (disc[0] <= 0) chord[0] = 0;
    const interior = forward[0] >= half[1] ? zero : positive(sub(half, offset));
    const gap = times(interior, chord);
    const rows = channels.map((v) => {
      const { base, curve } = flightIntegrals(chord, v.sigma, interior);
      let lo = times(I(v.gmin), base)[0];
      if (!v.a) lo = Math.max(lo, add(base, times(v.moment, curve))[0]);
      let hi = Math.min(
        Number.isFinite(v.gmax) ? times(I(v.gmax), base)[1] : Infinity,
        add(times(I(v.offset), base), times(v.moment, curve))[1],
      );
      // Reverse the observed direction. In a conservative sphere the
      // mean track length of this incident ray is R(mu_in+E[mu_out]).
      // An unscattered ray exits at the same cosine. After the last
      // isotropic scattering the conditional mean cosine is >=sqrt(2)-1.
      const mu = clamp(div(half, r)),
        p = transmission(times(I(v.s), chord)),
        changed = clamp(sub(one, p));
      const start = add(offset, times(I(0.5 * v.s), gap));
      const baseTime = add(start, times(r, times(mu, p)));
      const minTime = positive(add(baseTime, times(r, times(changed, I(lastCosine)))));
      const maxTime = positive(add(baseTime, times(r, changed)));
      const minLit = div(minTime, add(one, times(I(v.a), v.maxRemaining)))[0];
      lo = chord[0] > 0 ? Math.max(lo, minLit) : 0;
      const upperTime = v.a
        ? best(maxTime, div(sub(one, transmission(times(I(v.a), maxTime))), I(v.a)))[1]
        : maxTime[1];
      hi = Math.min(hi, upperTime);
      return positive(div([lo, hi], normal));
    });
    return [0, 1].map((e) => rows.map((x) => x[e]));
  }
  return {
    center: Object.freeze(c.slice()),
    radius,
    volume: Object.freeze(volume),
    escape: Object.freeze([0, 1].map((e) => Object.freeze(channels.map((x) => x.escape[e])))),
    radiance,
  };
}

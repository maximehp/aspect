// Adjoint first-extinction measure of an arbitrary depth interval. Reversal
// makes this the escape measure of the forward last-collision source. Depth
// is measured from the selected end as a fraction of the extrusion length.
import { dotQ, crossQ, subQ, exact } from '../authored-scalar.js';
import { guideRenewal } from './guide-renewal.js';
import { interval as I, add, mul, div, sqrt, beerEnclosure, pi } from '../elementary-interval.js';

const one = I(1),
  sub = (a, b) => add(a, [-b[1], -b[0]]);
const clip = (q) => [Math.max(0, Math.min(1, q[0])), Math.max(0, Math.min(1, q[1]))];
const square = (q) => {
  const a = [Math.max(0, q[0], -q[1]), Math.max(-q[0], q[1])];
  return clip(mul(a, a));
};
const boundBeer = (t) => [beerEnclosure(Math.max(0, t[1]))[0], beerEnclosure(Math.max(0, t[0]))[1]];
const fraction = (a, b) => square(div(sub(a, b), add(a, b)));

export function reciprocalDepth(body, material) {
  const eta = I(material.ior),
    eta2 = mul(eta, eta);
  const sigma = material.absorption.map((a, c) => add(I(a), I(material.scattering[c])));
  const construction = { planePairs: 0, axialProjections: 0 };
  const guides = body.faces.map((f) => {
    let highest = I(0),
      hazard = Infinity,
      parallel = true,
      wholeFace = true;
    for (const g of body.faces) {
      construction.planePairs++;
      const opposite = dotQ(f.raw, g.raw).n;
      if (!opposite || g === f) continue;
      const aligned = crossQ(f.raw, g.raw).every((q) => !q.n);
      if (aligned && opposite > 0n) {
        wholeFace = false;
        continue;
      }
      if (!aligned) parallel = false;
      for (const p of g.points) {
        construction.axialProjections++;
        const depth = div(
          I(
            dotQ(
              f.raw,
              f.origin.map((x, k) => subQ(x, p[k])),
            ),
          ),
          f.metric,
        );
        hazard = Math.min(hazard, depth[0]);
        highest = [Math.max(highest[0], depth[0]), Math.max(highest[1], depth[1])];
      }
    }
    if (!(highest[0] > 0 && hazard > 0 && Number.isFinite(hazard))) return;
    // A transverse face is a reflecting wall for an admitted launch.
    // Every remaining face lies beyond this physical depth.
    const clear = parallel ? 1 : Math.max(0, Math.min(1, div(I(hazard), highest)[0]));
    return { H: highest, clear, parallel, wholeFace };
  });
  function aperture(id, cosine, work) {
    const beer = work
      ? (t) => {
          work.beerBounds = (work.beerBounds ?? 0) + 2;
          return boundBeer(t);
        }
      : boundBeer;

    const guide = guides[id];
    if (
      !guide ||
      cosine?.length !== 2 ||
      !cosine.every(Number.isFinite) ||
      !(cosine[0] > 0 && cosine[0] <= cosine[1] && cosine[1] <= 1)
    )
      return;
    cosine = cosine.slice();
    const { H, clear, parallel } = guide;
    const ci = clip(sqrt(sub(one, div(sub(one, square(cosine)), eta2))));
    // The axial component survives every transverse specular reflection.
    // Every side is totally reflecting if the largest possible transverse
    // incidence cosine is below critical, equivalently eta * ci > 1.
    if (mul(eta, ci)[0] <= 1) return;
    const rs = fraction(cosine, mul(eta, ci)),
      rp = fraction(mul(eta, cosine), ci);
    const R = [Math.min(rp[0], rs[0]), Math.max(rs[1], rp[1])];
    const entry = clip(sub(one, R)),
      L = div(H, ci);
    const rates = sigma.map((s) => {
      const tau = mul(s, L),
        B = beer(tau),
        returned = mul(B, R);
      return { tau, returned, den: sub(one, mul(returned, returned)), sigma: s };
    });
    const projected = mul(pi, sub(square(I(cosine[1])), square(I(cosine[0]))));
    function mass(low, high) {
      if (!(low >= 0 && high <= 1 && high >= low)) return;
      if (low === high)
        return [
          [0, 0],
          [0, 0],
          [0, 0],
        ];
      const end = Math.min(high, clear);
      const width = end > low ? sub(I(end), I(low)) : I(0);
      const distance = low > clear ? sub(I(low), I(clear)) : high < clear ? sub(I(clear), I(high)) : I(0);
      return rates.map(({ tau, returned, den, sigma: s }, c) => {
        if (!material.scattering[c] && !material.absorption[c]) return I(0);
        const P = width[1] > 0 ? clip(sub(one, beer(mul(tau, width)))) : I(0);
        const outward = beer(mul(tau, I(low)));
        if (!parallel) {
          const first = mul(P, outward);
          const rest = beer(add(mul(tau, I(clear)), mul(s, mul(H, distance))));
          return clip(mul(entry, [Math.max(0, first[0]), Math.min(1, add(first, rest)[1])]));
        }
        if (!(den[0] > 0)) return [0, 1];
        const backward = beer(mul(tau, sub(one, I(high))));
        return clip(div(mul(mul(entry, P), add(outward, mul(returned, backward))), den));
      });
    }
    // Joint depth and lateral half-space of the first extinction. Its origin
    // and transverse inward normal define an actual subvolume of the solid.
    // Reversal gives the same measure for a forward last-scattering source.
    function throughCut(positions, normal, origin, low = 0, high = 1) {
      const full = mass(low, high);
      if (
        !full ||
        positions?.length !== 3 ||
        !positions.every((q) => q?.length === 2 && q.every(Number.isFinite) && q[0] <= q[1]) ||
        normal?.length !== 3 ||
        !normal.every(Number.isFinite) ||
        !normal.some(Boolean) ||
        origin?.length !== 3 ||
        !origin.every(Number.isFinite)
      )
        return;
      const axis = normal.map(exact);
      if (dotQ(body.faces[id].raw, axis).n) return;
      const norm = sqrt(I(dotQ(axis, axis)));
      const height = div(
        positions.reduce((v, p, k) => add(v, mul(I(normal[k]), sub(p, I(origin[k])))), I(0)),
        norm,
      );
      const gap = Math.max(0, height[0], -height[1]);
      if (!gap) return full.map((q) => [0, q[1]]);
      // Speed toward the opposite side of the cut cannot exceed the
      // transverse speed, even after arbitrarily many side reflections.
      const transverse = cosine[0] === 1 ? 0 : div(sqrt(sub(one, square(I(cosine[0])))), eta)[1];
      const length = transverse > 0 ? div(I(gap), I(transverse))[0] : Infinity;
      const h = mul(H, I(clear)),
        protectedLength = div(h, ci)[0];
      const afterHazard = parallel
        ? Infinity
        : Math.max(protectedLength, add(I(gap), mul(sub(one, I(transverse)), I(protectedLength)))[0]);
      const reach = Math.min(length, afterHazard);
      // In a full guide, the depth layer is encountered in two windows of
      // each period. Sum the discounted mass after first possible crossing.
      const stop = Number.isFinite(length) ? div(mul(I(length), ci), H)[0] : Infinity;
      const period = Math.floor(stop / 2);
      const remainder = Number.isSafeInteger(period) ? Math.max(0, sub(I(stop), I(2 * period))[0]) : 0;
      return full.map((q, c) => {
        if (!q[1]) return I(0);
        const { tau, returned, den, sigma: s } = rates[c];
        let upper = Number.isFinite(reach) ? mul(entry, beer(mul(s, I(Math.max(0, reach)))))[1] : 0;
        if (parallel && Number.isSafeInteger(period) && period >= 0 && den[0] > 0 && upper > 0) {
          const window = (l, h) => {
            const start = Math.max(l, remainder);
            return h > start
              ? mul(beer(mul(tau, I(start))), clip(sub(one, beer(mul(tau, sub(I(h), I(start)))))))
              : I(0);
          };
          const backLow = sub(I(2), I(high))[0],
            backHigh = sub(I(2), I(low))[1];
          const firstCycle = add(window(low, high), mul(R, window(backLow, backHigh)));
          let gain = one,
            base = clip(mul(returned, returned)),
            n = period;
          const cycle = base;
          while (n > 0) {
            if (work) work.discountSteps = (work.discountSteps ?? 0) + 1;
            if (n % 2) gain = clip(mul(gain, base));
            n = Math.floor(n / 2);
            if (n) base = clip(mul(base, base));
          }
          // q already includes entry, both directions and every later period.
          upper = Math.min(upper, mul(gain, add(mul(entry, firstCycle), mul(cycle, I(q[1]))))[1]);
        }
        return height[0] > 0 ? [Math.max(0, sub(q, I(upper))[0]), q[1]] : [0, Math.min(q[1], upper)];
      });
    }
    const endCos = (x) => clip(sqrt(sub(one, div(sub(one, square(I(x))), eta2))));
    const dc = clip(sub(endCos(cosine[1]), endCos(cosine[0])));
    // Convex lower escape weight of a real isotropic deposition with the
    // given barycentre. All transverse positions and azimuths participate.
    // A possible slope beyond D removes at most exp(-k D) from the lower
    // kernel. Its positive part is still convex over the complete solid.
    const renewals = new Map();
    function escapeComparison(center, c, renew = true) {
      if (
        !guide.wholeFace ||
        cosine[0] === cosine[1] ||
        !rates[c] ||
        center?.length !== 3 ||
        !center.every((q) => q?.length === 2 && q.every(Number.isFinite) && q[1] >= q[0])
      )
        return { first: 0, renewed: 0 };
      const f = body.faces[id];
      const z = clip(
        div(
          center.reduce((v, q, k) => add(v, mul(f.normal[k], sub(I(f.origin[k]), q))), I(0)),
          H,
        ),
      );
      const { tau, den } = rates[c],
        speed = I(tau[1]);
      const direct = beer(mul(speed, z));
      let kernel;
      if (parallel) {
        const returnWeight = mul(I(R[0]), beer(mul(speed, sub(I(2), z))));
        kernel = div(add(direct, returnWeight), I(Math.min(1, den[1])));
      } else {
        kernel = sub(direct, beer(mul(speed, I(clear))));
      }
      const gain = mul(I(0.5), mul(dc, entry));
      const power = (x) => Math.max(0, mul(gain, I(Math.max(0, x)))[0]);
      const firstPower = power(kernel[0]);
      if (renew && z[1] < clear) {
        if (!renewals.has(c)) {
          renewals.set(c, guideRenewal(eta, H, sigma[c], material.scattering[c], clear, speed, beer));
          if (work) work.guidePreparations = (work.guidePreparations ?? 0) + 1;
        }
        const law = renewals.get(c);
        if (law) {
          if (work) work.guideReads = (work.guideReads ?? 0) + 1;
          const depth = I(z[1]),
            extra = law.additional(depth);
          let lower;
          if (parallel) {
            lower = add(kernel, extra.value)[0];
          } else {
            // h = direct + extra is convex and decreasing. Translate its
            // supporting line down just enough to be nonpositive beyond
            // the first sloped face. Evaluate at the upper mean depth.
            const first = beer(mul(speed, depth)),
              fall = add(mul(speed, first), extra.fall);
            lower = Math.min(add(first, extra.value)[0], mul(fall, sub(I(clear), depth))[0]);
          }
          if (Number.isFinite(lower)) kernel[0] = Math.max(kernel[0], lower);
        }
      }
      return { first: firstPower, renewed: power(kernel[0]) };
    }
    // Flux from a bounded isotropic last-collision density, integrated over
    // the complete entrance face and exterior cosine annulus. Before the
    // first nonconserving plane the section has the entrance area at every
    // depth. On a complete guide the upper escape weight decreases with z.
    function collect(total, peak, low = 0, high = 1) {
      if (
        !(low >= 0 && high <= 1 && high > low) ||
        !guide.wholeFace ||
        total?.length !== 3 ||
        peak?.length !== 3 ||
        !total.every((q) => q?.length === 2 && q.every(Number.isFinite) && q[0] >= 0 && q[1] >= q[0]) ||
        !peak.every((q) => Number.isFinite(q) && q >= 0)
      )
        return;
      const area = body.faces[id].area;
      const apertureMeasure = mul(area, projected);
      return rates.map(({ tau, returned, sigma: s, den }, c) => {
        if (total[c][1] === 0 || cosine[0] === cosine[1]) return I(0);
        if (!(peak[c] > 0 && s[0] > 0 && den[0] > 0)) return [0, total[c][1]];
        const cap = mul(I(peak[c]), mul(area, H));
        if (!(cap[0] > 0)) return [0, total[c][1]];
        // Fill the nearest physical depth first for the upper, the farthest
        // first for the lower. Admit all transverse arrangements at each z.
        const near = Math.max(
          0,
          Math.min(sub(I(Math.min(clear, high)), I(low))[1], div(I(total[c][1]), cap)[1]),
        );
        const far = Math.max(0, Math.min(sub(I(high), I(low))[0], div(I(total[c][0]), cap)[0]));
        const extinctionIntegral = (t, width) => div(clip(sub(one, beer(mul(t, I(width))))), t);
        const slow = I(tau[0]),
          fast = I(tau[1]);
        if (!(slow[0] > 0)) return [0, total[c][1]];
        const integral = extinctionIntegral(slow, near);
        let spatial = mul(beer(mul(slow, I(low))), integral);
        if (parallel) {
          const back = mul(I(R[1]), beer(mul(slow, sub(sub(I(2), I(low)), I(near)))));
          spatial = div(add(spatial, mul(integral, back)), I(den[0]));
        }
        const gain = mul(I(0.5), mul(dc, entry));
        let hi = mul(cap, mul(gain, spatial))[1],
          lo = 0;
        // Remaining adjoint launches which survive to the first possible
        // nonconserving plane can collect at most peak/(4*pi*eta²*sigma).
        if (!parallel) {
          const peakReduced = div(I(peak[c]), mul(mul(I(4), pi), mul(eta2, s)));
          const gap = low > clear ? sub(I(low), I(clear)) : high < clear ? sub(I(clear), I(high)) : I(0);
          const rest = beer(add(mul(tau, I(clear)), mul(s, mul(H, gap))));
          hi = add(I(hi), mul(apertureMeasure, mul(peakReduced, mul(entry, rest))))[1];
        } else if (far > 0) {
          const first = beer(mul(fast, sub(I(high), I(far))));
          const back = mul(I(R[0]), beer(mul(fast, sub(I(2), I(high)))));
          const farIntegral = div(mul(extinctionIntegral(fast, far), add(first, back)), I(den[1]));
          lo = mul(cap, mul(gain, farIntegral))[0];
        }
        if (parallel) {
          // Bound the same gain directly against total deposited power.
          // This also avoids subtractive cancellation for very sparse sources.
          const w = (t, z, r, d) =>
            div(add(beer(mul(t, I(z))), mul(I(r), beer(mul(t, sub(I(2), I(z)))))), I(d));
          const best = w(slow, low, R[1], den[0]),
            least = w(fast, high, R[0], den[1]);
          hi = Math.min(hi, mul(I(total[c][1]), mul(gain, best))[1]);
          lo = Math.max(lo, mul(I(total[c][0]), mul(gain, least))[0]);
        }
        return [Math.max(0, lo), Math.min(total[c][1], hi)];
      });
    }
    const escapeAtMean = (center, c) => escapeComparison(center, c, false).first;
    return {
      mass,
      collect,
      throughCut,
      escapeAtMean,
      escapeComparison,
      projected,
      H,
      ci,
      R,
      clear,
      parallel,
    };
  }
  return { guides, aperture, construction };
}

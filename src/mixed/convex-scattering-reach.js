// Probability that a photon reaches a selected boundary before absorption.
// Specular reflections are allowed at every face and isotropic collisions at
// every interior point. Distances and angular cuts refer to the same photon.
import { crossQ, dotQ, subQ } from '../authored-scalar.js';
import { interval as I, add, mul, div, sqrt, beerEnclosure, logRatio } from '../elementary-interval.js';

const one = I(1),
  zero = I(0);
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const dot = (a, b) => a.reduce((sum, v, j) => add(sum, mul(v, b[j])), zero);
const expMinus = (q) => beerEnclosure(Math.max(0, q[0]))[1];
const clamp = (v) => (Number.isFinite(v) ? Math.min(1, Math.max(0, v)) : 1);

function materialMode(absorption, scattering) {
  if (!absorption) return;
  const extinction = add(I(absorption), I(scattering));
  if (!scattering) return { absorption };
  const omega = I(div(I(scattering), extinction)[1]);
  if (omega[0] >= 1) return { absorption };
  // atanh(b)/b <= 1+b²/[3(1-b²)]. This b makes the transport
  // generator nonpositive. Round down so the inequality survives binding.
  const b = sqrt(div(mul(I(3), sub(one, omega)), sub(I(3), mul(I(2), omega))))[0];
  if (!(b > 0 && b < 1)) return { absorption };
  const B = I(b),
    t = mul(I(2), B);
  const mean = div(logRatio(sub(one, B), add(one, B), t), t)[1];
  return {
    absorption,
    k: mul(B, extinction),
    mean,
    halfAlbedo: clamp(div(I(scattering), add(I(scattering), mul(I(0.5), I(absorption))))[1]),
  };
}

export function convexScatteringReach(body, material) {
  const modes = material.absorption.map((a, c) => materialMode(a, material.scattering[c]));
  const parallel = body.faces.map((f) => body.faces.map((g) => crossQ(f.raw, g.raw).every((q) => !q.n)));
  const planes = body.faces.map((f, i) => {
    const axial = body.faces.every((g, j) => parallel[i][j] || !dotQ(f.raw, g.raw).n);
    const depths =
      axial &&
      body.faces.flatMap((g) =>
        g.points.map((p) =>
          div(
            I(
              dotQ(
                f.raw,
                f.origin.map((v, j) => subQ(v, p[j])),
              ),
            ),
            f.metric,
          ),
        ),
      );
    return {
      origin: f.origin.map(I),
      normal: f.normal,
      extent: depths && Math.max(...depths.map((q) => q[1])),
      height: depths && Math.max(...depths.map((q) => q[0])),
    };
  });
  // 'mass' is an upper on the isotropic measure of the union of internal
  // directions which can escape into the target without another scatter,
  // including any number of intervening reflections.
  function select(ids, mass = 1) {
    if (
      !Array.isArray(ids) ||
      !ids.every((i) => Number.isInteger(i) && i >= 0 && i < planes.length) ||
      !(Number.isFinite(mass) && mass >= 0 && mass <= 1)
    )
      return;
    const faces = [...new Set(ids)].map((i) => planes[i]);
    return function probability(cell, isotropic = true) {
      if (
        cell?.length !== 3 ||
        !cell.every((q) => q?.length === 2 && q.every(Number.isFinite) && q[0] <= q[1])
      )
        return;
      if (!faces.length || (!mass && isotropic)) return [0, 0, 0];
      const distances = faces.map((f) =>
        Math.max(
          0,
          dot(
            f.normal,
            f.origin.map((p, j) => sub(p, cell[j])),
          )[0],
        ),
      );
      const D = Math.min(...distances);
      return modes.map((m) => {
        if (!m) return 1;
        let upper = expMinus(mul(I(m.absorption), I(D)));
        if (!m.k) return upper;
        if (isotropic && mass < 1) {
          // Keep half the absorption on the actual path length >= D. In the
          // remaining process, an incompatible direction must scatter again.
          const den = sub(one, mul(I(m.halfAlbedo), sub(one, I(mass))));
          if (den[0] > 0)
            upper = Math.min(
              upper,
              mul(I(expMinus(mul(mul(I(m.absorption), I(0.5)), I(D)))), div(I(mass), den))[1],
            );
        }
        if (D > 0) {
          const y = mul(m.k, I(D)),
            twice = mul(I(2), y);
          const den = sub(one, I(expMinus(twice)));
          if (den[0] > 0) upper = Math.min(upper, div(mul(I(m.mean), mul(twice, I(expMinus(y)))), den)[1]);
        }
        if (isotropic && faces.every((f) => f.extent)) {
          let sum = zero;
          for (const [i, f] of faces.entries()) {
            // cosh(k(H-D))/cosh(kH). Use the upper H in the
            // denominator's exponent and the lower H in the numerator's.
            const h = mul(m.k, I(f.extent)),
              d = mul(m.k, I(distances[i]));
            const height = f.height;
            const lowH = mul(m.k, I(height));
            const numerator = add(I(expMinus(d)), I(expMinus(sub(mul(I(2), lowH), d))));
            const denom = add(one, I(beerEnclosure(Math.max(0, mul(I(2), h)[1]))[0]));
            sum = add(sum, div(mul(I(m.mean), numerator), denom));
          }
          upper = Math.min(upper, sum[1]);
        }
        return clamp(upper);
      });
    };
  }
  // Pull an exterior circular aperture back through each allowed refracting
  // face. An axis which every plane preserves up to sign stays conserved
  // through all specular returns after the last isotropic collision.
  function cone(ids, axis, cosine) {
    if (
      !Array.isArray(ids) ||
      !ids.every((i) => Number.isInteger(i) && planes[i]) ||
      axis?.length !== 3 ||
      !axis.every(Number.isFinite) ||
      !axis.some(Boolean) ||
      !(cosine >= 0 && cosine <= 1)
    )
      return;
    const w = axis.map(I),
      len = sqrt(dot(w, w));
    if (!(len[0] > 0) || !Number.isFinite(len[1])) return;
    const direction = w.map((q) => div(q, len)),
      C = I(cosine),
      eta = I(material.ior);
    const sine = sqrt(sub(one, mul(C, C)));
    const ranges = planes.map((f) => {
      const m = dot(direction, f.normal);
      const lo = Math.max(-1, m[0]),
        hi = Math.min(1, m[1]);
      const least = Math.max(0, lo, -hi);
      const bend = mul(sine, sqrt(sub(one, mul(I(least), I(least)))));
      return [
        lo <= -cosine ? -1 : Math.max(-1, sub(mul(I(lo), C), bend)[0]),
        hi >= cosine ? 1 : Math.min(1, add(mul(I(hi), C), bend)[1]),
      ];
    });
    const active = [...new Set(ids)].filter((i) => ranges[i][1] > 0);
    // A single exterior direction has countably many specular preimages.
    // Its power under an isotropic launch is zero even at positive radiance.
    if (cosine === 1) return { faces: active, launchMass: 0, probability: select(active, 0) };
    // Two parallel caps describe the same absolute interior component.
    // Union over exit faces conservatively even when patterns coincide.
    let mass = 0;
    for (const i of active) {
      let measure = 1;
      for (const [j, f] of planes.entries()) {
        if (!f.extent) continue;
        const [lo, hi] = ranges[j],
          v = [Math.max(0, lo, -hi), Math.min(1, Math.max(-lo, hi))];
        const end = parallel[i][j];
        const b = end ? sqrt(sub(one, div(sub(one, mul(v, v)), mul(eta, eta)))) : div(v, eta);
        measure = Math.min(measure, Math.max(0, sub(I(b[1]), I(b[0]))[1]));
      }
      mass = Math.min(1, add(I(mass), I(measure))[1]);
    }
    return { faces: active, launchMass: mass, probability: select(active, mass) };
  }
  return { select, cone, axes: planes.map((f) => !!f.extent) };
}

// Price the last volume scatter before a planar dielectric exit. A point
// source at the recipient launches a diverging pencil through each flat face.
// At distance s inside, its transverse Jacobian is at least its entry value.
import { dotQ, subQ } from '../authored-scalar.js';
import { prismCollision } from './prism-collision.js';
import { convexExtinction } from './convex-extinction.js';
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
const one = I(1),
  axes = [0, 1, 2],
  sub = (a, b) => add(a, [-b[1], -b[0]]);
const delta = (a, b) => a.map((v, j) => sub(v, b[j]));
const dot = (a, b) => a.reduce((v, x, j) => add(v, mul(x, b[j])), I(0));
const abs = (q) => [Math.max(0, q[0], -q[1]), Math.max(-q[0], q[1])];
const sq = (q) => mul(abs(q), abs(q));
const norm = (v) => sqrt(v.reduce((s, q) => add(s, sq(q)), I(0)));
const low = (a, b) => (a && b ? Math.max(0, mul(I(a), I(b))[0]) : 0);
const hi = (a, b) => (a && b ? mul(I(a), I(b))[1] : 0);

// Integrate 2t(1-exp(-tau*(1-t))) over homothetic face contours.
// Concavity gives a well-conditioned second bound as tau tends to zero.
function collisionFraction(tau) {
  if (!(tau > 0)) return 0;
  const T = I(tau),
    B = beerEnclosure(tau);
  const chord = div(sub(one, B), I(3))[0];
  const exact = sub(one, div(mul(I(2), add(sub(T, one), B)), sq(T)))[0];
  return Math.max(0, chord, Number.isFinite(exact) ? exact : 0);
}
export function planarSolidCollision(faces, planes, m, { wholeFace = false } = {}) {
  if (
    !faces ||
    !m.scattering?.some(Boolean) ||
    !(m.ior >= 1) ||
    (m.phase ?? 'isotropic') !== 'isotropic' ||
    (m.anisotropy ?? 0) !== 0
  )
    return;
  const eta = I(m.ior),
    eta2 = sq(eta);
  const sigma = axes.map((c) => add(I(m.absorption[c]), I(m.scattering[c])));
  const prices = axes.map((c) =>
    m.scattering[c]
      ? m.absorption[c] > 0
        ? div(I(m.scattering[c]), mul(mul(I(4), sq(pi)), mul(eta2, I(m.absorption[c]))))[1]
        : Infinity
      : 0,
  );
  const laws = faces.map((f, i) => ({
    f: planes[i],
    guide: prismCollision(f, faces, eta, sigma),
    normal: f.normal,
    area: f.area[0],
    // The full face moments are useful for comparisons but costly on edits.
    extinction: wholeFace ? convexExtinction(f, faces, m.ior, sigma) : undefined,
    stops: faces
      .filter((g) => g !== f)
      .map((g) => ({
        h: Math.max(
          0,
          div(
            I(
              dotQ(
                g.raw,
                g.origin.map((v, j) => subQ(v, f.center[j])),
              ),
            ),
            g.metric,
          )[0],
        ),
        n: g.normal,
        angle: dot(g.normal, f.normal),
      })),
  }));
  return function at(cell, n) {
    const lost = [0, 0, 0];
    const extraLoss = [0, 0, 0],
      extraDensity = [0, 0, 0];
    let density = 0,
      facesSeen = 0;
    for (const { f, normal, area, stops, extinction, guide } of laws) {
      const H = dot(normal, delta(cell, f.origin));
      if (H[1] <= 0) continue;
      const vec = delta(cell, f.box),
        D = norm(vec),
        facing = dot(n, delta(f.box, cell));
      if (facing[1] <= 0) continue;
      facesSeen++;
      // dOmega_ext ds / dV <= mu_ext / (mu_int * distance²).
      // mu_ext <= mu_int on entry from air. Distinct faces can image Q.
      if (D[0] <= 0) density = Infinity;
      else density = add(I(density), div(one, sq(I(D[0]))))[1];
      if (H[0] <= 0 || facing[0] <= 0 || D[0] <= 0) continue;
      const mu = [Math.min(1, div(I(H[0]), I(D[1]))[0]), Math.min(1, div(H, D)[1])];
      const Y = sqrt(add(sub(eta2, one), sq(I(mu[0]))));
      const rs = sq(div(sub(Y, I(mu[0])), add(Y, I(mu[0]))));
      const transmit = Math.max(0, sub(one, rs)[0]);
      const w = vec.map((v) => div(v, D)),
        ct = sqrt(sub(one, div(sub(one, sq(mu)), eta2)));
      const turn = sub(div(mu, eta), ct);
      let length = Infinity;
      for (const s of stops) {
        const direction = sub(mul(turn, s.angle), div(dot(w, s.n), eta))[1];
        if (direction > 0) length = Math.min(length, Math.max(0, div(I(s.h), I(Math.min(1, direction)))[0]));
      }
      const kernel = div(mul(I(H[0]), I(facing[0])), mul(pi, sq(sq(I(D[1])))))[0];
      const mass = low(transmit, low(area, kernel));
      const locked = guide?.(mu[0]);
      const admitted = locked && low(transmit, Math.max(0, f.boundary?.(cell)?.(n)?.[0] ?? 0));
      for (const c of axes) {
        const prior = Number.isFinite(length) ? low(mass, collisionFraction(low(length, sigma[c][0]))) : 0;
        const v = Math.max(prior, extinction?.project(cell, n, H[0], transmit, c) ?? 0);
        if (locked) {
          const guided = low(Math.max(mass, admitted), locked[c].lost);
          const more = Math.max(0, sub(I(guided), I(v))[0]);
          if (more) {
            extraLoss[c] = Math.max(0, add(I(extraLoss[c]), I(more))[0]);
            const images = sub(I(locked[c].count), one);
            extraDensity[c] = add(I(extraDensity[c]), div(images, sq(I(D[0]))))[1];
          }
        }
        if (v) lost[c] = Math.max(0, add(I(lost[c]), I(v))[0]);
      }
    }
    const result = { lost, price: prices.map((p) => hi(p, density)), facesSeen };
    if (extraLoss.some(Boolean))
      result.guided = {
        lost: lost.map((v, c) => Math.max(v, add(I(v), I(extraLoss[c]))[0])),
        price: prices.map((p, c) => hi(p, add(I(density), I(extraDensity[c]))[1])),
      };
    return result;
  };
}

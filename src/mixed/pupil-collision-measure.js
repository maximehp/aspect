// Integrate the translated emitter and actual window aperture over one
// three-dimensional material footprint, retaining the donor moments.
import { interval as I, add, mul, div, pi, beerEnclosure } from '../elementary-interval.js';
import { collisionFootprintMoments, volumeMonomials } from './volume-collision-moments.js';
const zero = I(0),
  one = I(1),
  neg = (q) => [-q[1], -q[0]],
  sub = (a, b) => add(a, neg(b));
const dot = (a, b) => a.reduce((s, q, j) => add(s, mul(q, b[j])), zero);
const clamp = (x) => Math.max(-1, Math.min(1, x));
const monomials = [[0, 0, 0], ...volumeMonomials],
  all = new Map();
for (const [a, b, p] of monomials)
  for (const i of [a, a + 1]) for (const j of [b, b + 1]) all.set([i, j, p].join(','), [i, j, p]);
const keys = [...all.values()];
export function weightedPupilMoments(terms, centers, radii) {
  const J = mul(...radii.map(I)),
    total = monomials.map(() => zero);
  for (const term of terms) {
    const roots = [term.a, term.b].map((q, i) => div(neg(add(I(centers[i]), q)), I(radii[i])));
    if (roots.some((q) => q[0] >= 1)) continue;
    const stops = roots.map((q) => clamp(q[0] / 2 + q[1] / 2));
    // The integration endpoints are binary64 representatives of enclosed
    // roots. On the normalized face the absolute monomial is at most one,
    // so the displaced endpoint strips bound the complete integral error.
    const err = roots.reduce((p, q, i) => {
      const d = sub([clamp(q[0]), clamp(q[1])], I(stops[i]));
      return add(p, mul(I(2), I(Math.max(-d[0], d[1]))));
    }, zero)[1];
    const [u, v] = stops,
      corners = new Map([
        [
          u,
          new Map([
            [v, 1],
            [1, -1],
          ]),
        ],
        [
          1,
          new Map([
            [v, -1],
            [1, 1],
          ]),
        ],
      ]);
    const ms = u === 1 || v === 1 ? keys.map(() => zero) : collisionFootprintMoments(corners, keys);
    const table = new Map(keys.map((tuple, i) => [tuple.join(','), add(ms[i], [-err, err])]));
    const at = (i, j, p) => table.get([i, j, p].join(','));
    const weight = mul(I(term.weight), J),
      [l, h] = roots;
    for (const [n, [a, b, p]] of monomials.entries()) {
      const q = sub(
        add(at(a + 1, b + 1, p), mul(mul(l, h), at(a, b, p))),
        add(mul(l, at(a, b + 1, p)), mul(h, at(a + 1, b, p))),
      );
      total[n] = add(total[n], mul(weight, q));
    }
  }
  return total;
}
export function pupilCollisionMeasure(
  p,
  terms,
  mid,
  slopes,
  ct,
  flux,
  drive,
  sigma,
  eta,
  entry,
  faces,
  thickness,
) {
  const center2 = p.face.map(([l, h]) => l / 2 + h / 2);
  const radii = p.face.map(([l, h], i) => Math.min(sub(I(center2[i]), I(l))[0], sub(I(h), I(center2[i]))[0]));
  if (radii.some((r) => r <= 0)) return;
  const center = [0, 1, 2].map((j) => (j === p.k ? p.plane : I(center2[p.t.indexOf(j)])));
  const basis = p.t.map((axis, i) => [0, 1, 2].map((j) => (j === axis ? I(radii[i]) : zero)));
  const d = [0, 1, 2].map((j) => (j === p.k ? I(-p.sign) : neg(mid[p.t.indexOf(j)])));
  let height = thickness;
  for (const g of faces)
    if (g !== entry) {
      const speed = dot(g.normal, d)[1];
      if (speed <= 0) continue;
      const clearance = dot(
        g.normal,
        g.origin.map((q, j) => sub(I(q), center[j])),
      );
      if (clearance[0] <= 0) return;
      if (Number.isFinite(height) && mul(I(height), I(speed))[1] <= clearance[0]) continue;
      const cut = div(I(clearance[0]), I(speed))[0];
      if (Number.isFinite(cut)) height = Math.min(height, cut);
      else return;
    }
  for (const [i, q] of slopes.entries()) {
    const err = sub(q, mid[i]),
      speed = Math.max(-err[0], err[1]);
    if (speed && (!Number.isFinite(height) || mul(I(height), I(speed))[1] > radii[i]))
      height = Math.min(height, div(I(radii[i]), I(speed))[0]);
  }
  if (!(height > 0 && Number.isFinite(height))) return;
  const [area, ...moments] = weightedPupilMoments(terms, center2, radii);
  if (moments[0][0] <= 0) return;
  const J = mul(...radii.map(I));
  const entered = flux.map((a) => Math.max(0, mul(I(a), mul(area, J))[0]));
  const rate = sigma.map((s) => div(s, I(ct)));
  const scattered = drive.map((a, c) => {
    const decay = sub(one, beerEnclosure(Math.max(0, mul(rate[c], I(height))[0])));
    const energy = mul(mul(mul(I(4), pi), mul(eta, eta)), mul(I(a), mul(J, moments[0])));
    return Math.max(0, mul(energy, mul(I(ct), decay))[0]);
  });
  return {
    source: p.source,
    chart: { center, basis },
    inward: d,
    speed2: dot(d, d),
    moments,
    rate,
    height,
    entered,
    scattered,
  };
}

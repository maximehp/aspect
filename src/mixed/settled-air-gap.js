// A positive comparison closed under every volume and end-face return.
// The transverse sine product is a physical barrier on an empty rectangle.
// No illumination is projected onto modes. The injected supply dominates
// the barrier everywhere and the comparison charges only paths inside it.
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
import { intersectRayHalfspaces, clearBoxFlight } from './convex-flight-clearance.js';
const axes = [0, 1, 2],
  zero = I(0),
  one = I(1);
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const scale = (x, a) => mul(I(x), a);
const sq = (x) => mul(x, x);
const width = (r) => sub(I(r[1]), I(r[0]));
const lower = (x) => (Number.isFinite(x) ? Math.max(0, x) : 0);
const beer = (x) => [beerEnclosure(Math.max(0, x[1]))[0], beerEnclosure(Math.max(0, x[0]))[1]];
const overlap = (a, b) => [Math.max(a[0], b[0]), Math.min(a[1], b[1])];

// U''=k² U-2 K J z with incoming boundary amplitudes A and B.
// U'(0)=K(U(0)-2A), U'(h)=-K(U(h)-2B).
function endpoints(K, k, h, J, A, B) {
  const e = beer(mul(k, h)),
    p = add(K, k),
    q = mul(sub(K, k), e);
  const slope = div(scale(2, mul(K, J)), sq(k));
  const u = add(slope, scale(2, mul(K, A)));
  const v = sub(scale(2, mul(K, B)), mul(slope, add(one, mul(K, h))));
  const det = sub(sq(p), sq(q));
  const left = div(sub(mul(p, u), mul(q, v)), det);
  const right = div(sub(mul(p, v), mul(q, u)), det);
  return [add(left, mul(e, right)), add(mul(slope, h), add(right, mul(e, left)))];
}

export function settleGapBand(h, widths, scatter, absorb, rho) {
  if (!scatter) return;
  const sigma = add(I(scatter), I(absorb)),
    lambda = add(sigma, div(one, h));
  // exp(-sigma*r) >= c*(1+lambda*r)*exp(-lambda*r), all r>=0.
  const ratio = div(sigma, lambda),
    c = I(lower(div(sub(one, ratio), beer(ratio))[0]));
  const beta = scale(0.5, mul(I(scatter), c));
  const K = sqrt(widths.reduce((s, w) => add(s, sq(div(pi, w))), sq(lambda)));
  const k = sqrt(mul(K, sub(K, scale(2, beta))));
  const free = beer(mul(K, h)),
    diagonal = sqrt(widths.reduce((s, w) => add(s, sq(w)), sq(h)));
  if (!(k[0] > 0 && c[0] > 0)) return;
  const seed = endpoints(K, k, h, one, zero, zero);
  const [same, opposite] = endpoints(K, k, h, zero, one, zero);
  const back = sub(same, one);
  const across = add(sub(opposite, free), mul(div(h, diagonal), free));
  // Boundary values include the unscattered injection. Remove it before
  // charging air emission and add direct opposite-face exchange once.
  const gain = rho.map((r) => scale(2, mul(I(r), c)));
  const diagonalTerms = gain.map((g) => sub(one, mul(g, back)));
  const off = gain.map((g) => mul(g, across));
  const drive = gain.map((g, i) => mul(g, seed[i]));
  const det = sub(mul(...diagonalTerms), mul(...off));
  if (!(det[0] > 0 && diagonalTerms.every((x) => x[0] > 0))) return;
  const faces = drive.map((x, i) => div(add(mul(x, diagonalTerms[1 - i]), mul(off[i], drive[1 - i])), det));
  const ends = endpoints(K, k, h, one, ...faces);
  return { K, beta, sigma, faces, ends, seed, back, across, det, first: drive };
}

// On [0,1], sin(pi*s) >= pi*s*(1-s) by the cubic sine lower
// bound on the nearer half interval. The three Bernstein coefficients
// below give the full quadratic along a flight, even between opposite walls.
function transverse(range, x, y) {
  const w = width(range);
  const a = sub(x, I(range[0])),
    b = sub(y, I(range[0]));
  const c = sub(I(range[1]), x),
    d = sub(I(range[1]), y);
  return [mul(pi, mul(a, c)), mul(scale(0.5, pi), add(mul(a, d), mul(b, c))), mul(pi, mul(b, d))].map((q) =>
    I(lower(div(q, sq(w))[0])),
  );
}
function meanProduct(a, b) {
  const choose = [1, 2, 1],
    den = [5, 20, 30, 20, 5];
  let result = zero;
  for (const i of axes)
    for (const j of axes)
      result = add(result, div(scale(choose[i] * choose[j], mul(a[i], b[j])), I(den[i + j])));
  return result;
}
function at(x, v, t) {
  return add(x, scale(t, v));
}

// The stored product of quadratics has separable Beta(2,2) area measure.
// Weight by receiving height before applying Jensen to exp(-sigma*r)/r^4.
// Symmetry removes all third central moments, including for a tilted receiver.
function faceMeasure(bounds, uv, j, depth) {
  const box = [],
    center = [],
    variance = [];
  box[j] = center[j] = depth;
  variance[j] = zero;
  for (const [i, k] of uv.entries()) {
    const r = (box[k] = bounds[i]);
    center[k] = scale(0.5, add(I(r[0]), I(r[1])));
    variance[k] = div(sq(width(r)), I(20));
  }
  const massOverPi = div(mul(pi, mul(...bounds.map(width))), I(36));
  return { box, center, variance, massOverPi };
}

function collectFace(measure, data, laws, receiver, cell, obstacles) {
  const none = [0, 0, 0];
  const { box, center, variance, massOverPi } = measure;
  const { j, uv, sign, face, source, target } = data;
  const delta = center.map((x, k) => sub(x, cell[k]));
  const outgoing = scale(sign, delta[j]);
  const height = (b) => receiver.unit.reduce((s, n, k) => add(s, mul(n, sub(b[k], cell[k]))), zero);
  if (outgoing[0] <= 0 || height(box)[0] <= 0) return none;
  const inside =
    receiver.id === source && uv.every((k) => cell[k][0] >= box[k][0] && cell[k][1] <= box[k][1]);
  if (!inside && !clearBoxFlight(box, cell, obstacles, target, undefined, undefined, receiver.id))
    return none;
  const H = height(center);
  if (!(H[0] > 0)) return none;
  const mean = delta.reduce((s, x, k) => {
    const tilt = div(scale(2, mul(x, receiver.unit[k])), H);
    return add(s, add(sq(x), mul(variance[k], add(one, tilt))));
  }, zero);
  if (!(mean[1] > 0 && Number.isFinite(mean[1]))) return none;
  const d2 = I(mean[1]),
    distance = sqrt(d2);
  const weight = div(mul(massOverPi, mul(outgoing, H)), sq(d2));
  return face.map((v, c) =>
    v ? lower(mul(scale(v, scale(receiver.color[c], weight)), beer(mul(laws[c].sigma, distance)))[0]) : 0,
  );
}

export function prepareSettledGap(pair, source, target, medium, j, sign, cache) {
  const { uv, h } = pair;
  const bounds = uv.map((k, i) =>
    [source, target].reduce((r, s) => {
      const [l, u] = s.geom.range[k];
      return overlap(r, [I(l)[1], I(u)[0]]);
    }, pair.bounds[i]),
  );
  if (bounds.some(([l, u]) => u <= l)) return;
  const widths = bounds.map(width),
    plane = I(source.chart.center[j]);
  const measure = faceMeasure(bounds, uv, j, I(target.chart.center[j]));
  const laws = axes.map((c) => {
    const args = [
      h,
      widths,
      medium.scattering[c],
      medium.absorption[c],
      [source.coating[c], target.coating[c]],
    ];
    if (!cache) return settleGapBand(...args);
    const key = args.flat(2).join(',');
    const saved = cache.current.has(key) ? cache.current : cache.previous;
    const law = saved?.has(key) ? saved.get(key) : settleGapBand(...args);
    cache.current.set(key, law);
    return law;
  });
  // Every lit patch in the larger clear corridor can inject into the
  // smaller returning prism. The squared-distance mean is convex in the
  // collision position, hence reaches its maximum at a transverse corner.
  const drives = pair.patches.map(({ i, patch, unit }) => {
    const area = mul(...patch.map(width));
    const d2 = patch.reduce((s, r, k) => {
      const midpoint = scale(0.5, add(I(r[0]), I(r[1])));
      const x = sub(bounds[k], midpoint);
      return add(s, add(sq(I(Math.max(-x[0], x[1]))), div(sq(width(r)), I(12))));
    }, sq(h));
    const distance = sqrt(d2);
    return {
      i,
      coefficients: laws.map((law, c) => {
        if (!law || !unit[c]) return 0;
        const power = mul(area, mul(I(unit[c]), I(medium.scattering[c])));
        const attenuation = beer(mul(law.sigma, distance));
        return lower(div(mul(power, attenuation), mul(scale(4, pi), mul(d2, distance)))[0]);
      }),
    };
  });
  return (weights) => {
    const drive = axes.map((c) =>
      drives.reduce((s, r) => add(s, mul(I(weights[r.i][c]), I(r.coefficients[c]))), zero),
    );
    const face = laws.map((law, c) => (law ? lower(mul(drive[c], law.faces[1])[0]) : 0));
    const air = laws.map((law, c) => law?.ends.map((x) => lower(mul(drive[c], mul(law.beta, x))[0])));
    const data = { bounds, uv, j, sign, h, plane, face, air, drive, source: source.id, target: target.id };
    return {
      data,
      collect(receiver, cell, obstacles) {
        return collectFace(measure, data, laws, receiver, cell, obstacles);
      },
      lower(cell) {
        if (uv.some((k, i) => cell[k][0] < bounds[i][0] || cell[k][1] > bounds[i][1])) return [0, 0, 0];
        const phi = mul(...uv.map((k, i) => transverse(bounds[i], cell[k], cell[k])[0]));
        return face.map((x) => lower(scale(x, phi)[0]));
      },
      // Only emission after a further scatter is new on a sightline.
      // Every positive term of U(z) dominates its value at either end
      // times exp(-K times the distance from that end).
      chord(p, v, length) {
        const z = scale(sign, sub(p[j], plane)),
          speed = scale(sign, v[j]);
        const span = intersectRayHalfspaces(
          [0, length],
          [
            [z, speed],
            [sub(I(h[0]), z), scale(-1, speed)],
            ...uv.flatMap((k, i) => [
              [sub(p[k], I(bounds[i][0])), v[k]],
              [sub(I(bounds[i][1]), p[k]), scale(-1, v[k])],
            ]),
          ],
          false,
        );
        if (!span || span[1] <= span[0]) return [0, 0, 0];
        const phi = meanProduct(
          ...uv.map((k, i) => transverse(bounds[i], ...span.map((t) => at(p[k], v[k], t)))),
        );
        const depth = add(z, mul(span, speed)),
          distance = [depth, sub(h, depth)];
        return laws.map((law, c) => {
          if (!law) return 0;
          const floor = Math.max(...air[c].map((x, i) => lower(scale(x, beer(mul(law.K, distance[i])))[0])));
          return lower(mul(scale(floor, mul(width(span), phi)), beer(scale(span[1], law.sigma)))[0]);
        });
      },
    };
  };
}

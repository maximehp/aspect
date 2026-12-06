// Carry the finite sky through a moving longitudinal opening. For a
// material coordinate z and any clear gate coordinate w take slope
// u=lambda*(w-z). Convexity keeps z+H*u inside the same clear interval
// at every gate depth H. Limit lambda again at the actual emitter.
// The resulting slope measure is independent of the vertical shutter
// variable, even though the travel and Fresnel weights depend on both.
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
import { clearBoxFlight, possibleFlightEnd } from './convex-flight-clearance.js';
import { clearMatteInterior } from './clear-matte-interior.js';
import { exact } from '../authored-scalar.js';
import { finish, transportLanding, mergeLandings } from './spatial-landing.js';
const axes = [0, 1, 2],
  one = I(1),
  zero = () => [0, 0, 0];
const neg = (x) => [-x[1], -x[0]],
  sub = (a, b) => add(a, neg(b)),
  sq = (x) => mul(x, x);
const scale = (s, x) => mul(I(s), x),
  mid = (r) => scale(0.5, add(I(r[0]), I(r[1]))),
  width = (r) => sub(I(r[1]), I(r[0]));
const clip = (...rows) => [Math.max(...rows.map((r) => r[0])), Math.min(...rows.map((r) => r[1]))];
const positive = (x) => (Number.isFinite(x[0]) ? Math.max(0, x[0]) : 0);
const sum = (a, b) => (a && b ? positive(add(I(a), I(b))) : a || b);
function longitudinal(s, depth, Z, W) {
  const H = sub(depth, s.G),
    D = sub(depth, s.E);
  if (!(H[0] > 0 && D[0] > 0)) return;
  let rate = div(one, H)[0];
  // For each z endpoint and both source limits, bound the slope
  // before integrating. Every intervening z,w pair follows by affinity.
  for (const z of Z)
    for (const side of [-1, 1]) {
      const e = Number(side > 0);
      const room = scale(side, sub(s.emitterZ[e], I(z)));
      if (room[0] < 0) return;
      if (W[e] === z) continue;
      const travel = scale(side, sub(I(W[e]), I(z)));
      if (travel[1] > 0) rate = Math.min(rate, div(I(room[0]), mul(D, I(travel[1])))[0]);
    }
  return rate > 0 ? I(rate) : undefined;
}
function prepare(s, source, target, g, depthIntegral, slab, clear) {
  const { x, y, z, sign, sy, G, gateZ } = s,
    b = target.axis;
  const floor = source.innerBox,
    plane = target.box[b];
  const X = clip(sign > 0 ? floor[x] : neg(floor[x]), [slab.l, slab.h]);
  const W = clip(clear, [gateZ[0][1], gateZ[1][0]]);
  const Z = clip(W, floor[z]);
  if (b === z) {
    if (target.sign > 0) Z[0] = Math.max(Z[0], plane[1]);
    else Z[1] = Math.min(Z[1], plane[0]);
  }
  if ([X, W, Z].some(([l, h]) => l >= h)) return;
  const rate = longitudinal(s, X, Z, W);
  if (!rate) return;
  const box = floor.slice();
  box[y] = source.box[y];
  box[x] = sign > 0 ? X : neg(X);
  box[z] = Z;
  const blockers = g.blocks.filter((o) => !clearBoxFlight(box, target.box, [o]));
  const height = scale(sy, sub(target.box[y], source.box[y]));
  if (height[1] <= 0) return;
  const center = mid(Z),
    variance = div(sq(width(Z)), I(12));
  // Weight the same measure by the receiving cosine numerator.
  // For a perpendicular receiver this tilts the z mean, leaving
  // the second moment about the interval midpoint unchanged.
  const facing =
    b === z ? scale(target.sign, sub(center, plane)) : scale(target.sign, sub(source.box[y], plane));
  if (!(facing[0] > 0)) return;
  const shift = b === z ? div(scale(target.sign, variance), facing) : I(0);
  const offset = sub(mid(W), center);
  const u2 = mul(
    sq(rate),
    add(add(variance, div(sq(width(W)), I(12))), sub(sq(offset), scale(2, mul(offset, shift)))),
  );
  const J = depthIntegral(X[0], X[1], G)?.total;
  if (!(J?.[0][0] > 0)) return;
  const mean = div(J[1], J[0]),
    second = div(J[2], J[0]);
  const metric = add(add(one, u2), div(J[4], J[0]));
  const path2 = add(mul(second, add(one, u2)), div(J[6], J[0]));
  if (![mean, second, metric, path2].every((r) => r.every(Number.isFinite)) || metric[1] < 1 || path2[1] <= 0)
    return;
  const T = I(metric[1]),
    root = sqrt(T);
  const length = add(sqrt(I(path2[1])), scale(s.spill, root));
  const area = mul(width(X), width(Z));
  const mass = mul(mul(J[0], mul(width(Z), mul(rate, width(W)))), facing);
  const optical = div(mul(mass, s.plate(root)), mul(pi, sq(T)));
  const gain = target.color.map((rho, c) => scale(rho, s.coating[c]));
  const loss = I(s.exteriorCap);
  const distance = (r) => Math.max(0, r[0], -r[1]);
  const heightLaw = { axis: y, sign: sy, plane: source.box[y] };
  const centroid = [];
  centroid[x] = scale(sign, add(G, mean));
  centroid[y] = source.box[y];
  centroid[z] = add(center, shift);
  const spread = add(sub(second, sq(mean)), sub(variance, sq(shift)));
  function transferable(stop) {
    let patch = stop;
    if (b !== y) {
      patch = stop.slice();
      patch[y] = clip(stop[y], sy > 0 ? [source.box[y][1], Infinity] : [-Infinity, source.box[y][0]]);
      if (!(patch[y][0] < patch[y][1])) return;
    }
    if (!clearBoxFlight(box, patch, blockers)) {
      const uv = axes.filter((j) => j !== b);
      const masks = blockers.map((o) => possibleFlightEnd(box, patch, o, uv)).filter(Boolean);
      const qbox = patch.map((r) => r.map(exact));
      patch = clearMatteInterior({ axis: b, qbox }, masks, { axis: b });
      if (!patch) return;
      patch[b] = stop[b];
      if (!clearBoxFlight(box, patch, blockers)) return;
    }
    const h = scale(sy, sub(patch[y], source.box[y]));
    if (!(h[1] > 0)) return;
    const shape = finish(patch, heightLaw, centroid, spread, one, I(0));
    if (!shape) return;
    const far = axes.reduce((v, j) => {
      const d = sub(patch[j], shape.center[j]);
      return add(v, sq(I(Math.max(-d[0], d[1]))));
    }, shape.v);
    const near = axes.reduce((v, j) => add(v, sq(I(distance(sub(box[j], patch[j]))))), I(0));
    // Absorb missing exterior power into the amplitude over the whole
    // launch. Cancel the common projected height before a contact limit.
    const byArea = near[0] > 0 ? div(mul(area, facing), mul(pi, sq(I(near[0]))))[1] : Infinity;
    const byAngle = h[0] > 0 ? div(I(b === y ? 1 : 0.5), I(h[0]))[1] : Infinity;
    const price = Math.min(byArea, byAngle);
    if (loss[1] && !Number.isFinite(price)) return;
    const penalty = loss[1] ? mul(scale(price, loss), sq(I(far[1]))) : I(0);
    const path = add(length, sqrt(I(far[1])));
    const power = gain.map((v, c) =>
      positive(mul(v, sub(mul(optical, beerEnclosure(mul(path, s.sigma[c])[1])), penalty))),
    );
    if (power.some((v) => v > 0)) return { ...shape, gain: 1, power };
  }
  return {
    box,
    transferable,
    blockers: blockers.length,
    read(cell) {
      const h = scale(sy, sub(cell[y], source.box[y]));
      if (!(h[0] > 0) || !clearBoxFlight(box, cell, blockers)) return;
      const dx = sub(scale(sign, cell[x]), G),
        dz = sub(cell[z], center);
      const radial = (d, m, v) => add(v, sub(sq(d), scale(2, mul(d, m))));
      const r2 = I(add(sq(h), add(radial(dx, mean, second), radial(dz, shift, variance)))[1]);
      if (!(r2[0] > 0)) return;
      const path = add(length, sqrt(r2));
      const density = div(mul(optical, h), sq(r2));
      const near = axes.reduce((v, j) => add(v, sq(I(distance(sub(box[j], cell[j]))))), I(0));
      const cap = b === y ? 1 : 0.5;
      const pupil =
        near[0] > 0 ? Math.min(cap, div(mul(area, mul(h, facing)), mul(pi, sq(I(near[0]))))[1]) : cap;
      return gain.map((v, c) => {
        const beer = beerEnclosure(mul(path, s.sigma[c])[1]);
        return positive(mul(v, sub(mul(density, beer), scale(pupil, loss))));
      });
    },
  };
}
export function skySheetFlight(source, target, g, depthIntegral) {
  const s = source.skyDonor;
  if (!s || s.y !== source.axis || ![s.y, s.z].includes(target.axis) || !Number.isFinite(s.exteriorCap))
    return;
  const parts = [];
  for (const slab of s.slabs)
    for (const clear of slab.clear) {
      const term = prepare(s, source, target, g, depthIntegral, slab, clear);
      if (term) parts.push(term);
    }
  if (!parts.length) return;
  function lower(cell) {
    const value = zero();
    for (const part of parts) {
      const row = part.read(cell);
      if (row) for (const c of axes) value[c] = sum(value[c], row[c]);
    }
    return value;
  }
  const profile = {
    box: target.box,
    read: lower,
    send(stop, next, domain, color, sigma, work) {
      const rows = [];
      for (const part of parts) {
        const prior = part.transferable(stop);
        if (!prior) continue;
        const row = transportLanding(prior, next, { source: prior.box, target: domain }, color, sigma, work);
        if (row) rows.push(row);
      }
      return mergeLandings(rows, domain, { axis: next.a, sign: next.donorSign, plane: next.plane });
    },
  };
  return { parts, profile, lower, read: (p) => lower(p.map(I)), moments: parts.length, depthTerms: 0 };
}

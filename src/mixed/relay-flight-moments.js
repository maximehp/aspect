// Integrate the same physical relay position in two consecutive flights.
// Input moments belong to actual illuminated donors conditional on their
// shadow inequalities. The final aperture is chosen after this preparation.
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
import { possibleFlightOrigins } from './convex-flight-clearance.js';
import { openIntervals } from './illuminated-diffuse-transfer.js';
const axes = [0, 1, 2],
  zero = I(0),
  one = I(1),
  zeros = () => [zero, zero, zero];
const sub = (a, b) => add(a, [-b[1], -b[0]]),
  sq = (a) => {
    const z = [Math.max(0, a[0], -a[1]), Math.max(-a[0], a[1])];
    return mul(z, z);
  };
const dot = (a, b) => a.reduce((v, q, j) => add(v, mul(q, b[j])), zero);
const norm = (v) => v.reduce((a, q) => add(a, sq(q)), zero);
const fresh = () => ({ mass: zero, first: zeros(), second: zero });
function clearRectangles(box, [x, z], masks, visit) {
  const cuts = [
    ...new Set([
      box[x][0],
      box[x][1],
      ...masks.flatMap((r) => r[0]).filter((v) => v > box[x][0] && v < box[x][1]),
    ]),
  ].sort((a, b) => a - b);
  for (let i = 1; i < cuts.length; i++) {
    const lo = cuts[i - 1],
      hi = cuts[i],
      holes = masks.filter(([r]) => r[0] < hi && r[1] > lo).map(([, r]) => r);
    for (const open of openIntervals(...box[z], holes))
      visit(box.map((q, j) => (j === x ? [lo, hi] : j === z ? open : q)));
  }
}
export function relayFlightMoments(side, lamps, sigma) {
  if (!side.within) return;
  const groups = new Map();
  let domain;
  for (const { t, into, W } of lamps) {
    if (!into.length || t.d?.axis === undefined) continue;
    domain ??= t.d;
    for (const { op } of into) {
      const { origin, donor, fixed, conditional } = op.areaMoments,
        plane = I(donor.qbox[donor.axis][0]);
      for (const { masks, sums } of [{ masks: [], sums: fixed }, ...conditional]) {
        if (!sums.some((m, c) => m.mass[0] > 0 && W[c] && side.color[c])) continue;
        const key = JSON.stringify([origin, donor.axis, donor.sign, plane, masks]);
        let group = groups.get(key);
        if (!group) {
          group = { origin, axis: donor.axis, sign: donor.sign, plane, masks, rows: axes.map(fresh) };
          groups.set(key, group);
        }
        for (const c of axes) {
          const m = sums[c],
            q = group.rows[c];
          if (!W[c] || !side.color[c] || m.mass[0] <= 0) continue;
          const w = div(mul(I(W[c]), I(side.color[c])), pi);
          q.mass = add(q.mass, mul(w, m.mass));
          q.second = add(q.second, mul(w, m.second));
          q.first = q.first.map((v, j) => add(v, mul(w, m.first[j])));
        }
      }
    }
  }
  if (!groups.size) return;
  const a = domain.axis,
    tangent = axes.filter((j) => j !== a),
    base = domain.innerBox.map((v, j) => (j === a ? side.geom.origin[j] : v));
  const families = [...groups.values()]
    .map((g) => {
      const box = base.map((q) => q.slice());
      if (a !== g.axis) {
        const u = box[g.axis];
        if (g.sign > 0) u[0] = Math.max(u[0], g.plane[1]);
        else u[1] = Math.min(u[1], g.plane[0]);
      }
      return {
        ...g,
        box,
        rows: g.rows.map((q) =>
          q.mass[0] > 0
            ? { mass: q.mass, mean: q.first.map((v) => div(v, q.mass)), second: div(q.second, q.mass) }
            : undefined,
        ),
      };
    })
    .filter((g) => tangent.every((j) => g.box[j][1] > g.box[j][0]));
  function collect({ target, centre, radius, receiver, transmit, exclude }, blocks) {
    const H = dot(
      side.unit,
      centre.map((v, j) => sub(v, side.geom.origin[j])),
    );
    if (H[0] <= 0) return [0, 0, 0];
    const screens = blocks.map((b) => possibleFlightOrigins(base, target, b, tangent)).filter(Boolean);
    const result = [0, 0, 0];
    for (const g of families) {
      const output = axes.map(() => ({ mass: zero, d1: zero, d2: zero }));
      clearRectangles(g.box, tangent, [...g.masks, ...screens], (Y) => {
        if (domain.sealed?.contains(Y) || exclude?.(Y)) return;
        const widths = Y.map((q, j) => (j === a ? zero : sub(I(q[1]), I(q[0]))));
        const area = mul(widths[tangent[0]], widths[tangent[1]]);
        const P = Y.map((q, j) => (j === a ? side.geom.origin[j] : mul(I(0.5), add(I(q[0]), I(q[1])))));
        const h = mul(I(g.sign), sub(P[g.axis], g.plane));
        if (h[0] <= 0) return;
        const V = widths.map((w) => div(sq(w), I(12))),
          Vsum = V.reduce(add, zero);
        const offset = P.map((q, j) => sub(q, g.origin[j])),
          out = P.map((q, j) => sub(q, centre[j]));
        const k = receiver ? dot(receiver, out) : one;
        let T = 1;
        if (receiver) {
          const hull = Y.map((q, j) => sub(q, centre[j])),
            near = dot(receiver, hull)[0];
          if (near <= 0) return;
          T = transmit(Math.min(1, div(I(near), sqrt(norm(hull)))[0]));
          if (!T) return;
        }
        const alphaBeta = receiver ? mul(I(g.sign), receiver[g.axis]) : zero;
        const joint = add(mul(h, k), mul(alphaBeta, V[g.axis]));
        if (joint[0] <= 0) return;
        const shift = V.map((v, j) =>
          div(
            mul(v, add(receiver ? mul(h, receiver[j]) : zero, j === g.axis ? mul(I(g.sign), k) : zero)),
            joint,
          ),
        );
        // E(|Z|² Z_j²) - E|Z|² E(Z_j²) = 4 Var(Z_j)²/5
        // for a uniform rectangle centred at Z=0.
        const variance = add(Vsum, div(mul(I(4), mul(alphaBeta, sq(V[g.axis]))), mul(I(5), joint)));
        const second = add(norm(offset), add(mul(I(2), dot(offset, shift)), variance));
        const d2 = add(norm(out), add(mul(I(2), dot(out, shift)), variance));
        const mean = offset.map((q, j) => add(q, shift[j])),
          weight = mul(I(T), mul(area, joint));
        for (const c of axes) {
          const q = g.rows[c];
          if (!q) continue;
          const d1 = sub(add(q.second, second), mul(I(2), dot(q.mean, mean)));
          const mass = mul(q.mass, weight),
            v = output[c];
          v.mass = add(v.mass, mass);
          v.d1 = add(v.d1, mul(mass, d1));
          v.d2 = add(v.d2, mul(mass, d2));
        }
      });
      for (const c of axes) {
        const { mass, d1, d2 } = output[c];
        if (mass[0] <= 0) continue;
        const X = I(div(d1, mass)[1]),
          Y = I(div(d2, mass)[1]);
        if (!(X[0] > 0 && Y[0] > 0)) continue;
        const s = sqrt(X),
          t = sqrt(Y),
          beer = beerEnclosure(mul(sigma[c], add(s, t))[1]);
        const weight = radius ? mul(pi, sq(I(radius))) : div(one, pi);
        const den = mul(sq(X), mul(Y, radius ? t : Y));
        const contribution = div(mul(weight, mul(H, mul(beer, mass))), den)[0];
        if (contribution > 0)
          result[c] = result[c] ? Math.max(0, add(I(result[c]), I(contribution))[0]) : contribution;
      }
    }
    return result;
  }
  return { collect, groups: families.length };
}

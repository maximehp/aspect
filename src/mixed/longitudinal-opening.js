import { movingOpening } from './moving-opening.js';
// Perpendicular Lambertian sheets. A moving fractional exposure can vary
// along donor depth x rather than along the common lateral coordinate z.
// Under x*exposure(x) and wall height y times the next projected height,
// Jensen leaves the full lateral kernel 1/(V+(z-Z)^2)^2, V=E(x²+y²).
// Cauchy bounds mean squared Beer length under the TRUE inverse-fourth
// density by sqrt(unweighted mass / retained mass).
import { reciprocalDrive, reciprocalOpening } from './reciprocal-opening.js';
import { finish, dominance } from './spatial-landing.js';
import {
  logRatio,
  interval as I,
  add,
  mul,
  div,
  sqrt,
  pi,
  tightAngle,
  beerEnclosure,
} from '../elementary-interval.js';
const O = I(0),
  neg = ([l, h]) => [-h, -l],
  sub = (a, b) => add(a, neg(b)),
  scale = (a, k) => mul(a, I(k));
const diff = ([l, h]) => sub(I(h), I(l)),
  clip = ([l, h], [a, b]) => [Math.max(l, a), Math.min(h, b)];
const sq = (x) => mul(x, x);
const positive = (x) => (x[0] > 0 && Number.isFinite(x[0]) ? x[0] : 0);
function price(row, k, volume, sigma) {
  if (!(k > 0)) return [0, 0, 0];
  const length = sqrt(sqrt(div(volume, I(k))));
  return row.power.map((p, c) => positive(mul(scale(p, k), beerEnclosure(mul(sigma[c], length)[1]))));
}
// For the angle between (r,a) and (r,b), theta in [0,pi], use
// theta >= 2 sin(theta/2). All operations enclose their real operands.
function line(z, Z, v, r) {
  const [a, b] = z.map((t) => sub(I(t), I(Z))),
    p = add(v, sq(a)),
    q = add(v, sq(b));
  const cos = div(add(v, mul(a, b)), sqrt(mul(p, q)));
  const angle = sqrt(scale(sub(I(1), cos), 2));
  return div(add(sub(div(b, q), div(a, p)), div(angle, r)), scale(v, 2));
}
// F''(u)=1/(v+u²)^2. For affine lateral projection integrate by parts
// once more using G'=F. All four terms refer to the same physical cut.
function rectangle(z, Z, v, intercept, slope) {
  const r = sqrt(v),
    den = scale(mul(v, r), 2);
  let sum = O;
  for (const i of [0, 1])
    for (const j of [0, 1]) {
      const t = I(Z[i]),
        u = sub(t, I(z[j])),
        a = tightAngle(div(u, r));
      let term = mul(add(intercept, scale(t, slope)), mul(u, a));
      if (slope) term = sub(term, scale(sub(mul(add(v, sq(u)), a), mul(r, u)), slope / 2));
      sum = i === j ? sub(sum, term) : add(sum, term);
    }
  return div(sum, den);
}
function vertical(l, h, a, b) {
  // Integrate y*(a+b*y) and y³*(a+b*y).
  const p = [I(1)],
    q = [I(1)];
  for (let i = 1; i <= 5; i++) {
    p.push(mul(p[i - 1], l));
    q.push(mul(q[i - 1], h));
  }
  const m = (i) => div(sub(q[i], p[i]), I(i));
  const f = (i) => add(mul(a, m(i)), scale(m(i + 1), b));
  return [f(2), f(4), f(3)];
}
// F, G and J are successive primitives, F''=K. Endpoint differences
// of F, T F-G, T² F-2T G+2J give three moments of the SAME kernel.
// The additive log(v) constant in J cancels in the four corners.
function lateral(z, Z, v) {
  const r = sqrt(v),
    den = scale(mul(v, r), 2),
    out = [O, O, O];
  for (const i of [0, 1])
    for (const j of [0, 1]) {
      const t = I(Z[i]),
        u = sub(t, I(z[j])),
        a = tightAngle(div(u, r));
      const q = [Math.max(0, sq(u)[0]), sq(u)[1]],
        F = mul(u, a);
      const G = scale(sub(mul(add(v, q), a), mul(r, u)), 0.5);
      const J = div(
        sub(mul(F, add(q, scale(v, 3))), mul(r, add(scale(q, 2), mul(v, logRatio(v, add(v, q), q))))),
        I(6),
      );
      const values = [F, sub(mul(t, F), G), add(mul(sq(t), F), scale(sub(J, mul(t, G)), 2))];
      for (let k = 0; k < 3; k++) out[k] = (i === j ? sub : add)(out[k], values[k]);
    }
  return out.map((x) => div(x, den));
}
export function longitudinalParts(g, edge, rows, color, uniform = []) {
  if (g.a === g.b) return;
  const k = 3 - g.a - g.b,
    parts = [];
  for (const row of [...rows, ...uniform]) {
    if (row.x !== undefined && row.x !== g.b) continue;
    const range = clip(row.box[g.b], edge.source[g.b]),
      z = clip(row.box[k], edge.source[k]);
    if (range[0] >= range[1] || z[0] >= z[1]) continue;
    const w = diff(range);
    const m =
      row.x === undefined
        ? [w, scale(sq(w), 0.5), div(mul(sq(w), w), I(3)), scale(sq(sq(w)), 0.25)]
        : range.every((x, i) => x === row.box[g.b][i])
          ? row.moments
          : row.restrict?.(range);
    if (!m || m.length < 4) continue;
    const a = scale(sub(I(range[0]), g.targetBox[g.b]), g.sign);
    const nearest = range[+(g.sign < 0)];
    if (
      scale(sub(I(nearest), g.targetBox[g.b]), g.sign)[0] < 0 &&
      !g.targetBox[g.b].every((x) => x === nearest)
    )
      continue;
    const f = [0, 1, 2].map((i) => add(mul(a, m[i]), scale(m[i + 1], g.sign)));
    if (!positive(f[0])) continue;
    const depth = div(add(add(mul(sq(a), f[0]), scale(mul(a, f[1]), 2 * g.sign)), f[2]), f[0]);
    if (!(depth[0] > 0 && Number.isFinite(depth[1]))) continue;
    const power = color.map((v, c) => div(mul(f[0], scale(I(v), row.unit[c])), pi));
    parts.push({ key: row, range, z, depth, power });
  }
  return parts;
}
export function longitudinalOpening(g, edge, rows, color, sigma, work, uniform = []) {
  if (g.a === g.b) return;
  const k = 3 - g.a - g.b,
    parts = longitudinalParts(g, edge, rows, color, uniform);
  let drive;
  const targetBox = edge.target;
  const swept = parts.filter((p) => p.key.x !== undefined);
  if (!parts.length) return;
  work.longitudinal = (work.longitudinal ?? 0) + parts.length;
  const height = (t) => scale(sub(I(t), g.plane), g.donorSign);
  return {
    read(cell, counts, bySource) {
      if (!swept.length || !targetBox.every(([l, h], j) => j === g.b || (cell[j][0] >= l && cell[j][1] <= h)))
        return;
      const Y = scale(sub(cell[g.a], g.plane), g.donorSign);
      if (!positive(Y)) return;
      for (const row of swept) {
        const v = I(add(row.depth, sq(Y))[1]),
          r = sqrt(v);
        // Even decreasing kernel convolved with an interval is unimodal.
        const [l, h] = cell[k],
          a = positive(line(row.z, l, v, r)),
          b = l === h ? a : positive(line(row.z, h, v, r));
        const q = price(row, Math.min(a, b), diff(row.z), sigma);
        for (let c = 0; c < 3; c++) bySource.take(row.key, c, scale(Y, q[c]));
        if (counts) counts.longitudinal = (counts.longitudinal ?? 0) + 1;
      }
    },
    // Joint Jensen on both squared lengths conditional on z,Z.
    // Then tilt by K, keep its true lateral moments through the next
    // reflection, and use Cauchy for first-leg Beer under this tilt.
    onward(box, next, target, color, counts, cache = new Map(), alternatives) {
      if (next.b !== g.a || next.a !== g.b) return;
      const Z = clip(box[k], targetBox[k]),
        Y = clip(box[g.a], targetBox[g.a]);
      if (Z[0] >= Z[1] || Y[0] >= Y[1]) return;
      const l = height(Y[+(g.donorSign < 0)]),
        h = height(Y[+(g.donorSign > 0)]);
      if (l[0] < 0 && !g.plane.every((x) => x === Y[+(g.donorSign < 0)])) return;
      const near = Y[+(next.sign < 0)],
        plane = next.targetBox[next.b];
      if (scale(sub(I(near), plane), next.sign)[0] < 0 && !plane.every((x) => x === near)) return;
      if (
        alternatives &&
        plane.every((t, i) => t === g.plane[i]) &&
        plane[0] === plane[1] &&
        next.sign === g.donorSign
      ) {
        if (!drive) {
          drive = reciprocalDrive(parts);
          counts.reverseDonors = (counts.reverseDonors ?? 0) + parts.length;
        }
        const law = reciprocalOpening(drive, [l, h], Z, next, target, color, sigma, counts, cache);
        if (law) alternatives.push(law);
        const moving = movingOpening(drive, [l, h], Z, next, target, color, sigma, counts, cache);
        if (moving) alternatives.push(moving);
      }
      const [m, n, y] = vertical(l, h, scale(sub(g.plane, plane), next.sign), next.sign * g.donorSign);
      if (!positive(m)) return;
      const V = div(n, m),
        H = div(y, m),
        totals = color.map(() => [O, O, O]);
      for (const row of parts) {
        const v = I(add(row.depth, V)[1]),
          key = [...row.z, ...Z, v[0]].join(',');
        let q = cache.get(key);
        if (!q) {
          q = lateral(row.z, Z, v);
          cache.set(key, q);
          counts.lateralTransfers = (counts.lateralTransfers ?? 0) + 1;
        } else counts.sharedLateral = (counts.sharedLateral ?? 0) + 1;
        if (!positive(q[0])) continue;
        const length = sqrt(sqrt(div(mul(diff(row.z), diff(Z)), q[0])));
        for (let c = 0; c < 3; c++) {
          const power = mul(mul(row.power[c], m), beerEnclosure(mul(sigma[c], length)[1]));
          // Jensen acts on the sum of the two log attenuations under
          // this row’s K tilt. Only then may rows mix for the second
          // inverse-square-distance comparison by convexity.
          const w = I(positive(power));
          if (w[0]) for (let j = 0; j < 3; j++) totals[c][j] = add(totals[c][j], mul(w, q[j]));
        }
      }
      const h2 = { axis: next.a, sign: next.donorSign, plane: next.plane };
      const laws = totals.map(([m, t, q], c) => {
        if (!positive(m) || !color[c]) return;
        const mean = box.slice(),
          z = div(t, m);
        mean[k] = z;
        mean[g.a] = add(g.plane, scale(H, g.donorSign));
        mean[g.b] = next.plane;
        const variance = add(sub(V, sq(H)), sub(div(q, m), sq(z)));
        return finish(target, h2, mean, variance, div(scale(m, color[c]), pi), sigma[c]);
      });
      const first = laws.find(Boolean);
      if (!first) return;
      const shape = { ...first, gain: 1 };
      return { ...shape, power: laws.map((f) => (f === first ? f.gain : (dominance(shape, f) ?? 0))) };
    },
    area(box, projection, counts, bySource) {
      if (!swept.length) return;
      const Z = clip(box[k], targetBox[k]),
        Y = clip(box[g.a], targetBox[g.a]);
      if (Z[0] >= Z[1] || Y[0] >= Y[1]) return;
      const l = height(Y[+(g.donorSign < 0)]),
        h = height(Y[+(g.donorSign > 0)]);
      if (l[0] < 0 && !g.plane.every((x) => x === Y[+(g.donorSign < 0)])) return;
      let a = I(1),
        b = 0,
        d = I(1),
        e = 0;
      if (projection) {
        const { b: j, sign, targetBox } = projection;
        const span = j === k ? Z : j === g.a ? Y : g.targetBox[j],
          near = span[+(sign < 0)];
        if (scale(sub(I(near), targetBox[j]), sign)[0] < 0 && !targetBox[j].every((x) => x === near)) return;
        if (j === k) {
          d = scale(targetBox[j], -sign);
          e = sign;
        } else if (j === g.a) {
          a = scale(sub(g.plane, targetBox[j]), sign);
          b = sign * g.donorSign;
        } else a = scale(sub(g.targetBox[j], targetBox[j]), sign);
      }
      const [m, n] = vertical(l, h, a, b);
      if (!positive(m)) return;
      const V = div(n, m),
        width = mul(diff(Z), add(d, scale(add(I(Z[0]), I(Z[1])), e / 2)));
      for (const row of swept) {
        const v = I(add(row.depth, V)[1]),
          mass = rectangle(row.z, Z, v, d, e);
        const q = price(row, positive(mass), mul(diff(row.z), width), sigma);
        for (let c = 0; c < 3; c++) bySource.take(row.key, c, scale(m, q[c]));
        counts.longitudinal = (counts.longitudinal ?? 0) + 1;
      }
    },
  };
}

// A positive parabolic half disk across perpendicular diffuse faces.
// Normalized depth h, lateral displacement t. Keep the finite contact
// limit. A missing source strip is charged through every return.
import {
  interval as I,
  add,
  mul,
  div,
  sqrt,
  pi,
  tightAngle,
  logRatio,
  beerEnclosure,
} from '../elementary-interval.js';
import { finish, dominance } from './spatial-landing.js';
import { subQ } from '../authored-scalar.js';
import { openIntervals } from './illuminated-diffuse-transfer.js';
const one = I(1),
  zero = I(0),
  half = I(0.5),
  rgb = [0, 1, 2];
const sub = (a, b) => add(a, [-b[1], -b[0]]),
  scale = (a, t) => mul(a, I(t)),
  abs = ([a, b]) => [Math.max(0, a, -b), Math.max(-a, b)],
  sq = (x) => mul(abs(x), abs(x));
const low = (a) => (Number.isFinite(a[0]) ? Math.max(0, a[0]) : 0);
// log(((1+t)^2+h^2)/((1-t)^2+h^2))/t decreases with h.
// At t=0 use log(1+x)/x between 1/(1+x) and 1.
export function capMass(h, t) {
  t = abs(t);
  if (!(h[0] > 0)) return [0, 0.5];
  const H = sq(h),
    T = sq(t),
    a = add(sub(one, T), H);
  const near = add(H, sq(sub(one, t))),
    far = add(H, sq(add(one, t)));
  const log = t[0] > 0 ? div(logRatio(near, far, scale(t, 4)), t) : [div(I(4), far)[0], div(I(4), near)[1]];
  const angle = add(tightAngle(div(sub(one, t), h)), tightAngle(div(add(one, t), h)));
  const result = div(
    add(mul(add(a, scale(H, 2)), angle), mul(h, sub(mul(sub(T, scale(a, 0.5)), log), I(4)))),
    scale(pi, 2),
  );
  return result.every(Number.isFinite) ? [low(result), Math.min(0.5, Math.max(0, result[1]))] : [0, 0.5];
}
// F(sqrt(v),0) is convex in v by dilation of the angular measure.
// Any tangent nonnegative at v=1 certifies its intercept times (1-v).
function renewal() {
  const u = I(0.661),
    v = sq(u),
    theta = tightAngle(div(one, u));
  const derivative = div(
    sub(sub(scale(mul(u, theta), 6), div(add(one, scale(v, 3)), add(one, v))), I(3)),
    scale(mul(u, pi), 2),
  );
  const f = capMass(u, zero);
  return add(f, mul(derivative, sub(one, v)))[0] >= 0 ? low(sub(f, mul(v, derivative))) : 0;
}
export const capRate = renewal();
// Unit amplitude on the first disk, absent below depth gap. Interior
// attenuation on either leg is at least exp(-sigma*2R). The indicator
// of the missing strip is <= gap/h. The infinite wedge maps 1/h to
// 1/(2h), hence the price below covers even re-entry into that strip.
export function capPair(gap, radius, rhoA, rhoB, sigma) {
  const delta = div(I(gap), I(radius)),
    d = sq(delta),
    r = sqrt(sub(one, d));
  const survival = beerEnclosure(mul(sigma, scale(I(radius), 2))[1]);
  const q = scale(mul(I(rhoA), I(rhoB)), 0.25);
  const loop = mul(scale(q, 4), sq(scale(survival, capRate)));
  const upper = div(one, sub(one, q)),
    lower = div(one, sub(one, loop));
  const extra = div(q, sub(one, q));
  // Uniform defect of the trial (truncated drive, first attenuated
  // lower). The positive two-face norm matrix propagates this through
  // every subsequent crossing of this pair only.
  const defectA = mul(q, survival);
  const defectB = mul(scale(I(rhoB), 0.5), sub(one, survival));
  const residual = {
    defect: [defectA[1], defectB[1]],
    propagated: [
      mul(upper, add(defectA, mul(scale(I(rhoA), 0.5), defectB)))[1],
      mul(upper, add(defectB, mul(scale(I(rhoB), 0.5), defectA)))[1],
    ],
  };
  // Infinite-edge trace. The missing strip has weight <= delta/h.
  // A square-root modulus controls finite lateral escape and Beer loss.
  const trace = mul(upper, scale(I(rhoB), 0.5));
  const L = add(I(1.6), scale(sqrt(mul(sigma, I(radius))), 1.63));
  const dA = add(upper, scale(mul(trace, L), rhoA));
  const dB = add(trace, scale(mul(upper, L), rhoB));
  const den = sub(one, mul(I(rhoA), I(rhoB)));
  const B = den[0] > 0 ? div(add(dB, scale(dA, rhoB)), den)[1] : Infinity;
  const gain = scale(mul(survival, lower), rhoB);
  const loss = mul(trace, delta);
  const slope = div(I(4), pi);
  // After symmetrizing the lateral displacement, the angular loss
  // relative to g/2 is at most integral min(1,h²r²) 2/(pi r²) dr.
  function cheap(h, t) {
    const g = sub(one, sq(t)),
      price = div(loss, h);
    const edge = sub(scale(g, 0.5), mul(slope, h)),
      bulk = scale(sub(g, sq(h)), capRate);
    const f = mul(gain, I(Math.max(0, edge[0], bulk[0])));
    const near = Number.isFinite(B) ? low(sub(mul(trace, g), scale(sqrt(h), B))) : 0;
    return low(sub(I(Math.max(near, f[0])), price));
  }
  return {
    residual,
    delta,
    r,
    survival,
    loop,
    upper,
    gain,
    loss,
    cheap,
    read(h, t, whole, trimmed) {
      const first = mul(I(rhoB), mul(survival, trimmed));
      const missed = mul(scale(I(rhoB), 0.5), mul(div(delta, h), upper));
      const all = sub(mul(mul(I(rhoB), survival), mul(whole, lower)), missed);
      let lo = Math.max(low(first), low(all)),
        hi = mul(I(rhoB), add(trimmed, scale(extra, 0.5)))[1];
      if (Number.isFinite(B)) {
        const g = mul(trace, sub(one, sq(t)));
        const error = add(scale(sqrt(h), B), mul(trace, div(delta, h)));
        lo = Math.max(lo, low(sub(g, error)));
        hi = Math.min(hi, add(g, error)[1]);
      }
      return [lo, hi];
    },
  };
}
export function capGeometry(h, t, g) {
  const whole = capMass(h, t);
  if (!g.delta[1]) return [whole, whole];
  const H = sqrt(add(sq(h), sq(g.delta)));
  const factor = mul(div(h, H), sq(g.r));
  const F = capMass(div(H, g.r), div(t, g.r));
  return [whole, mul(factor, F)];
}
const signed = (r, p, s) => scale(sub(r, p), s);
// Only exact common edges qualify. The drive may stop short of that
// edge. Use the gap theorem rather than filling it by extrapolation.
export function seamCap(a, b, blocks, source, rhoA, rhoB, sigma, work) {
  const i = a.axis,
    j = b.axis,
    k = 3 - i - j;
  if (
    !rgb.includes(i) ||
    !rgb.includes(j) ||
    i === j ||
    !a.qbox ||
    !b.qbox ||
    !rhoA.concat(rhoB).every((x) => x >= 0 && x <= 1)
  )
    return;
  work.perpendicular++;
  if (subQ(a.qbox[j][+(b.sign < 0)], b.qbox[j][0]).n || subQ(b.qbox[i][+(a.sign < 0)], a.qbox[i][0]).n)
    return;
  work.contact++;
  const A = I(a.qbox[i][0]),
    B = I(b.qbox[j][0]);
  const common = [
    Math.max(source.box[k][0], I(b.qbox[k][0])[1]),
    Math.min(source.box[k][1], I(b.qbox[k][1])[0]),
  ];
  if (!(common[1] > common[0])) return;
  const receiver = signed(I(b.qbox[i][+(a.sign > 0)]), A, a.sign);
  const reach = Math.min(signed(I(source.box[j][+(b.sign > 0)]), B, b.sign)[0], receiver[0]);
  const masks = [];
  for (const o of blocks) {
    const x = signed(o[i], A, a.sign),
      y = signed(o[j], B, b.sign);
    if (x[1] <= 0 || y[1] <= 0) continue;
    // All contact chords obey depthA+depthB <= radius.
    const near = add(I(Math.max(0, x[0])), I(Math.max(0, y[0])))[0];
    masks.push({ near, span: o[k] });
  }
  let radius = 0,
    center;
  for (const D of [reach, ...masks.map((m) => m.near).filter((v) => v > 0 && v < reach)]) {
    for (const [l, h] of openIntervals(
      ...common,
      masks.filter((m) => m.near < D).map((m) => m.span),
    )) {
      const c = l / 2 + h / 2,
        R = Math.min(scale(I(D), 1)[0], sub(I(c), I(l))[0], sub(I(h), I(c))[0]);
      if (R > radius) {
        radius = R;
        center = c;
      }
    }
  }
  if (!(radius > 0)) return;
  const patch = source.box.slice(),
    side = +(b.sign < 0);
  const end = add(B, I(b.sign * radius));
  patch[j] = patch[j].slice();
  patch[j][1 - side] = end[1 - side];
  patch[k] = [sub(I(center), I(radius))[0], add(I(center), I(radius))[1]];
  patch[k] = [Math.max(patch[k][0], source.box[k][0]), Math.min(patch[k][1], source.box[k][1])];
  const gap = Math.max(0, signed(I(patch[j][side]), B, b.sign)[1]);
  if (
    !(
      gap < radius &&
      patch[j][0] < patch[j][1] &&
      patch[j][0] >= source.box[j][0] &&
      patch[j][1] <= source.box[j][1]
    )
  )
    return;
  work.clear++;
  const power = source.read(patch, work);
  if (!power.some((v) => v > 0)) return;
  work.positive++;
  const channels = rgb.map((c) => capPair(gap, radius, rhoA[c], rhoB[c], sigma[c]));
  function bounds(cell, counts) {
    const h = div(signed(cell[i], A, a.sign), I(radius)),
      t = div(sub(cell[k], I(center)), I(radius));
    if (!(h[0] > 0 && add(sq(h), sq(t))[1] <= 1)) return;
    if (counts) counts.capReads = (counts.capReads ?? 0) + 1;
    const [whole, trimmed] = capGeometry(h, t, channels[0]);
    return channels.map((q, c) => mul(I(power[c]), q.read(h, t, whole, trimmed)));
  }
  const R = I(radius),
    C = I(center);
  const box = b.box.slice();
  box[k] = [sub(C, R)[0], add(C, R)[1]];
  box[i] = a.sign > 0 ? [A[0], add(A, R)[1]] : [sub(A, R)[0], A[1]];
  function read(cell, counts) {
    const h = div(signed(cell[i], A, a.sign), R),
      t = div(sub(cell[k], C), R);
    if (!(h[0] > 0 && add(sq(h), sq(t))[1] <= 1)) return [0, 0, 0];
    if (counts) counts.capReads = (counts.capReads ?? 0) + 1;
    return channels.map((q, c) => low(scale(I(q.cheap(h, t)), power[c])));
  }
  // The same parabolic lower survives any next rectangular opening.
  // Restrict to a square inside the disk and charge the strip at
  // its nearest depth. Keep the remaining quadratic under the integral.
  function send(source, next, destination, color, extinction, counts = {}) {
    const w = scale(R, 0.69),
      start = scale(R, sqrt(channels[0].delta)[1]);
    const inner = source.slice();
    const left = add(A, scale(a.sign > 0 ? start : w, a.sign));
    const right = add(A, scale(a.sign > 0 ? w : start, a.sign));
    inner[i] = [Math.max(source[i][0], left[1]), Math.min(source[i][1], right[0])];
    inner[k] = [Math.max(source[k][0], sub(C, w)[1]), Math.min(source[k][1], add(C, w)[0])];
    if ([i, k].some((d) => inner[d][0] >= inner[d][1])) return;
    const H = div(signed(inner[i], A, a.sign), R),
      T = div(sub(inner[k], C), R);
    if (!(H[0] > 0)) return;
    const min = sub(one, add(sq(H), sq(T)));
    if (!(min[0] > 0)) return;
    // Factor the common nonnegative parabola from all channels.
    const weights = channels.map((q, c) =>
      low(scale(sub(scale(q.gain, capRate), div(q.loss, mul(I(H[0]), min))), power[c])),
    );
    if (!weights.some(Boolean)) return;
    const m = parabolicMoments(inner, i, k, A, C, R, next);
    if (!m) return;
    counts.capMoments = (counts.capMoments ?? 0) + 1;
    const height = { axis: next.a, sign: next.donorSign, plane: next.plane };
    const laws = weights.map((v, c) =>
      finish(
        destination,
        height,
        m.mean,
        m.variance,
        div(scale(scale(m.mass, v), color[c]), pi),
        extinction[c],
      ),
    );
    const first = laws.find(Boolean);
    if (!first) return;
    const common = { ...first, gain: 1 };
    return {
      ...common,
      power: laws.map((q) => (!q ? 0 : q === first ? q.gain : (dominance(common, q) ?? 0))),
    };
  }
  return { radius, center, gap, patch, power, channels, bounds, box, read, send };
}
// Integrate the product of a quadratic cap and the next receiver cosine
// numerator. Central coordinates avoid subtracting large world moments.
function parabolicMoments(box, i, k, A, C, R, next) {
  const j = next.b,
    plane = next.targetBox[j],
    S = next.sign;
  if (signed(box[j], plane, S)[0] < 0) return;
  const mid = box.map(([l, h]) => scale(add(I(l), I(h)), 0.5));
  const width = box.map(([l, h]) => sub(I(h), I(l)));
  const base = signed(mid[j], plane, S);
  function axis(d, origin) {
    const offset = sub(mid[d], origin),
      w = scale(width[d], 0.5);
    const raw = (n) =>
      n % 2
        ? zero
        : div(
            Array.from({ length: n }).reduce((x) => mul(x, w), one),
            I(n + 1),
          );
    const moment = (n) => add(mul(baseForAxis, raw(n)), d === j ? scale(raw(n + 1), S) : zero);
    const baseForAxis = d === j || (j === next.a && d === i) ? base : one;
    return [0, 1, 2].map((n) => {
      const v = moment(n);
      return [
        v,
        div(add(add(mul(sq(offset), v), scale(mul(offset, moment(n + 1)), 2)), moment(n + 2)), sq(R)),
      ];
    });
  }
  const X = axis(i, A),
    Z = axis(k, C);
  const M = (p, q) => sub(mul(sub(X[p][0], X[p][1]), Z[q][0]), mul(X[p][0], Z[q][1]));
  const mass = M(0, 0);
  if (!(mass[0] > 0)) return;
  const x = div(M(1, 0), mass),
    z = div(M(0, 1), mass),
    mean = mid.slice();
  mean[next.a] = next.plane;
  mean[i] = add(mid[i], x);
  mean[k] = add(mid[k], z);
  return {
    mean,
    mass: mul(mass, mul(width[i], width[k])),
    variance: sub(div(add(M(2, 0), M(0, 2)), mass), add(sq(x), sq(z))),
  };
}

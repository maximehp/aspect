// Push the physical landing H(x) A/(v+|x-m|²)² into a clear gas
// region. Carry the exact solid-angle distribution up to the moments
// needed for a single joint Jensen comparison. No near-height cutoff.
import {
  interval as I,
  add,
  mul,
  div,
  sqrt,
  angle,
  pi,
  logRatio,
  beerEnclosure,
} from '../elementary-interval.js';
import { exact, addQ, subQ } from '../authored-scalar.js';
import { finish } from './spatial-landing.js';
import { minimumBoxScatter } from './box-flight-mass.js';
import { returningFlightDisks } from './returning-flight-disks.js';
import { jointAirResidence } from './joint-air-residence.js';
import { clearBoxFlight } from './convex-flight-clearance.js';
const axes = [0, 1, 2],
  zero = I(0),
  one = I(1);
const neg = (x) => [-x[1], -x[0]],
  sub = (x, y) => add(x, neg(y)),
  scale = (x, k) => mul(x, I(k));
const sq = ([l, h]) => {
  const a = I(Math.max(0, l, -h)),
    b = I(Math.max(-l, h));
  return [Math.max(0, mul(a, a)[0]), mul(b, b)[1]];
};
const sum = (...a) => a.reduce(add);
const valid = (b) =>
  Array.isArray(b) &&
  b.length === 3 &&
  b.every((q) => Array.isArray(q) && q.length === 2 && q.every(Number.isFinite) && q[1] >= q[0]);
const inside = (a, b) => a.every(([l, h], j) => l >= b[j][0] && h <= b[j][1]);
function asinh(t, d) {
  function at(x) {
    if (x === 0) return zero;
    const a = I(Math.abs(x)),
      r = div(add(a, sqrt(add(sq(a), sq(d)))), d);
    if (!Number.isFinite(r[1])) return [-Infinity, Infinity];
    const u = [Math.max(1, r[0]), Math.max(1, r[1])];
    const y = logRatio(one, u, sub(u, one));
    return x > 0 ? y : neg(y);
  }
  return [at(t[0])[0], at(t[1])[1]];
}
// Plane coordinates relative to the point's perpendicular foot.
// J=integral r^-3, V=integral r^-1. Derivatives of 1/r and
// div(x/r)=1/r+h²/r³ give every needed moment on four physical edges.
export function landingMoments(box, k, P, h) {
  if (!(h[0] > 0)) return;
  const uv = axes.filter((i) => i !== k),
    h2 = sq(h);
  const ends = box.map((r, j) => r.map((x) => sub(I(x), P[j])));
  let omega = zero,
    V = zero;
  const J1 = axes.map(() => zero),
    V1 = axes.map(() => zero),
    J2 = axes.map(() => axes.map(() => zero));
  for (const i of uv)
    for (const t of [0, 1]) {
      const j = uv.find((a) => a !== i),
        x = ends[i][t],
        s = t ? 1 : -1,
        [a, b] = ends[j],
        D = add(h2, sq(x)),
        d = sqrt(D);
      if (!(d[0] > 0)) return;
      const A = sqrt(add(D, sq(a))),
        B = sqrt(add(D, sq(b)));
      if (i === uv[0]) {
        const corner = (y, r) => angle(div(mul(x, y), mul(h, r)));
        omega = add(omega, scale(sub(corner(b, B), corner(a, A)), s));
      }
      const L = sub(asinh(b, d), asinh(a, d));
      const R = scale(add(sub(mul(b, B), mul(a, A)), mul(D, L)), 0.5);
      V = add(V, scale(mul(x, L), s));
      J1[i] = sub(J1[i], scale(L, s));
      V1[i] = add(V1[i], scale(R, s));
      J2[i][i] = sub(J2[i][i], scale(mul(x, L), s));
      J2[i][j] = sub(J2[i][j], scale(sub(B, A), s));
    }
  const J = div(omega, h);
  V = sub(V, mul(h, omega));
  for (const i of uv) J2[i][i] = add(J2[i][i], V);
  return { omega, J, V, J1, V1, J2 };
}
export function landingAirAngle(law, d, domain, medium, obstacles, slot, color) {
  if (!law || !valid(domain) || !valid(law.box) || d.axis === undefined) return;
  domain = domain.map((q) => q.slice());
  const k = d.axis,
    uv = axes.filter((i) => i !== k),
    box = law.box.map((q, i) =>
      i === k ? d.box[i].slice() : [Math.max(q[0], d.innerBox[i][0]), Math.min(q[1], d.innerBox[i][1])],
    );
  if (!valid(box) || !inside(box, law.box) || uv.some((i) => box[i][0] >= box[i][1])) return;
  if (law.windows && !law.windows.some((b) => inside(box, b))) return;
  if (!clearLanding(box, d, domain, medium, obstacles)) return;
  const { axis: a, sign, plane } = law.height;
  if (sign > 0 ? box[a][0] < plane[1] : box[a][1] > plane[0]) return;
  const sigma = axes.map((c) => add(I(medium.scattering[c]), I(medium.absorption[c])));
  const coeff = law.power.map((p, c) =>
    div(scale(scale(I(law.gain), p), medium.scattering[c]), scale(pi, 4)),
  );
  function read(P) {
    if (!valid(P) || !inside(P, domain)) return;
    const h = scale(sub(P[k], box[k]), d.sign),
      M = landingMoments(box, k, P, h);
    if (!M) return;
    const { J, J1, J2, V, V1 } = M;
    const foot = P.map((x, i) => (i === k ? box[i] : x)),
      delta = foot.map((x, i) => sub(x, law.center[i]));
    const H = scale(sub(foot[a], plane), sign);
    const W = add(mul(H, J), scale(J1[a], sign)),
      S = add(mul(H, V), scale(V1[a], sign));
    if (!(W[0] > 0)) return { lower: [0, 0, 0] };
    let q = add(S, mul(W, sub(sum(law.v, ...delta.map(sq)), sq(h))));
    for (const i of uv) q = add(q, scale(mul(delta[i], add(mul(H, J1[i]), scale(J2[i][a], sign))), 2));
    const Q = div(q, W),
      R = div(S, W);
    if (!(Q[1] > 0 && R[1] > 0 && Number.isFinite(Q[1] + R[1]))) return { lower: [0, 0, 0] };
    const distance = sqrt(I(R[1])),
      base = div(mul(h, W), sq(I(Q[1])));
    const lower = coeff.map((p, c) => {
      if (!medium.scattering[c] || !law.power[c]) return 0;
      const T = beerEnclosure(mul(sigma[c], distance)[1]);
      const v = mul(p, mul(base, T))[0];
      return Number.isFinite(v) ? Math.max(0, v) : 0;
    });
    return { lower, omega: M.omega, weight: mul(h, W), meanSquared: R, meanDenominator: Q };
  }
  const initial = uniformFloor(box, k, domain, d.sign, law, coeff, sigma);
  const field = volumeReturn(
    domain,
    initial,
    medium,
    sigma,
    obstacles,
    residence(box, k, domain, d.sign, law, coeff, sigma),
    jointAirResidence(box, k, domain, d.sign, law, coeff, sigma, slot),
    d,
    returningFlightDisks(box, k, domain, d.sign, law, coeff, sigma),
  );
  // T is return to this same diffuse patch through one or more gas
  // events. For the actual lower F, T F >= m >= (m/sup F) F across
  // the entire patch. Positivity transports the geometric series to
  // any subsequently chosen last sheet. Keep a single visit separate.
  const back = color && field.onto(d, color, box);
  const qmin = box.reduce((v, x, j) => add(v, sq(sub(x, law.center[j]))), law.v);
  const height = scale(sub(box[a], plane), sign);
  const rate = axes.map((c) => {
    if (!back || !(qmin[0] > 0 && back.minimum[c] > 0)) return 0;
    const peak = div(scale(scale(height, law.gain), law.power[c]), sq(I(qmin[0])));
    if (!(peak[1] > 0 && Number.isFinite(peak[1]))) return 0;
    const r = positive(div(I(back.minimum[c]), I(peak[1]))[0]);
    return r < 1 ? r : 0;
  });
  const multiplier = rate.map((r) => (r ? Math.max(1, div(one, sub(one, I(r)))[0]) : 1));
  return {
    box,
    domain: domain.map((q) => q.slice()),
    read,
    ...field,
    rate,
    onto(next, rho, stop) {
      const sent = field.onto(next, rho, stop);
      if (!sent) return;
      return {
        ...sent,
        returned(cell) {
          return sent
            .lower(cell)
            ?.map((v, c) => (multiplier[c] > 1 ? Math.max(v, scale(I(v), multiplier[c])[0]) : v));
        },
      };
    },
  };
}

// A whole box of source density can supply an arbitrary later flight.
// If every perpendicular foot lies inside the donor, each of the four
// positive corner angles decreases with height. At fixed height the
// rectangle convolution with a radially decreasing kernel is separately
// symmetric decreasing about each midline, hence minimized at a corner.
function uniformFloor(box, k, domain, sign, law, coeff, sigma) {
  const uv = axes.filter((j) => j !== k);
  if (!uv.every((j) => domain[j][0] >= box[j][0] && domain[j][1] <= box[j][1])) return [0, 0, 0];
  const h = I(scale(sub(domain[k], box[k]), sign)[1]);
  if (!(h[0] > 0)) return [0, 0, 0];
  let omega = Infinity;
  for (const x of domain[uv[0]])
    for (const y of domain[uv[1]]) {
      let value = zero;
      for (const u of box[uv[0]])
        for (const v of box[uv[1]]) {
          if (u === x || v === y) continue;
          const a = sub(I(u), I(x)),
            b = sub(I(v), I(y)),
            r = sqrt(sum(sq(a), sq(b), sq(h)));
          const ab = mul(a, b);
          value = add(value, angle(div(ab[1] < 0 ? neg(ab) : ab, mul(h, r))));
        }
      omega = Math.min(omega, value[0]);
    }
  const H = scale(sub(box[law.height.axis], law.height.plane), law.height.sign);
  const q = box.reduce((s, x, j) => add(s, sq(sub(x, law.center[j]))), law.v);
  const R = sqrt(box.reduce((s, x, j) => add(s, sq(sub(x, domain[j]))), zero));
  if (!(omega > 0 && H[0] > 0 && q[1] > 0)) return [0, 0, 0];
  const mass = div(mul(I(omega), I(H[0])), sq(I(q[1])));
  return coeff.map((p, c) => positive(mul(mul(p, mass), beerEnclosure(mul(sigma[c], R)[1]))[0]));
}
const positive = (x) => (x > 0 && Number.isFinite(x) ? x : 0);
function volumeReturn(domain, initial, medium, sigma, obstacles, profile, joint, launch, disks) {
  const widths = domain.map(([l, h]) => sub(I(h), I(l))),
    V = widths.reduce(mul);
  const survival = minimumBoxScatter(widths, medium.scattering, sigma);
  const settled = initial.map((v, c) => positive(div(I(v), sub(one, I(survival[c])))[0]));
  const center = domain.map(([l, h]) => scale(add(I(l), I(h)), 0.5));
  const variance = widths.map((w) => div(sq(w), I(12)));
  // Integrate all the gas in the box against a new diffuse aperture.
  // Weight uniform volume by positive projected height. This shifts
  // the first moment by sign*variance/H. The third central moment is zero.
  function onto(d, color, stop) {
    const k = d?.axis;
    if (
      k === undefined ||
      !valid(stop) ||
      // A line or point on a seam cannot establish a material aperture.
      // Explicit point reads remain valid strictly inside the authored face.
      stop.some(([l, h], j) => j !== k && h === l && !(l > d.innerBox[j][0] && h < d.innerBox[j][1])) ||
      !inside(
        stop,
        d.innerBox.map((x, j) => (j === k ? d.box[k] : x)),
      ) ||
      !inside([d.box[k]], [stop[k]]) ||
      (d.sign > 0 ? domain[k][0] < stop[k][1] : domain[k][1] > stop[k][0]) ||
      // Interior gas points have strict clearance from a supporting
      // coordinate plane even when the integration box touches it.
      // The open segment stays strictly on that side up to the stop.
      !clearBoxFlight(
        domain,
        stop,
        obstacles.filter(
          (o) =>
            !axes.some(
              (j) =>
                Math.max(domain[j][1], stop[j][1]) <= o[j][0] ||
                Math.min(domain[j][0], stop[j][0]) >= o[j][1],
            ),
        ),
        d.receiver,
      )
    )
      return;
    stop = stop.map((q) => q.slice());
    const radial = joint?.plane(stop, k, d.sign, color);
    function lower(cell) {
      if (!valid(cell) || !inside(cell, stop)) return;
      const z = center.map((x, j) => sub(x, cell[j])),
        H = scale(z[k], d.sign);
      if (!(H[0] > 0)) return [0, 0, 0];
      // 2 z_k sign Var_k / H = 2 Var_k exactly.
      const R = sqrt(sum(...z.map(sq), ...variance, scale(variance[k], 2)));
      const mass = div(mul(V, H), mul(pi, mul(I(R[1]), sq(I(R[1])))));
      const old = profile?.lower(cell, k, d.sign, color);
      const newer = radial?.read(cell) ?? joint?.lower(cell, k, d.sign, color);
      const same = d === launch ? disks?.(cell, color) : undefined;
      const first = axes.map((c) => Math.max(old?.[c] ?? 0, newer?.[c] ?? 0, same?.[c] ?? 0));
      return settled.map((v, c) => {
        const factor = mul(scale(mass, color[c]), beerEnclosure(mul(sigma[c], R)[1]));
        const uniform = positive(scale(factor, v)[0]);

        const later = positive(scale(factor, positive(sub(I(v), I(initial[c]))[0]))[0]);
        return Math.max(uniform, positive(add(I(first[c]), I(later))[0]));
      });
    }
    return {
      lower,
      minimum: lower(stop),
      spatial: radial && radialSupply(stop, radial),
      stop: stop.map((q) => q.slice()),
    };
  }
  return {
    initial,
    survival,
    settled,
    joint: joint && { work: joint.work, mass: structuredClone(joint.mass) },
    residence: profile && { moments: profile.M, power: profile.power },
    onto,
  };
}

// Exact height moments of the solid angle of one rectangle quadrant.
// Differentiate atan(ab/(z sqrt(z²+a²+b²))) and integrate by parts.
// The four remaining rational integrals reduce in pairs.
export function cornerResidence(a, b, z) {
  if (!(a > 0 && b > 0)) return [zero, zero, zero, zero];
  const A = I(a),
    B = I(b),
    ab = mul(A, B),
    c2 = add(sq(A), sq(B)),
    c = sqrt(c2);
  function at(t) {
    const h = I(t),
      r = sqrt(add(c2, sq(h))),
      w = t ? angle(div(ab, mul(h, r))) : scale(pi, 0.5);
    const u = asinh(h, c),
      v = scale(sub(mul(h, r), mul(c2, u)), 0.5);
    function moments(x, y) {
      const m0 = div(angle(div(mul(y, h), mul(x, r))), ab);
      // With r as variable the denominator is r²−y². Rationalize
      // r−y at a thin aperture before taking the logarithm.
      const plus = add(r, y),
        minus = div(add(sq(h), sq(x)), plus);
      if (!(minus[0] > 0)) return axes.concat(3).map(() => [NaN, NaN]);
      const m1 = neg(div(logRatio(minus, plus, scale(y, 2)), scale(y, 2)));
      const m2 = sub(u, mul(sq(x), m0));
      return [m1, m2, sub(r, mul(sq(x), m1)), sub(v, mul(sq(x), m2))];
    }
    const p = moments(A, B),
      q = moments(B, A);
    let top = w;
    return p.map((f, i) => {
      top = mul(top, h);
      return div(add(top, mul(ab, add(f, q[i]))), I(i + 1));
    });
  }
  const l = at(z[0]);
  return at(z[1]).map((x, i) => sub(x, l[i]));
}
function residence(box, k, domain, sign, law, coeff, sigma) {
  const uv = axes.filter((j) => j !== k);
  if (!uv.every((j) => domain[j][0] >= box[j][0] && domain[j][1] <= box[j][1])) return;
  // Pick a common inner depth interval even if the sheet's exact
  // coordinate lies between adjacent doubles.
  const [l, h] = domain[k].map((x) => scale(sub(I(x), box[k]), sign)).sort((a, b) => a[0] - b[0]);
  if (!(h[0] > l[1] && l[1] >= 0)) return;
  const widths = uv.map((j) => {
    const pairs = domain[j].map((x) =>
      [sub(I(x), I(box[j][0]))[0], sub(I(box[j][1]), I(x))[0]].sort((a, b) => a - b),
    );
    return pairs[0].map((x, i) => Math.max(0, Math.min(x, pairs[1][i])));
  });
  const M = axes.concat(3).map(() => zero);
  for (const a of widths[0])
    for (const b of widths[1]) cornerResidence(a, b, [l[1], h[0]]).forEach((x, i) => (M[i] = add(M[i], x)));
  if (!M.every((x) => x.every(Number.isFinite) && x[0] > 0)) return;
  const H = scale(sub(box[law.height.axis], law.height.plane), law.height.sign);
  const q = box.reduce((s, x, j) => add(s, sq(sub(x, law.center[j]))), law.v);
  const R = sqrt(box.reduce((s, x, j) => add(s, sq(sub(x, domain[j]))), zero));
  const area = uv.reduce((s, j) => mul(s, sub(I(domain[j][1]), I(domain[j][0]))), one);
  const power = coeff.map((p, c) =>
    positive(mul(mul(p, div(mul(area, H), sq(I(q[1])))), beerEnclosure(mul(sigma[c], R)[1]))[0]),
  );
  // Keep raw moments until the receiving height has been multiplied in.
  function lower(cell, j, side, color) {
    const z = box.map((x, i) =>
      sub(i === k ? x : scale(add(I(domain[i][0]), I(domain[i][1])), 0.5), cell[i]),
    );
    const variance = domain.map((q) => div(sq(sub(I(q[1]), I(q[0]))), I(12)));
    const A = sum(...z.map(sq), ...uv.map((i) => variance[i]));
    const B = scale(z[k], 2 * sign);
    const weight = scale(add(mul(z[j], M[0]), j === k ? scale(M[1], sign) : zero), side);
    if (!(weight[0] > 0)) return [0, 0, 0];
    const second = (i) => sum(mul(A, M[i]), mul(B, M[i + 1]), M[i + 2]);
    const weighted = scale(
      add(
        mul(z[j], second(0)),
        j === k ? scale(second(1), sign) : scale(mul(mul(z[j], variance[j]), M[0]), 2),
      ),
      side,
    );
    const r = sqrt(div(weighted, weight));
    const mass = div(weight, mul(pi, mul(I(r[1]), sq(I(r[1])))));
    return power.map((v, c) =>
      positive(mul(scale(scale(mass, v), color[c]), beerEnclosure(mul(sigma[c], r)[1]))[0]),
    );
  }
  return { M, power, lower };
}

export function clearLanding(box, d, domain, medium, obstacles, work, insideAir) {
  const k = d.axis;
  const gas =
    insideAir ??
    medium.center.map((x, j) => [
      I(subQ(exact(x), exact(medium.half[j])))[1],
      I(addQ(exact(x), exact(medium.half[j])))[0],
    ]);
  if (
    !valid(box) ||
    !valid(domain) ||
    !inside(domain, gas) ||
    (d.sign > 0 ? domain[k][0] < box[k][1] : domain[k][1] > box[k][0])
  ) {
    if (work) work.outside++;
    return false;
  }
  // Strict endpoint separation is already a proof over the convex
  // flight hull. Subtracting and padding again can lose a real gap.
  const near = obstacles.filter(
    (o) =>
      !axes.some(
        (j) => Math.max(box[j][1], domain[j][1]) < o[j][0] || Math.min(box[j][0], domain[j][0]) > o[j][1],
      ),
  );
  if (!clearBoxFlight(box, domain, near, d.receiver)) {
    if (work) work.blocked++;
    return false;
  }
  return true;
}

// Send the same radial comparison into another material. Integrate
// H(X)/D(X)^3 over the actual clear aperture, where H is distance
// to the next plane. The two Beer factors and inverse fourth power
// are jointly log-convex in the two squared lengths. Jensen therefore
// uses one common positive measure for both lengths and the centroid.
function radialSupply(box, { foot, h, power, read }) {
  return {
    box,
    read,
    send(source, g, target, color, sigma, work) {
      const { a, b, sign } = g;
      if (sign > 0 ? source[b][0] < g.targetBox[b][1] : source[b][1] > g.targetBox[b][0]) return;
      work.radialEdges = (work.radialEdges ?? 0) + 4;
      const m = landingMoments(source, a, foot, sqrt(h));
      if (!m) return;
      const offset = sub(foot[b], g.targetBox[b]);
      const take = (x, y) => scale(add(mul(offset, x), y), sign);
      const W = take(m.J, m.J1[b]);
      if (!(W[0] > 0)) return;
      const D2 = div(take(m.V, m.V1[b]), W);
      if (!(D2[0] > 0)) return;
      const shift = axes.map((i) => div(take(m.J1[i], m.J2[i][b]), W));
      const mean = foot.map((x, i) => (i === a ? source[i] : add(x, shift[i])));
      const variance = sub(sub(D2, h), sum(...shift.map(sq)));
      const shape = finish(
        target,
        { axis: a, sign: g.donorSign, plane: g.plane },
        mean,
        variance,
        div(W, pi),
        zero,
      );
      if (!shape) return;
      const far = sqrt(sum(shape.v, ...target.map((x, i) => sq(sub(x, shape.center[i])))));
      const length = add(sqrt(D2), far);
      const gains = power.map((p, c) =>
        positive(scale(scale(mul(I(shape.gain), beerEnclosure(mul(sigma[c], length)[1])), color[c]), p)[0]),
      );
      return { ...shape, gain: 1, power: gains };
    },
  };
}

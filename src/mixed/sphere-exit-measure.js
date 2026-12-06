// For a floor point f and receiver b the meridian is fixed by C,b,f.
// The order-k scattering angle has at most one fold: each term
// cos(a)/sqrt(d*d-sin(a)^2) in its derivative decreases on [0,pi/2].
import { at, cross, dot, sub, unit } from './geometry.js';
import { prepareSphereReturnTail } from './sphere-return-tail.js';
const pi = Math.PI,
  tau = 2 * pi,
  pad = 2e-10,
  mag = (v) => Math.hypot(...v);
export function observed(box, C) {
  const relative = box.map(([l, h], k) => [l - C[k], h - C[k]]);
  const corners = Array.from({ length: 8 }, (_, mask) => relative.map((v, k) => v[(mask >> k) & 1]));
  const near = relative.map(([l, h]) => (l > 0 ? l : Math.min(h, 0)));
  const D = [Math.max(0, mag(near) - pad), Math.max(...corners.map(mag)) + pad];
  const axis = unit(relative.map(([l, h]) => (l + h) / 2));
  const spread = Math.max(...corners.map((v) => Math.atan2(mag(cross(axis, v)), dot(axis, v)))) + pad;
  // The sublevel cone is convex only up to a hemisphere.
  return { relative, corners, axis, D, angle: spread < pi / 2 ? spread : pi };
}
// The image of a finite box is a spherical polygon. On a physical edge,
// the derivative of cos(gamma) has an affine numerator. Interior extrema
// can only be the parallel or antiparallel ray. This avoids enclosing a
// long, thin floor strip in a ball that spuriously contains the sphere.
export function directionRange(view, axis) {
  function angle(p) {
    return Math.atan2(mag(cross(axis, p)), dot(axis, p));
  }
  const angles = view.corners.map(angle);
  for (let k = 0; k < 3; k++)
    for (let i = 0; i < 8; i++) {
      if (i & (1 << k)) continue;
      const p = view.corners[i],
        e = sub(view.corners[i | (1 << k)], p);
      const pe = dot(p, e),
        ae = dot(axis, e),
        ap = dot(axis, p);
      const slope = ae * pe - ap * dot(e, e);
      if (slope === 0) continue;
      const t = (ap * pe - ae * dot(p, p)) / slope;
      if (t > 0 && t < 1) angles.push(angle(at(p, e, t)));
    }
  for (const sign of [-1, 1]) {
    let lo = 0,
      hi = Infinity;
    for (const [k, [l, h]] of view.relative.entries()) {
      const d = axis[k] * sign;
      if (d === 0) {
        if (l > pad || h < -pad) hi = -Infinity;
        continue;
      }
      const a = (l - pad) / d,
        b = (h + pad) / d;
      lo = Math.max(lo, Math.min(a, b));
      hi = Math.min(hi, Math.max(a, b));
    }
    if (hi >= lo) angles.push(sign === 1 ? 0 : pi);
  }
  return [Math.min(...angles) - pad, Math.max(...angles) + pad];
}
const zero = () => [0, 0, 0];

// Exterior chords for this relationship connect the ball directly to the
// admitted donor and receiver. Charge only air volumes containing both
// domains and the entire ball. Radiance added along a chord is a separate input.
export function prepareExitTail(ball, incident, receiver, side, box) {
  const b = observed(box, ball.center),
    f = observed(incident.box, ball.center),
    r = ball.radius;
  if (!(b.D[0] > r && f.D[0] > r)) return;
  const angle = Math.acos(Math.max(-1, Math.min(1, dot(b.axis, f.axis))));
  const lo = angle - b.angle - f.angle,
    hi = angle + b.angle + f.angle;
  const azimuth =
    lo > 0 && hi < pi ? Math.min(1, (2 * f.angle) / (pi * Math.min(Math.sin(lo), Math.sin(hi)))) : 1;
  const normal = receiver.n.map((x) => (side ? -x : x));
  const cosine = Math.min(1, Math.max(0, -dot(normal, b.axis) + b.angle + Math.asin(r / b.D[0]) + pad));
  const evaluate = prepareSphereReturnTail(ball, b.D[0], azimuth, cosine);
  const length = Math.max(0, b.D[0] + f.D[0] - 2 * r);
  const extinction = zero();
  for (const air of incident.air ?? []) {
    if (
      box.every(
        ([l, h], k) =>
          Math.min(l, incident.box[k][0], ball.center[k] - r) >= air.center[k] - air.half[k] &&
          Math.max(h, incident.box[k][1], ball.center[k] + r) <= air.center[k] + air.half[k],
      )
    ) {
      for (let k = 0; k < 3; k++) extinction[k] += air.sigma[k];
    }
  }
  const factor = receiver.m.color.map((v, k) => v * Math.exp(-extinction[k] * length));
  return (order) => evaluate(order).map((v, k) => v * factor[k] * (1 + 1e-7) + 1e-20);
}

// Sublevel sets of a convex rotation angle are intervals. Bracket the
// minimum once per physical order and distance extreme. A crossing has
// one exterior and one interior endpoint. Convexity permits a Newton step
// from the exterior and a secant step from the interior; the sign always
// decides which bracket endpoint moves.
function rotationSublevel(value, slope, stats) {
  const end = pi / 2;
  let a = 0,
    z = end;
  if (slope(a) >= 0) z = a;
  else if (slope(z) <= 0) a = z;
  else
    while (z - a > 2e-7) {
      const m = (z + a) / 2;
      if (slope(m) > 0) z = m;
      else a = m;
    }
  const p = (a + z) / 2,
    low = value(p),
    left = value(0),
    right = value(end);
  const minLower = low - Math.abs(slope(p)) * (z - a) - pad;
  return (level, outer) => {
    stats.sublevelTests++;
    if (minLower > level) return;
    if (Math.max(left, right) <= level) return [0, end];
    // The minimum is inside [a,z]. In the rare unresolved tangent case
    // endpoints already below the level furnish a physical interior point.
    let pivot = p,
      center = low;
    if (center > level) {
      const va = value(a),
        vz = value(z);
      if (va <= level) {
        pivot = a;
        center = va;
      } else if (vz <= level) {
        pivot = z;
        center = vz;
      } else return outer ? [a, z] : undefined;
    }
    function crossing(out, fo) {
      if (fo <= level) return out;
      let inside = pivot,
        fi = center;
      while (Math.abs(out - inside) > 1e-5) {
        stats.crossingSteps++;
        const d = slope(out),
          n = out - (fo - level) / d;
        const sec = inside + (out - inside) * ((level - fi) / (fo - fi));
        const width = Math.abs(inside - out);
        function tighten(x) {
          if (!(x > Math.min(inside, out) && x < Math.max(inside, out))) return;
          const y = value(x);
          if (y > level) {
            out = x;
            fo = y;
          } else {
            inside = x;
            fi = y;
          }
        }
        tighten(n);
        tighten(sec);
        if (Math.abs(inside - out) > width * 0.6) tighten((out + inside) / 2);
      }
      return outer ? out : inside;
    }
    return [crossing(0, left), crossing(end, right)];
  };
}

// Each order returns a density multiplying the surface integral of the
// moving source, plus possible fold energy multiplying its supremum.
export function exitMeasures(ball, incident, receiver, side, box, orders) {
  const start = performance.now(),
    r = ball.radius,
    ior = ball.m.ior,
    C = ball.center;
  const b = observed(box, C),
    f = observed(incident.box, C),
    gamma = Math.acos(Math.max(-1, Math.min(1, dot(b.axis, f.axis))));
  const [lower, upper] = directionRange(f, b.axis);
  const gl = lower - b.angle,
    gh = upper + b.angle;
  if (!(gl > 0 && gh < pi && b.D[0] > r && f.D[0] > r)) return;
  const sine = Math.min(Math.sin(gl), Math.sin(gh)),
    azimuth =
      gamma - b.angle - f.angle > 0 && gamma + b.angle + f.angle < pi
        ? Math.min(
            1,
            f.angle /
              (pi * Math.min(Math.sin(gamma - b.angle - f.angle), Math.sin(gamma + b.angle + f.angle))),
          )
        : 1;
  const shift = (a, d) => Math.asin((r * Math.sin(a)) / d);
  const rot = (a) => pi - 2 * Math.asin(Math.sin(a) / ior);
  const g = (k, a, j) => k * rot(a) + 2 * a - shift(a, b.D[j]) - shift(a, f.D[j]);
  const deriv = (k, a, j) => {
    const s = Math.sin(a),
      c = Math.cos(a),
      v = (d) => c / Math.sqrt(d * d - s * s);
    return 2 - 2 * k * v(ior) - v(b.D[j] / r) - v(f.D[j] / r);
  };
  const rows = [],
    stats = {
      enclosures: 0,
      sublevelTests: 0,
      crossingSteps: 0,
      angleEvaluations: 0,
      derivativeEvaluations: 0,
      images: 0,
      folds: 0,
    };
  for (const k of orders) {
    const density = zero(),
      regularLower = zero(),
      fold = zero(),
      branches = [];
    const sublevels = [0, 1].map((j) =>
      rotationSublevel(
        (a) => {
          stats.angleEvaluations++;
          return g(k, a, j);
        },
        (a) => {
          stats.derivativeEvaluations++;
          return deriv(k, a, j);
        },
        stats,
      ),
    );
    // All possible signed central angles for this order.
    const min = k * rot(pi / 2) - 2 * pi,
      max = k * pi + pi;
    for (const sign of [-1, 1])
      for (let j = Math.floor(min / tau) - 1; j <= Math.ceil(max / tau) + 1; j++) {
        const lo = tau * j + (sign > 0 ? gl : -gh),
          hi = tau * j + (sign > 0 ? gh : -gl);
        if (hi < min || lo > max) continue;
        const cover = sublevels[0](hi + pad, true);
        if (!cover) continue;
        const cut = sublevels[1](lo - pad, false);
        const feasible = !cut
          ? [cover]
          : [
              [cover[0], Math.min(cover[1], cut[0])],
              [Math.max(cover[0], cut[1]), cover[1]],
            ].filter(([a, z]) => a < z);
        for (const [a, z] of feasible) {
          const cl = Math.max(0, Math.cos(z) - pad),
            ch = Math.min(1, Math.cos(a) + pad),
            s = Math.min(1, Math.sin(z) + pad),
            s0 = Math.max(0, Math.sin(a) - pad);
          const tl = Math.sqrt(1 - (s / ior) ** 2),
            th = Math.sqrt(1 - (s0 / ior) ** 2);
          function sq(A, B) {
            const l = (A[0] - B[1]) / (A[0] + B[1]),
              h = (A[1] - B[0]) / (A[1] + B[0]);
            return [l * h <= 0 ? 0 : Math.min(l * l, h * h), Math.max(l * l, h * h)];
          }
          const ss = sq([cl, ch], [ior * tl, ior * th]),
            pp = sq([cl * ior, ch * ior], [tl, th]),
            fr = [0, 1].map((i) => (ss[i] + pp[i]) / 2);
          const dmin = deriv(k, a, 0) - pad,
            dmax = deriv(k, z, 1) + pad;
          const jacMin = Math.max(0, dmin, -dmax);
          const cb = Math.cos(shift(z, b.D[0])),
            cf = Math.cos(shift(z, f.D[0]));
          const db = Math.sqrt(b.D[0] ** 2 - (r * s) ** 2) - r * ch,
            df = Math.sqrt(f.D[0] ** 2 - (r * s) ** 2) - r * ch;
          const nB = receiver.n.map((v) => (side ? -v : v));
          function incidence(normal, axis, other, distance, arcError) {
            const u = unit(
              sub(
                other,
                axis.map((x) => x * dot(axis, other)),
              ),
            );
            const uError = Math.min(2, (2 * (b.angle + f.angle + arcError)) / sine + pad);
            const t0 = shift(a, distance[1]),
              t1 = shift(z, distance[0]),
              t = (t0 + t1) / 2;
            const cos = -dot(normal, axis) * Math.cos(t) + sign * dot(normal, u) * Math.sin(t);
            const error = arcError + Math.sin(t1) * uError + (t1 - t0) / 2 + pad;
            return [Math.max(0, cos - error), Math.min(1, Math.max(0, cos + error))];
          }
          const B = incidence(nB, b.axis, f.axis, b.D, b.angle),
            F = incidence(incident.normal, f.axis, b.axis, f.D, f.angle),
            cosB = B[1],
            cosF = F[1];
          const solid = (r / b.D[0]) ** 2 * cosB,
            annulus = (solid * (s * s - s0 * s0) * azimuth) / cb;
          const K = jacMin ? (solid * s * ch * cosF) / (pi * cb * f.D[0] ** 2 * sine * cf * jacMin) : 0;
          branches.push({ a, z, sign, turn: j, fold: !jacMin });
          stats.images++;
          if (!jacMin) stats.folds++;
          for (let i = 0; i < 3; i++) {
            const gain =
              receiver.m.color[i] *
              Math.exp(-incident.sigma[i] * Math.max(0, db + df) - 2 * k * r * ball.region.sigma[i] * tl) *
              (k ? (1 - Math.max(0, fr[0] - pad)) ** 2 * Math.min(1, fr[1] + pad) ** (k - 1) : fr[1] + pad) *
              (1 + 2e-8);
            if (jacMin) density[i] += K * gain;
            else fold[i] += annulus * gain;
            // For the front reflection g is strictly increasing from zero.
            // This image exists for every endpoint if even the smallest rim
            // angle exceeds the target. Visibility is certified separately.
            if (!k && sign === 1 && j === 0 && jacMin && g(0, pi / 2, 0) > gh + pad) {
              const sineHi = gl < pi / 2 && gh > pi / 2 ? 1 : Math.max(Math.sin(gl), Math.sin(gh));
              const jl =
                ((r / b.D[1]) ** 2 * B[0] * s0 * cl * F[0]) /
                (pi * f.D[1] ** 2 * sineHi * Math.max(Math.abs(dmin), Math.abs(dmax)));
              const tl = Math.exp(-incident.sigma[i] * Math.max(0, b.D[1] + f.D[1] - 2 * r * cl));
              regularLower[i] += receiver.m.color[i] * jl * Math.max(0, fr[0] - pad) * tl * (1 - 2e-8);
            }
          }
        }
      }
    rows.push({ k, density, regularLower, fold, branches });
  }
  return { rows, stats: { ...stats, ms: performance.now() - start } };
}

// Bound the infinite remainder on the whole receiver. An exterior ray to
// the finite carrier has one of two azimuths in its common meridian with
// C and b. The intervals below enclose Fresnel/Beer on entire incidence
// annuli. They contain no evaluated transport directions.
export function exitTail(ball, incident, receiver, side, box, orders) {
  const r = ball.radius,
    b = observed(box, ball.center),
    f = observed(incident.box, ball.center);
  if (b.D[0] <= r || f.D[0] <= r) return;
  const g = Math.acos(Math.max(-1, Math.min(1, dot(b.axis, f.axis)))),
    gl = g - b.angle - f.angle,
    gh = g + b.angle + f.angle;
  const az = gl > 0 && gh < pi ? Math.min(1, (2 * f.angle) / (pi * Math.min(Math.sin(gl), Math.sin(gh)))) : 1;
  const n = receiver.n.map((x) => (side ? -x : x)),
    ior = ball.m.ior,
    result = [0, 0, 0];
  const C = Array.from({ length: 33 }, (_, i) => (i / 32) ** 2);
  for (let j = 1; j < C.length; j++) {
    const l = C[j - 1],
      h = C[j],
      sl = Math.sqrt(1 - h * h),
      sh = Math.sqrt(1 - l * l);
    const b0 = Math.sqrt(1 - (sh / ior) ** 2),
      b1 = Math.sqrt(1 - (sl / ior) ** 2);
    const B = Math.asin((r * sh) / b.D[0]),
      cosB = Math.min(1, Math.max(0, -dot(n, b.axis) + b.angle + B + pad));
    const ds = ((h * h - l * l) * (r / b.D[0]) ** 2 * cosB * az) / Math.cos(B);
    const sq = (u, v) => Math.max(...u.flatMap((x) => v.map((y) => ((x - y) / (x + y)) ** 2)));
    const R = Math.min(1, 0.5 * (sq([l, h], [ior * b0, ior * b1]) + sq([l * ior, h * ior], [b0, b1])) + pad);
    const T = Math.min(
      1,
      0.5 * ((4 * h * ior * b1) / (l + ior * b0) ** 2 + (4 * ior * h * b1) / (ior * l + b0) ** 2) + pad,
    );
    for (let k = 0; k < 3; k++) {
      const A = Math.exp(-2 * r * ball.region.sigma[k] * b0),
        q = Math.min(1, R * A);
      const tail = Math.min(T, (T * T * A) / Math.max(Number.MIN_VALUE, 1 - q)) * q ** orders;
      result[k] +=
        ds * receiver.m.color[k] * tail * Math.exp(-incident.sigma[k] * Math.max(0, b.D[0] + f.D[0] - 2 * r));
    }
  }
  return result.map((v) => v * (1 + 1e-7) + 1e-20);
}

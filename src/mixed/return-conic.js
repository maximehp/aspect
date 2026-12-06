// Algebraic section of a spherical return cone by a line in a plane.
// The input axes and lengths are physical. The two roots include both
// azimuths even when two incidence roots coalesce at a scattering fold.
import { affineTransport } from './affine-transport-bounds.js';
import { fresnelBand } from './sphere-carrier-measure.js';

// Independent interval bound on the transverse discriminant. The reduced
// form is |sin(theta) (X,Y)-u (hat_x,hat_y)|²-(hat_x Y-hat_y X)².
// It retains the cancellation of the large axial distance terms at grazing.
function product(a, b) {
  const v = a.flatMap((x) => b.map((y) => x * y));
  return [Math.min(...v), Math.max(...v)];
}
const sum = (a, b) => [a[0] + b[0], a[1] + b[1]];
const diff = (a, b) => [a[0] - b[1], a[1] - b[0]];
const sqrange = ([a, b]) => [Math.max(0, a, -b) ** 2, Math.max(a * a, b * b)];
function sineRange(l, h) {
  const a = Math.sin(l),
    b = Math.sin(h),
    tau = 2 * Math.PI;
  return [
    (Math.ceil((l + Math.PI / 2) / tau) <= Math.floor((h + Math.PI / 2) / tau) ? -1 : Math.min(a, b)) - 1e-12,
    (Math.ceil((l - Math.PI / 2) / tau) <= Math.floor((h - Math.PI / 2) / tau) ? 1 : Math.max(a, b)) + 1e-12,
  ];
}
function sinePhase(k, r, ior, dist, [l, h], work, linear = 2, offset = 0) {
  function angle(a, d) {
    work.phaseValues++;
    return (
      k * Math.PI +
      offset +
      linear * a -
      2 * k * Math.asin(Math.sin(a) / ior) -
      Math.asin((r * Math.sin(a)) / d)
    );
  }
  function derivative(a, d) {
    work.phaseSlopes++;
    const s = Math.sin(a);
    return (
      linear - Math.cos(a) * ((2 * k) / Math.sqrt(ior * ior - s * s) + r / Math.sqrt(d * d - (r * s) ** 2))
    );
  }
  const L = angle(l, dist[0]),
    H = angle(h, dist[0]),
    dl = derivative(l, dist[0]),
    dh = derivative(h, dist[0]);
  const x = dh > dl ? Math.min(h, Math.max(l, l + (L - H + dh * (h - l)) / (dh - dl))) : l;
  const min = Math.max(L + (x - l) * dl, H + (x - h) * dh);
  return sineRange(Math.min(L, H, min) - 2e-9, Math.max(angle(l, dist[1]), angle(h, dist[1])) + 2e-9);
}
function transverse(t, u, fi, fy, X, Y) {
  const a = sqrange(diff(product(t, X), product(u, fi))),
    b = sqrange(diff(product(t, Y), product(u, fy))),
    c = sqrange(diff(product(fi, Y), product(fy, X))),
    round = 2e-10 * (1 + a[1] + b[1] + c[1]);
  return [a[0] + b[0] - c[1] - round, a[1] + b[1] - c[0] + round];
}
// Bound entry into the conic at an azimuth tangency. In this chart u
// increases, sin(theta) decreases, P=hat_x X+hat_y Y is positive.
// Both terms therefore increase Delta throughout the admitted interval.
export function azimuthOnset(ball, field, box, order, interval, work) {
  const C = ball.center,
    r = ball.radius,
    k = field.depthAxis.findIndex((v) => Math.abs(v) === 1),
    y = field.normal.findIndex((v) => v === 1),
    rel = box.map(([l, h], i) => [l - C[i], h - C[i]]);
  const D = [
    Math.hypot(...rel.map(([l, h]) => Math.max(0, l, -h))) - 1e-10,
    Math.hypot(...rel.map(([l, h]) => Math.max(-l, h))) + 1e-10,
  ];
  const inv = [1 / D[1], 1 / D[0]],
    U = product(rel[k], inv),
    V = product(rel[y], inv),
    X = field.box[k].map((v) => v - C[k]),
    Y = field.box[y].map((v) => v - C[y]);
  const [l, h] = interval,
    eta = ball.m.ior,
    s = Math.sin(h);
  const derivative =
    2 - Math.cos(h) * ((2 * order) / Math.sqrt(eta * eta - s * s) + r / Math.sqrt(D[1] ** 2 - (r * s) ** 2));
  if (derivative >= -1e-10 || sum(product(U, X), product(V, Y))[0] <= 1e-10) return [];
  const phase = (a) => order * Math.PI + 2 * a - 2 * order * Math.asin(Math.sin(a) / eta);
  const thetaLo = phase(h) - Math.asin((r * Math.sin(h)) / D[0]),
    thetaHi = phase(l) - Math.asin((r * Math.sin(l)) / D[1]);
  const turn = Math.floor((thetaHi + Math.PI / 2) / (2 * Math.PI)) * 2 * Math.PI;
  if (thetaLo <= turn - Math.PI / 2 + 1e-10 || thetaHi >= turn - 1e-10) return [];
  function bounds(a) {
    work.tangencyTests++;
    const u = r * Math.sin(a),
      p = phase(a),
      t = sineRange(p - Math.asin(u / D[0]) - 1e-10, p - Math.asin(u / D[1]) + 1e-10);
    return transverse(t, [u - 1e-12, u + 1e-12], U, V, X, Y);
  }
  if (bounds(l)[0] > 0 || bounds(h)[1] < 0) return [];
  return [1, 0]
    .map((j) => {
      let a = l,
        b = h;
      for (let n = 0; n < 22; n++) {
        const m = (a + b) / 2;
        if (bounds(m)[j] < 0) a = m;
        else b = m;
      }
      return j ? a : b;
    })
    .filter((t) => t > l + 1e-7 && t < h - 1e-7);
}
export function conicRange(ball, field, receiver, side, box, order, incidence, work, imageCount) {
  const C = ball.center,
    r = ball.radius,
    eta = ball.m.ior,
    A = field.depthAxis,
    N = field.normal;
  const x = A.findIndex((v) => Math.abs(v) === 1),
    y = N.findIndex((v) => Math.abs(v) === 1),
    z = 3 - x - y;
  if (x < 0 || y < 0 || x === y) throw new RangeError('unaligned strip');
  const J = affineTransport(5, work),
    { constant: K, variable: V, mul: M, plus: add, sub, div, times, range } = J;
  const sq = (a) => M(a, a);
  const B = box.map(([l, h], i) => V([l - C[i], h - C[i]], i)),
    D = J.sqrt(B.map(sq).reduce(add)),
    hat = B.map((v) => div(v, D));
  const alpha = V(incidence, 3),
    s = J.sin(alpha),
    c = J.cos(alpha),
    u = times(s, r);
  const beta = J.asin(times(s, 1 / eta)),
    st = div(u, D),
    thetaB = J.asin(st);
  const theta = sub(sub(times(alpha, 2), times(beta, 2 * order)), thetaB);
  const parity = order % 2 ? -1 : 1,
    ct = times(J.cos(theta), parity),
    sn = times(J.sin(theta), parity);
  const angles = sinePhase(order, r, eta, range(D), incidence, work);
  const impacts = incidence.map((a) => r * Math.sin(a));
  impacts[0] -= 1e-12;
  impacts[1] += 1e-12;
  const cosB = J.cos(thetaB);
  const normal = receiver.n.map((q) => q * (side ? -1 : 1));
  const L = field.box[x][0],
    H = field.box[x][1],
    depth = V([L - C[x], H - C[x]], 4),
    Y = K(field.box[y][0] - C[y]);
  function section(i, j, fixed, height, limit) {
    work.sections++;
    const p = add(M(hat[j], fixed), M(hat[y], height)),
      h2 = add(sq(fixed), sq(height));
    const a = sub(sq(hat[i]), sq(ct)),
      q = sub(p, M(u, sn)),
      b = M(hat[i], q),
      f = sub(sq(q), M(sq(ct), sub(h2, sq(u))));
    const disc = add(sq(q), M(a, sub(h2, sq(u))));
    if (disc.c + disc.r < 0) {
      work.emptySections++;
      return [];
    }
    let root,
      bounds = range(disc);
    if (disc.c > disc.r) root = J.sqrt(disc);
    else {
      bounds = transverse(angles, impacts, range(hat[j]), range(hat[y]), range(fixed), range(height));
      if (bounds[1] < 0) {
        work.emptySections++;
        return [];
      }
      if (bounds[0] <= 0 && i !== z) throw new RangeError('azimuth tangency at curved clip edge');
      bounds[0] = Math.max(0, bounds[0]);
      const [l, h] = bounds.map(Math.sqrt),
        m = K(Math.sqrt(Math.max(0, disc.c)));
      m.r = m.e = Math.max(m.c - l, h - m.c) + 2e-10 * (1 + h);
      root = m;
    }
    const h = M(ct, root);
    return [-1, 1].flatMap((sign) => {
      work.coneRoots++;
      const num = sub(times(h, sign), b),
        other = sub(times(h, -sign), b);
      // A conic can become parabolic. Reject the affine equation for a
      // remote root over the whole finite segment before dividing by a.
      if (limit) {
        const l = limit[0],
          h = limit[1],
          eq = [l, h].map((x) => sub(times(a, x), num));
        if (eq.every((q) => q.c - q.r > 0) || eq.every((q) => q.c + q.r < 0)) {
          work.remoteRoots++;
          return [];
        }
      }
      // The product of the two roots is f/a. Select the better-conditioned form.
      const stable =
        Math.abs(other.c) > other.r && (Math.abs(a.c) <= a.r || Math.abs(other.c) > Math.abs(num.c));
      return {
        value: stable ? div(f, other) : div(num, a),
        disc: root,
        rootBounds: bounds.map(Math.sqrt),
        sign,
      };
    });
  }
  function paths() {
    const F = [null, null, null];
    F[x] = depth;
    F[y] = Y;
    return section(
      z,
      x,
      depth,
      Y,
      field.box[z].map((v) => v - C[z]),
    ).flatMap(({ value, disc, rootBounds, sign }) => {
      F[z] = value;
      if (value.c + value.r < field.box[z][0] - C[z] || value.c - value.r > field.box[z][1] - C[z]) {
        work.outsideAxial++;
        return [];
      }
      // Only points on the physical strip can supply light. Intersect for
      // evaluating the attenuated density, keeping the original F for clipping.
      const ranges = F.map(range);
      ranges[z] = [
        Math.max(ranges[z][0], field.box[z][0] - C[z]),
        Math.min(ranges[z][1], field.box[z][1] - C[z]),
      ];
      const terminal = F.slice();
      function transport(discLow) {
        const axial = ranges.map((v, i) => product(v, range(hat[i]))).reduce(sum);
        const forward = product(diff(axial, product(impacts, angles)), range(ct));
        if (forward[1] < -1e-10) {
          work.backward++;
          return [];
        }
        if (forward[0] < 1e-10) throw new RangeError('unsigned forward cone');
        const mag2 = diff(ranges.map(sqrange).reduce(sum), sqrange(impacts));
        if (mag2[0] <= 0) throw new RangeError('floor inside pupil');
        const chord = mag2.map(Math.sqrt),
          lf = diff(chord, range(times(c, r)));
        const den = diff(product(chord, angles), product(impacts, range(ct)));
        if (den[0] <= 1e-10 && den[1] >= -1e-10) throw new RangeError('meridians coincide');
        const inverse = [1 / den[1], 1 / den[0]];
        const E = ranges.map((v, i) => product(diff(v, product(axial, range(hat[i]))), inverse));
        const asModel = ([l, h]) => {
          const m = K((l + h) / 2);
          m.r = m.e = (h - l) / 2 + 2e-9 * (1 + Math.abs(l) + Math.abs(h));
          return m;
        };
        const direction = E.map((v, i) => sum(product(range(ct), range(hat[i])), product(angles, v)));
        const d = direction.map(asModel),
          P = ranges.map((v, i) => asModel(diff(v, product(lf, direction[i]))));
        const db = E.map((v, i) => asModel(diff(product(range(st), v), product(range(cosB), range(hat[i])))));
        const dy = times(d[y], -N[y]),
          nB = J.dot(db, normal);
        if (nB.c + nB.r <= 0 || dy.c + dy.r <= 0) {
          work.belowHorizon++;
          return [];
        }
        const lb = sub(J.sqrt(sub(sq(D), sq(u))), times(c, r)),
          air = sum(lf, range(lb));
        const positive = (q, j) => Math.min(1, Math.max(0, j ? q.c + q.r : q.c - q.r));
        const denominator = [0, 1].map(
          (j) => range(D)[j] ** 2 * range(cosB)[j] * (j ? rootBounds[1] : discLow),
        );
        if (denominator[0] <= 0) throw new RangeError('singular projected density');
        const iq = [0, 1].map(
          (j) =>
            ([s, c, dy, nB].reduce((v, q) => v * positive(q, j), 1) / denominator[1 - j]) *
            (1 + (j ? 1 : -1) * 2e-9),
        );
        const law = fresnelBand(...incidence, eta),
          fresnel = (v) => (1 - v) ** 2 * v ** (order - 1);
        const Fopt = [
          Math.min(...law.R.map(fresnel)),
          fresnel(Math.min(law.R[1], Math.max(law.R[0], (order - 1) / (order + 1)))),
        ];
        // In a monotone sector integrate the inverse square-root Jacobian in
        // incidence. This is a second upper bound for each fixed lit depth,
        // subsequently restricted to depths that can actually clear the crest.
        const cosine = range(ct),
          du = range(times(c, r)),
          X = ranges[x],
          Y = ranges[y],
          U = range(hat[x]),
          V = range(hat[y]);
        const deriv = (a, d) => {
          work.phaseSlopes++;
          const s = Math.sin(a);
          return (
            2 -
            Math.cos(a) * ((2 * order) / Math.sqrt(eta * eta - s * s) + r / Math.sqrt(d * d - (r * s) ** 2))
          );
        };
        const dt = product(cosine, [
          deriv(incidence[0], range(D)[0]) - 2e-10,
          deriv(incidence[1], range(D)[1]) + 2e-10,
        ]);
        const ds = sum(
          product(diff(product(angles, X), product(impacts, U)), diff(product(dt, X), product(du, U))),
          product(diff(product(angles, Y), product(impacts, V)), diff(product(dt, Y), product(du, V))),
        );
        const rate = 2 * Math.max(0, ds[0] - 2e-9, -ds[1] - 2e-9);
        let meanInverse;
        if (rate > 0) {
          const end = incidence[Number(ds[1] < 0)],
            t = sinePhase(order, r, eta, range(D), [end, end], work),
            u = r * Math.sin(end);
          const d0 = Math.max(0, transverse(t, [u - 1e-12, u + 1e-12], U, V, X, Y)[0]);
          meanInverse =
            (2 / (Math.sqrt(d0 + rate * (incidence[1] - incidence[0])) + Math.sqrt(d0))) * (1 + 2e-9);
        }
        const gains = [0, 1].map((j) =>
          field.sigma.map(
            (sig, c) =>
              ((r * r) / Math.PI) *
              receiver.m.color[c] *
              Math.max(0, iq[j]) *
              Fopt[j] *
              Math.exp(
                -sig * Math.max(0, air[1 - j]) - 2 * order * r * ball.region.sigma[c] * law.ct[1 - j],
              ) *
              (1 + (j ? 1 : -1) * 2e-8),
          ),
        );
        // In a monotone scattering sector each signed meridian gives at most
        // one incidence per physical floor point. Integrate its reciprocal
        // density along the finite axial footprint. The same depth and shutter
        // constraints still restrict this optional upper bound.
        let reciprocal;
        if (imageCount) {
          const fd2 = ranges.map(sqrange).reduce(sum),
            fd = [Math.sqrt(fd2[0]) - 1e-9, Math.sqrt(fd2[1]) + 1e-9];
          const radialSlope = (a, d, v) =>
            deriv(a, d) - (r * Math.cos(a)) / Math.sqrt(v * v - (r * Math.sin(a)) ** 2);
          const minSlope =
            Math.max(
              0,
              radialSlope(incidence[0], range(D)[0], fd[0]),
              -radialSlope(incidence[1], range(D)[1], fd[1]),
            ) - 1e-9;
          const cross = diff(product(U, Y), product(V, X)),
            hLow = Math.sqrt(sqrange(X)[0] + sqrange(Y)[0]);
          const crossMin = Math.max(0, cross[0], -cross[1]) - 1e-9;
          if (minSlope > 0 && crossMin > 0 && hLow > 0 && fd[0] > r) {
            work.axialPrimitives += 2;
            const axial =
              (Math.asinh(ranges[z][1] / hLow) - Math.asinh(ranges[z][0] / hLow) + 2e-9) / crossMin;
            const cf = Math.sqrt(1 - (impacts[1] / fd[0]) ** 2),
              factor =
                (((imageCount * r * r) / Math.PI) *
                  axial *
                  [s, c, nB, dy].reduce((q, v) => q * positive(v, 1), 1)) /
                (range(D)[0] ** 2 * range(cosB)[0] * cf * minSlope);
            reciprocal = field.sigma.map(
              (sig, i) =>
                (factor *
                  receiver.m.color[i] *
                  Fopt[1] *
                  Math.exp(-sig * Math.max(0, air[0]) - 2 * order * r * ball.region.sigma[i] * law.ct[0]) *
                  (1 + 3e-8)) /
                (incidence[1] - incidence[0]),
            );
          }
        }
        const averaged =
          meanInverse || reciprocal
            ? gains[1].map((v, i) =>
                Math.min(meanInverse ? v * discLow * meanInverse : Infinity, reciprocal?.[i] ?? Infinity),
              )
            : undefined;
        return [{ sign, F: terminal, d, P, gains, averaged, disc: range(disc), nB, dy }];
      }
      if (rootBounds[0] === 0) return [{ sign, F: terminal, singular: true, transport }];
      return transport(rootBounds[0]);
    });
  }
  function aboveParallelPlane(height) {
    const overlap = height - (C[y] - r) + 2e-9;
    if (overlap < 0) return true;
    // For an exit inside the contact cap its normal must approach -Y.
    // Its dot with the meridian axis is exactly cos(theta-alpha).
    const dotRange = sinePhase(order, r, eta, range(D), incidence, work, 1, Math.PI / 2);
    const cap = Math.sqrt((2 * overlap) / r) + 2e-9;
    return dotRange[1] < -hat[y].c - hat[y].r - cap || dotRange[0] > -hat[y].c + hat[y].r + cap;
  }
  return { J, paths, section, x, y, z, depth, Y, ct, sn, C, hat, u, aboveParallelPlane };
}

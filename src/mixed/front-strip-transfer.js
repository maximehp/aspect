// Pull the front image back to the donor. At fixed floor depth the emitting
// area fraction is independent of the axial coordinate. Clip each physical
// sheet in that coordinate and integrate the inverse-cube distance exactly.
import { dot, sub, scale, cross } from './geometry.js';
import { observed, directionRange } from './sphere-exit-measure.js';
import { remove } from './sphere-carrier-measure.js';
const pi = Math.PI,
  pad = 2e-10;
const sqmin = ([l, h]) => Math.max(0, l, -h) ** 2,
  sqmax = ([l, h]) => Math.max(l * l, h * h);
const oneNorm = (v) => Math.abs(v[0]) + Math.abs(v[1]) + Math.abs(v[2]);
function lengths(D, r, alpha) {
  return [0, 1].map(
    (j) => Math.sqrt(D[j] ** 2 - (r * Math.sin(alpha[j])) ** 2) - r * Math.cos(alpha[j]) + (j ? pad : -pad),
  );
}
// cos(t)/cos(a) increases with external incidence for eta>1.
// Each signed polarization amplitude is monotone, and its square can
// reach zero at Brewster incidence inside the interval.
function reflectance(alpha, eta) {
  const v = alpha.map((a) => {
    const c = Math.cos(a),
      t = Math.sqrt(1 - (Math.sin(a) / eta) ** 2);
    return [(eta * t - c) / (eta * t + c), (eta * c - t) / (eta * c + t)];
  });
  return [0, 1].map((j) =>
    Math.max(
      0,
      Math.min(
        1,
        [0, 1].reduce((sum, k) => {
          const a = v[0][k],
            b = v[1][k];
          return sum + 0.5 * (j ? Math.max(a * a, b * b) : a * b <= 0 ? 0 : Math.min(a * a, b * b));
        }, 0) + (j ? pad : -pad),
      ),
    ),
  );
}
export function frontStripTransfer(ball, field, rec, side, box, carrier) {
  const start = performance.now(),
    lines = carrier.lineGeometry,
    A = field.depthAxis,
    N = field.normal;
  if (
    box?.length !== 3 ||
    (field.sweepClear && !field.sweepClear(ball, box)) ||
    !field.axialUniformSupport ||
    !lines ||
    !field.measure ||
    !A ||
    !N ||
    carrier.bindReceiver(rec, side, box, { passiveBound: true })?.status !== 'clear'
  )
    return;
  const C = ball.center,
    r = ball.radius,
    Z = cross(A, N),
    axial = Z.findIndex((x) => Math.abs(x) === 1);
  if (axial < 0) return;
  const b = observed(box, C);
  const work = {
    angleEvaluations: 0,
    slopeEvaluations: 0,
    monotoneSteps: 0,
    sheetConditions: 0,
    endpointBounds: 0,
    axialPrimitives: 0,
  };
  function opticalGeometry(donor) {
    const f = observed(donor, C);
    if (b.D[0] <= r || f.D[0] <= r) return;
    const angles = directionRange(f, b.axis);
    const gl = angles[0] - b.angle,
      gh = angles[1] + b.angle;
    if (gl <= pad || gh >= pi - pad) return;

    function phase(a, j) {
      work.angleEvaluations++;
      return 2 * a - Math.asin((r * Math.sin(a)) / b.D[j]) - Math.asin((r * Math.sin(a)) / f.D[j]);
    }
    function root(target, j, bound) {
      let l = 0,
        h = pi / 2;
      const end = phase(h, j) - target;
      if (end >= 0) {
        let high = end,
          low = -target;
        for (let i = 0; i < 16 && h - l > 1e-7; i++) {
          work.monotoneSteps++;
          const secant = l - (low * (h - l)) / (high - low);
          const slope = derivative(h, j);
          // A Newton tangent from the upper side and the chord from the
          // lower side bracket a root of this increasing convex function.
          const trial = Math.max(l, Math.min(h, h - high / slope));
          for (const candidate of [trial, secant]) {
            if (candidate <= l || candidate >= h) continue;
            const d = phase(candidate, j) - target;
            if (d >= 0) {
              h = candidate;
              high = d;
            } else {
              l = candidate;
              low = d;
            }
            if (Math.abs(d) < 1e-12) {
              const margin = (Math.abs(d) + 1e-13) / (2 - r / b.D[j] - r / f.D[j]);
              h = Math.min(h, candidate + margin);
              l = Math.max(l, candidate - margin);
              break;
            }
          }
        }
      } else l = h;
      return bound ? h + pad : Math.max(0, l - pad);
    }
    if (phase(pi / 2, 1) < gl) return;
    const every = phase(pi / 2, 0) > gh + pad;
    function derivative(a, j) {
      work.slopeEvaluations++;
      return (
        2 -
        r *
          Math.cos(a) *
          (1 / Math.sqrt(b.D[j] ** 2 - (r * Math.sin(a)) ** 2) +
            1 / Math.sqrt(f.D[j] ** 2 - (r * Math.sin(a)) ** 2))
      );
    }
    const alpha = [root(gl - pad, 1, 0), Math.min(pi / 2, root(gh + pad, 0, 1))];
    const lb = lengths(b.D, r, alpha),
      lf = lengths(f.D, r, alpha);
    if (lb[0] <= 0 || lf[0] <= 0) return;
    // Fermat's normal is parallel to (b-C)+(lb/lf)*(f-C).
    const ratio = [lb[0] / lf[1], lb[1] / lf[0]];
    const normalBox = C.map((_, k) => {
      const values = ratio.flatMap((t) => f.relative[k].map((x) => t * x));
      return [b.relative[k][0] + Math.min(...values) - pad, b.relative[k][1] + Math.max(...values) + pad];
    });
    const hitBox = normalBox.map(([lo, hi], k) => {
      const other = normalBox.filter((_, i) => i !== k);
      return [lo, hi].map((x, j) => {
        const sum = other.reduce((n, q) => n + (x * (j ? 1 : -1) > 0 ? sqmin : sqmax)(q), 0);
        const d = Math.sqrt(x * x + sum);
        return (d ? (r * x) / d : j ? r : -r) + (j ? pad : -pad);
      });
    });
    // The exact denominator of the Fermat normal bounds each ordinate
    // even if the normal box contains a direction the physical rays cannot take.
    const curvature = alpha.map((a) => (2 * Math.cos(a)) / r);
    for (let k = 0; k < 3; k++)
      for (const j of [0, 1]) {
        const values = [];
        for (const L of lb)
          for (const H of lf)
            for (const kappa of curvature) {
              values.push((b.relative[k][j] / L + f.relative[k][j] / H) / (1 / L + 1 / H + kappa));
            }
        const limit = (j ? Math.max : Math.min)(...values) + (j ? pad : -pad);
        hitBox[k][j] = (j ? Math.min : Math.max)(limit, hitBox[k][j]);
      }
    return {
      every,
      alpha,
      lb,
      lf,
      hitBox,
    };
  }
  const initial = opticalGeometry(field.box);
  if (!initial) return;
  const { alpha, hitBox } = initial;
  const F = field.box.map(([l, h], i) => (h + l) / 2 - C[i]);
  const axisIndex = A.findIndex((x) => x),
    depthRange = field.box[axisIndex].map((x) => x - C[axisIndex]);
  const zr = field.box[axial].map((x) => x - C[axial]),
    span = zr[1] - zr[0];
  function sheetVisibility(geometry, range) {
    const { alpha, hitBox, every } = geometry;
    const mid = hitBox.map(([l, h]) => (l + h) / 2),
      half = hitBox.map(([l, h]) => (h - l) / 2);
    // Eliminate the contact point from the line predicate. For specular
    // reflection n is parallel to B+(lb/lf)F. Its norm is
    // 2 lb cos(alpha)+r(1+lb/lf). Thus the same oriented outgoing
    // line passes through C+rB/(2 lb cos(alpha)+r) and the floor point.
    // lb*cos(alpha) is increasing in both D and cos(alpha):
    // d(u*lb)/du = lb² / sqrt(D²-r²+r²u²).
    function virtualAt(D, a) {
      const c = Math.cos(a),
        length = Math.sqrt(D * D - (r * Math.sin(a)) ** 2) - r * c;
      return r / (2 * length * c + r);
    }
    const virtualScale = [virtualAt(b.D[1], alpha[0]) - pad, virtualAt(b.D[0], alpha[1]) + pad];
    const virtual = b.relative.map((bounds) => {
      const values = virtualScale.flatMap((t) => bounds.map((x) => x * t));
      return [Math.min(...values) - pad, Math.max(...values) + pad];
    });
    const zr = range,
      span = zr[1] - zr[0];
    const visible = [[[...zr]], [[...zr]]];
    function extent(e, z) {
      const extremes = [Infinity, -Infinity];
      for (const x of depthRange) {
        const v = F.slice();
        v[axial] = z;
        v[axisIndex] = x;
        const gradient = sub(cross(v, e.m), e.d);
        const center = dot(e.d, v) + virtual.reduce((s, [l, h], k) => s + (l + h) * 0.5 * gradient[k], 0),
          err =
            virtual.reduce((s, [l, h], k) => s + (h - l) * 0.5 * Math.abs(gradient[k]), 0) +
            pad * (1 + oneNorm(gradient) + oneNorm(e.d) * oneNorm(v));
        extremes[0] = Math.min(extremes[0], center - err);
        extremes[1] = Math.max(extremes[1], center + err);
      }
      work.endpointBounds += 2;
      return extremes;
    }
    for (const sheet of lines.blockers) {
      const center = sheet.height + dot(sheet.n, mid),
        width = half.reduce((s, v, k) => s + v * Math.abs(sheet.n[k]), 0) + pad;
      if (center + width < 0) continue;
      const excluded = [[...zr], [...zr]];
      if (center - width < 0) excluded[1] = [];
      for (const e of sheet.edges) {
        const a = extent(e, zr[0]),
          b = extent(e, zr[1]);
        work.sheetConditions++;
        for (const j of [0, 1]) {
          if (!excluded[j].length) continue;
          const l = a[1 - j],
            h = b[1 - j];
          if (l < 0 && h < 0) excluded[j] = [];
          else if (l < 0)
            excluded[j][0] = Math.max(excluded[j][0], zr[0] + (span * -l) / (h - l) + (j ? pad : -pad));
          else if (h < 0)
            excluded[j][1] = Math.min(excluded[j][1], zr[0] + (span * l) / (l - h) + (j ? -pad : pad));
          if (excluded[j][0] >= excluded[j][1]) excluded[j] = [];
        }
        if (!excluded[0].length) break;
      }
      for (const j of [0, 1]) if (excluded[j].length) visible[j] = remove(visible[j], [excluded[j]]);
    }
    const contact = lines.contacts.some((c) =>
      c.point.every((v, k) => v - C[k] >= hitBox[k][0] - c.collar && v - C[k] <= hitBox[k][1] + c.collar),
    );
    if (!every || contact) visible[0] = [];
    return { visible, virtual };
  }
  const { visible, virtual } = sheetVisibility(initial, zr);
  // Isolate the uncertain locations of physical sheet ends. On such an
  // interval the virtual viewpoint has a smaller range. One restriction
  // encloses the same switch without laying out angular or floor bands.
  const ambiguous = remove(visible[1], visible[0]);
  const possible = [...visible[0]],
    certain = [...visible[0]];
  for (const [l, h] of ambiguous) {
    if (h - l >= span - pad || h - l < pad) {
      possible.push([l, h]);
      continue;
    }
    const domain = field.box.slice();
    domain[axial] = [C[axial] + l, C[axial] + h];
    const range = opticalGeometry(domain);
    if (!range) {
      possible.push([l, h]);
      continue;
    }
    const clipped = sheetVisibility(range, [l, h]).visible;
    possible.push(...clipped[1]);
    certain.push(...clipped[0]);
  }
  function merge(parts) {
    const support = [];
    for (const p of parts.sort((a, b) => a[0] - b[0])) {
      const prev = support.at(-1);
      if (prev && p[0] <= prev[1]) prev[1] = Math.max(prev[1], p[1]);
      else support.push([...p]);
    }
    return support;
  }
  visible[0] = merge(certain);
  visible[1] = merge(possible);

  const n = scale(rec.n, side ? -1 : 1),
    receiverHeight = b.corners.map((p) => dot(p, n));
  const floorY = dot(N, F);
  const kernel = [
    [0, 0, 0],
    [0, 0, 0],
  ];
  // Each surviving axial interval ends at a physical sheet condition.
  // Restrict the optical envelope to this support before bounding its density.
  const envelopes = [{ lo: zr[0], hi: zr[1], value: initial }];
  for (const j of [0, 1])
    for (const [l, h] of visible[j]) {
      const domain = field.box.slice();
      domain[axial] = [C[axial] + l, C[axial] + h];
      let physical = envelopes.find((e) => e.lo === l && e.hi === h)?.value;
      if (!physical) {
        physical = opticalGeometry(domain);
        if (!physical) return;
        envelopes.push({ lo: l, hi: h, value: physical });
      }
      const { alpha, lb, lf, hitBox } = physical;
      const Fresnel = reflectance(alpha, ball.m.ior);
      const hitDot = (dir) => hitBox.reduce((s, q, k) => s + dir[k] * q[dir[k] >= 0 ? j : 1 - j], 0);
      const cosineB = Math.min(
        1,
        Math.max(0, (hitDot(n) - (j ? Math.min : Math.max)(...receiverHeight)) / lb[1 - j]),
      );
      const altitude = Math.max(0, hitDot(N) - floorY);
      const cLow = Math.cos(alpha[1]),
        cHigh = Math.cos(alpha[0]);
      const rr = r / lf[1 - j],
        radial = Math.sqrt(1 + rr * rr + 2 * rr * (j ? cHigh : cLow));
      const inverseLengths = 1 / lb[j] + 1 / lf[j];
      // Differentiate the specular Fermat condition in the tangent plane.
      // The meridional and transverse Hessian eigenvalues are
      // (1/lb+1/lf)*cos²(alpha)+2*cos(alpha)/r and (1/lb+1/lf)+2*cos(alpha)/r.
      // After cancelling cos²(alpha), the product is
      // 4/r² + 2A/r*(c+1/c) + A². This expression is regular at normal incidence.
      const c = j ? cHigh : cLow;
      const determinant = 4 / (r * r) + ((2 * inverseLengths) / r) * (c + 1 / c) + inverseLengths ** 2;
      const weight = (cosineB * altitude * radial ** 3 * Fresnel[j]) / (pi * lb[1 - j] ** 2 * determinant);
      const hsq = floorY ** 2 + (j ? sqmin : sqmax)(depthRange);
      function primitive(z) {
        work.axialPrimitives++;
        return z / (hsq * Math.sqrt(hsq + z * z));
      }
      const axialWeight = Math.max(0, primitive(h) - primitive(l) + (j ? pad : -pad));
      field.sigma.forEach(
        (v, c) =>
          (kernel[j][c] +=
            rec.m.color[c] *
            weight *
            axialWeight *
            Math.exp(-v * (lf[1 - j] + lb[1 - j])) *
            (1 + (j ? 1 : -1) * 2e-8)),
      );
    }
  function at(t, s, spectrum) {
    if (
      spectrum?.length !== 3 ||
      !spectrum.every((x) => Number.isFinite(x) && x >= 0) ||
      (!field.shutter && s !== 0)
    )
      return;
    const M = field.measure.at(t, s);
    if (!M) return;
    return kernel.map((g, j) => g.map((v, c) => (v * M.supply[j][c] * spectrum[c]) / span));
  }
  function outgoing(t, s, spectrum) {
    const interval = at(t, s, spectrum);
    if (!interval) return;
    const sealed = Object.freeze(interval.map((row) => Object.freeze(row))),
      zero = Object.freeze([0, 0, 0]),
      dark = Object.freeze([zero, zero]);
    return (p, wo) => {
      if (
        p?.length !== 3 ||
        wo?.length !== 3 ||
        !wo.every(Number.isFinite) ||
        !p.every((x, k) => x >= box[k][0] && x <= box[k][1])
      )
        return;
      return dot(wo, n) > 0 ? sealed : dark;
    };
  }
  return { kernel, span, visible, hitBox, virtual, alpha, work, ms: performance.now() - start, at, outgoing };
}

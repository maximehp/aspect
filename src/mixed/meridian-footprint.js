import { combineReturnPrograms } from './seat-edge-return.js';
// Integrate projected azimuth on the forward sphere orbit. Floor depth,
// floor edges and intervening facets are inequalities on the SAME outgoing
// line. At a fold this measure stays finite: it never divides by the
// derivative of the scattering angle.
import { dot, sub, scale, add, unit, frame, cross } from './geometry.js';
import { exposedDepthFraction } from './finite-source-quantiles.js';
import { azimuthDepthMeasure } from './azimuth-depth-measure.js';
import { arcs, intersect, remove, fresnelBand } from './sphere-carrier-measure.js';
const pi = Math.PI,
  tau = 2 * pi,
  pad = 2e-10,
  mag = (v) => Math.hypot(...v),
  full = [[0, tau]];
const zero = () => [0, 0, 0];
const midpoint = (b) => b.map(([l, h]) => (l + h) / 2);
function cosRange(l, h) {
  if (h - l >= tau) return [-1, 1];
  const a = Math.cos(l),
    b = Math.cos(h);
  return [
    Math.ceil((l - pi) / tau) <= Math.floor((h - pi) / tau) ? -1 : Math.min(a, b) - pad,
    Math.ceil(l / tau) <= Math.floor(h / tau) ? 1 : Math.max(a, b) + pad,
  ];
}
function distanceRange(box, C) {
  return [
    mag(box.map(([l, h], k) => Math.max(0, l - C[k], C[k] - h))) - pad,
    mag(box.map(([l, h], k) => Math.max(Math.abs(l - C[k]), Math.abs(h - C[k])))) + pad,
  ];
}
function union(intervals) {
  const result = [];
  for (const [l, h] of intervals.toSorted((a, b) => a[0] - b[0])) {
    const p = result.at(-1);
    if (p && p[1] >= l) p[1] = Math.max(p[1], h);
    else result.push([l, h]);
  }
  return result;
}
function orbitPhases(a, b, sl, sh, db, R, k, eta) {
  // Phase theta + pi - j*alpha - k*rot is concave on [0,pi/2].
  // End values bound its minimum. Supporting tangents bound its maximum.
  const r0 = pi - 2 * Math.asin(sl / eta),
    r1 = pi - 2 * Math.asin(sh / eta);
  const common = (d, s, rot) => Math.asin((R * s) / d) + pi - k * rot;
  const flo = common(db[1], sl, r0),
    fhi = common(db[1], sh, r1);
  const glo = common(db[0], sl, r0),
    ghi = common(db[0], sh, r1);
  function derivative(x, s) {
    const c = Math.cos(x);
    return c * (R / Math.sqrt(db[0] ** 2 - (R * s) ** 2) + (2 * k) / Math.sqrt(eta ** 2 - s * s));
  }
  const d0 = derivative(a, sl),
    d1 = derivative(b, sh);
  function phase(j) {
    const low = Math.min(flo - j * a, fhi - j * b) - pad;
    const high =
      Math.min(glo - j * a + Math.max(0, d0 - j) * (b - a), ghi - j * b + Math.max(0, j - d1) * (b - a)) +
      pad;
    const [cl, ch] = cosRange(low, high),
      [sn, sx] = cosRange(low - pi / 2, high - pi / 2);
    return { c: (cl + ch) / 2, s: (sn + sx) / 2, cr: (ch - cl) / 2, sr: (sx - sn) / 2 };
  }
  return { dir: phase(2), normal: phase(1) };
}
function lineHarmonic(e, dir, R, blo, br, sh, axisErr) {
  // Rotate the frame by the minimal rotation taking v to the actual
  // axis. Its rotation axis is transverse to v. Thus a transverse
  // projection changes to first order only through the axial component.
  const axisShift = e.perp * axisErr + (e.nd * axisErr ** 2) / 2;
  const planeShift = Math.abs(e.dv) * axisErr + (e.nd * axisErr ** 2) / 2;
  return {
    a: e.dv * dir.c,
    x: dir.s * e.du - R * blo * e.pu,
    y: dir.s * e.dz - R * blo * e.pz,
    ea: Math.abs(e.dv) * dir.cr + axisShift * (Math.abs(dir.c) + dir.cr) + pad * (1 + e.nd),
    er:
      e.perp * dir.sr +
      planeShift * (Math.abs(dir.s) + dir.sr) +
      R * (br * e.mp + sh * (Math.abs(e.mv) * axisErr + (e.nm * axisErr ** 2) / 2)) +
      pad * (1 + e.nd + R * e.nm),
  };
}
function thresholds(q, depth, count) {
  return [0, 1].map((j) =>
    q.levels.map((group, side) =>
      Array.from({ length: count }, (_, i) => {
        const x = group[i + 1 - j][j ^ side];
        return side
          ? x <= depth[0]
            ? true
            : x >= depth[1]
              ? false
              : x
          : x >= depth[1]
            ? true
            : x <= depth[0]
              ? false
              : x;
      }),
    ),
  );
}
function projectedMass(parts, cosine, sign, work) {
  let value = 0;
  for (const [l, h] of parts) {
    work.arcIntegrals++;
    value += Math.max(
      0,
      ((cosine.a + sign * cosine.ea) * (h - l) +
        cosine.x * (Math.sin(h) - Math.sin(l)) +
        cosine.y * (Math.cos(l) - Math.cos(h))) /
        tau +
        sign * pad,
    );
  }
  return value;
}
function tangentMass(folds, cuts, work, middle, count) {
  const foldMass = [zero(), zero()];
  for (const { mid, speed, cosine, supports, gains, missing } of folds) {
    work.bands++;
    for (const j of [0, 1]) {
      const support = supports[j],
        sign = j ? 1 : -1;
      if (!support.length) continue;
      const whole = projectedMass(support, cosine, sign, work);
      let lit = 0;
      for (const [side, group] of cuts[j].entries())
        if (missing[side])
          for (const x of group) {
            if (x === true) {
              lit += whole;
              continue;
            }
            if (x === false) continue;
            work.predicates++;
            const d = x - middle,
              m = side ? 1 : -1;
            const err = mid.ea + mid.er + Math.abs(d) * (speed.ea + speed.er) + pad;
            const accepted = arcs(
              m * (mid.a - d * speed.a) + sign * err,
              m * (mid.x - d * speed.x),
              m * (mid.y - d * speed.y),
              !!j,
            );
            lit += projectedMass(intersect(support, accepted), cosine, sign, work);
          }
      lit = Math.max(0, Math.min(whole, lit / count));
      for (let c = 0; c < 3; c++) foldMass[j][c] += lit * gains[j][c];
    }
  }
  return foldMass;
}
export function meridianFootprint(lines, ball, incident, rec, side, box, orders, rest, status, options = {}) {
  const start = performance.now();
  if (!lines || !incident.quantiles || status !== 'clear') return;
  const { C, R, N, H } = lines,
    center = midpoint(box),
    D = mag(sub(C, center)),
    v = unit(sub(C, center)),
    [u, z] = frame(v),
    mu = cross(v, u),
    mz = cross(v, z),
    db = distanceRange(box, C),
    df = distanceRange(incident.box, C);
  if (db[0] <= R || df[0] <= R) return;
  const width = mag(box.map(([l, h]) => (h - l) / 2));
  const axisErr = 2 * Math.sin(Math.asin(Math.min(1, width / D)) / 2) + pad;
  const n = scale(rec.n, side ? -1 : 1),
    ng = [dot(n, v), dot(n, u), dot(n, z)];
  const eta = ball.m.ior,
    sig = ball.region.sigma;
  const span = options.angleWidth ?? 0.003,
    count = options.emitterMasses ?? 8;
  if (!(span >= 0.0001 && span <= 0.2) || !Number.isInteger(count) || count < 1 || count > 64) return;
  function project(e) {
    const dv = dot(e.d, v),
      du = dot(e.d, u),
      dz = dot(e.d, z),
      pu = dot(e.m, mu),
      pz = dot(e.m, mz);
    return {
      dv,
      du,
      dz,
      pu,
      pz,
      nd: mag(e.d),
      perp: Math.hypot(du, dz),
      nm: mag(e.m),
      mp: Math.hypot(pu, pz),
      mv: dot(e.m, v),
    };
  }
  const edges = [lines.upperPlane, ...lines.directEdges].map(project);
  const sheets = lines.blockers.map((s) => ({
    height: s.height,
    n: [dot(s.n, v), dot(s.n, u), dot(s.n, z)],
    edges: s.edges.map(project),
  }));
  const floorArea = incident.box.reduce((v, [l, h], k) => (N[k] ? v : v * (h - l)), 1);
  const covers = orders.map((row) =>
    row.intervals
      ? { ...row }
      : {
          k: row.k,
          // The reciprocal envelope already proves a per-order upper mass.
          // Spend less impact precision on orders whose entire supply is small.
          potential: Math.max(...row.density.map((v, c) => v * floorArea + row.fold[c])),
          intervals: union(row.branches.map((b) => [b.a, b.z])),
        },
  );
  const peak = Math.max(...covers.map((row) => row.potential));
  function step(row) {
    return !row.k || options.adaptive === false || !peak
      ? span
      : Math.min(0.16, span * Math.sqrt(peak / Math.max(row.potential, 1e-30)));
  }

  const stats = {
    orders: covers.length,
    incidenceComponents: covers.reduce((s, o) => s + o.intervals.length, 0),
    angleWidth: span,
    emitterMasses: count,
  };
  const axis = incident.depthAxis;
  if (!axis) return;
  const depth = incident.box[axis.findIndex((x) => x !== 0)]
    .map((x) => x * axis.find((y) => y !== 0))
    .sort((a, b) => a - b);
  const middle = (depth[0] + depth[1]) / 2;

  const work = {
    bands: 0,
    empty: 0,
    predicates: 0,
    arcIntegrals: 0,
    depthTests: 0,
    regularDepths: 0,
    unresolved: 0,
  };
  const makeCut = (x) => project({ d: add(scale(axis, H), scale(N, x - dot(axis, C))), m: cross(N, axis) });
  const midEdge = makeCut(middle),
    extent = depth[1] - depth[0];
  const uniformStrip = {
    center: middle,
    fraction: (l, h, upper) =>
      Math.min(
        1,
        Math.max(0, (Math.min(depth[1], h) - Math.max(depth[0], l)) / extent + (upper ? pad : -pad)),
      ),
  };
  if (!incident.monotoneHeight) return;
  const configurations = incident.travel.flatMap((t) => (incident.shutter?.range ?? [0]).map((s) => [t, s]));
  const extremes = configurations.map(([t, s]) => incident.quantiles(t, count, s));
  const widths = configurations.map(([t, s]) => incident.measure.at(t, s).sideWidths);
  const sweep = [
    Math.min(depth[1], Math.max(...extremes.map((q) => q.levels[0][0][1])) + pad),
    Math.max(depth[0], Math.min(...extremes.map((q) => q.levels[1][0][0])) - pad),
  ];
  work.sourceFractions = 0;
  const ranges = sweep.map((edge, j) => {
    const center = (edge + depth[j]) / 2;
    const W = [Math.min(...widths.map((x) => x[j][0])), Math.max(...widths.map((x) => x[j][1]))];
    return {
      mid: makeCut(center),
      radius: Math.abs(edge - depth[j]) / 2,
      center,
      fraction: exposedDepthFraction(extremes, j, W, work),
    };
  });
  const lateral = edges.filter((_, i) => !i || mag(cross(lines.directEdges[i - 1].m, cross(N, axis))) > pad);
  // Every physical floor hit, receiver and sphere centre share the
  // meridian plane. Project the entire rectangular donor onto that plane
  // bundle before asking any sheet about visibility. Convex combinations
  // of the four projected corners remain inside a wedge narrower than pi.
  const pole = sub(midpoint(incident.box), C),
    phi0 = Math.atan2(dot(pole, z), dot(pole, u));
  let left = Infinity,
    right = -Infinity;
  for (let i = 0; i < 8; i++) {
    const p = sub(
      incident.box.map((b, k) => b[(i >> k) & 1]),
      C,
    );
    const x = dot(p, u),
      y = dot(p, z),
      r = Math.hypot(x, y);
    const err = axisErr * (Math.abs(dot(p, v)) + (mag(p) * axisErr) / 2) + pad;
    if (r <= err) {
      left = -pi;
      right = pi;
      break;
    }
    const diff = Math.atan2(y, x) - phi0,
      center = phi0 + Math.atan2(Math.sin(diff), Math.cos(diff));
    const half = Math.asin(err / r) + pad;
    left = Math.min(left, center - half);
    right = Math.max(right, center + half);
  }
  let feasible = full;
  if (right - left < pi) {
    const mid = (left + right) / 2,
      cut = -Math.cos((right - left) / 2);
    feasible = union([
      ...arcs(cut, Math.cos(mid), Math.sin(mid), true),
      ...arcs(cut, -Math.cos(mid), -Math.sin(mid), true),
    ]);
  }
  stats.meridianFraction = feasible.reduce((n, [l, h]) => n + (h - l) / tau, 0);
  let contactClear = feasible;
  for (const contact of lines.contacts) {
    const w = sub(contact.point, C),
      r = contact.collar + mag(w) * axisErr;
    const x = dot(w, mu),
      y = dot(w, mz);
    contactClear = remove(contactClear, intersect(arcs(r, x, y, true), arcs(r, -x, -y, true)));
  }
  const second = options.second?.accepted?.length ? options.second : undefined;
  if (second) {
    const row = covers.find((r) => r.k === second.order);
    if (row)
      row.intervals = remove(
        row.intervals,
        second.accepted.map((p) => p.incidence),
      );
  }
  const axialFront = incident.axialUniformSupport && options.stripFront;
  if (axialFront) stats.axialFront = axialFront.work;
  const bandCount = covers
    .filter((row) => row.k || !axialFront)
    .reduce(
      (s, r) => s + r.intervals.reduce((n, [l, h]) => n + Math.max(1, Math.ceil((h - l) / step(r))), 0),
      0,
    );
  if (bandCount > 40000) return;
  const uniform = [zero(), zero()],
    prepared = [];
  if (options.audit) stats.orderWork = [];
  for (const row of covers) {
    const previous = options.audit && { ...work };
    const { k, intervals } = row;
    const density = [0, 1].map(() => [zero(), zero()]),
      mass = [zero(), zero()],
      folds = [];
    if (!k && axialFront) {
      // Its kernel integrates the entire visible axial extent per metre
      // of exposed width. The two rounded shadow limbs share that law.
      for (const j of [0, 1])
        for (let c = 0; c < 3; c++) {
          for (const limb of [0, 1]) density[limb][j][c] = axialFront.kernel[j][c];
          mass[j][c] = axialFront.kernel[j][c] * extent;
        }
    }
    for (const [l, h] of !k && axialFront ? [] : intervals) {
      const bands = Math.max(1, Math.ceil((h - l) / step(row)));
      for (let i = 0; i < bands; i++) {
        work.bands++;
        const a = l + ((h - l) * i) / bands,
          b = l + ((h - l) * (i + 1)) / bands,
          sl = Math.sin(a),
          sh = Math.sin(b);
        const blo = (sl + sh) / 2,
          br = (sh - sl) / 2,
          tl = Math.asin((R * sl) / db[1]),
          th = Math.asin((R * sh) / db[0]);
        const tan = (Math.tan(tl) + Math.tan(th)) / 2;
        const ge = axisErr * (1 + Math.tan(th)) + (Math.tan(th) - Math.tan(tl)) / 2 + pad;
        const { dir, normal } = orbitPhases(a, b, sl, sh, db, R, k, eta);
        const harmonic = (e) => lineHarmonic(e, dir, R, blo, br, sh, axisErr);
        function event(e, out) {
          work.predicates++;
          const h = harmonic(e);
          return arcs(h.a + (out ? 1 : -1) * (h.ea + h.er), h.x, h.y, out);
        }
        const supports = [[], []],
          extended = [[], []];
        for (const j of [1, 0]) {
          if (!j && !extended[1].length) break;
          const out = !!j;
          let support = out ? feasible : contactClear;
          for (const e of lateral) {
            support = intersect(support, event(e, out));
            if (!support.length) break;
          }
          if (!support.length) continue;
          for (const s of sheets) {
            const [nv, nu, nz] = s.n,
              normalErr = R * (Math.abs(nv) * normal.cr + Math.hypot(nu, nz) * normal.sr + axisErr) + pad;
            let shadow = intersect(
              support,
              arcs(
                s.height + R * normal.c * nv + (out ? -normalErr : normalErr),
                R * normal.s * nu,
                R * normal.s * nz,
                !out,
              ),
            );
            for (const e of s.edges) {
              if (!shadow.length) break;
              shadow = intersect(shadow, event(e, !out));
            }
            if (shadow.length) support = remove(support, shadow);
            if (!support.length) break;
          }
          extended[j] = intersect(support, arcs(ng[0] + (out ? ge : -ge), tan * ng[1], tan * ng[2], out));
          supports[j] = extended[j];
          for (const e of edges)
            if (!lateral.includes(e) && supports[j].length)
              supports[j] = intersect(supports[j], event(e, out));
        }
        if (!supports[1].length) {
          work.empty++;
          continue;
        }
        const law = fresnelBand(a, b, eta),
          dt = (sh - sl) * (sh + sl);
        // Entry and exit share the *same* Fresnel reflectance. Their
        // product has one maximum on [0,1], even arbitrarily near grazing.
        const powerMass = (f) => (1 - f) ** 2 * f ** (k - 1);
        const F = law.R,
          peakF = (k - 1) / (k + 1);
        const weights = k
          ? [Math.min(powerMass(F[0]), powerMass(F[1])), powerMass(Math.max(F[0], Math.min(F[1], peakF)))]
          : F;
        const lengths = [0, 1].map((j) =>
          Math.max(
            0,
            Math.sqrt(db[j] ** 2 - (R * (j ? sl : sh)) ** 2) +
              Math.sqrt(df[j] ** 2 - (R * (j ? sl : sh)) ** 2) -
              2 * R * Math.cos(j ? b : a),
          ),
        );
        const cosine = { a: ng[0], x: tan * ng[1], y: tan * ng[2], ea: ge, er: 0 };
        const speed = harmonic(edges[0]);
        const mid = harmonic(midEdge);
        const rho = ranges.map((r) =>
          azimuthDepthMeasure(harmonic(r.mid), speed, cosine, r.radius, extended, work, r),
        );
        const unitRho = azimuthDepthMeasure(mid, speed, cosine, extent / 2, extended, work, uniformStrip);
        const gains = [zero(), zero()];
        for (const j of [0, 1]) {
          const support = supports[j];
          const arcsMass = projectedMass(support, cosine, j ? 1 : -1, work);
          const unitMass = unitRho ? (j ? Math.min : Math.max)(arcsMass, extent * unitRho[j]) : arcsMass;
          for (let c = 0; c < 3; c++) {
            const f = j ? 1 + 2e-8 : 1 - 2e-8;
            const g =
              dt *
              (R / db[1 - j]) ** 2 *
              rec.m.color[c] *
              Math.exp(-incident.sigma[c] * lengths[1 - j]) *
              weights[j] *
              (k ? Math.exp(-2 * k * R * sig[c] * law.ct[1 - j]) : 1) *
              f;
            for (let i = 0; i < 2; i++) if (rho[i]) density[i][j][c] += g * rho[i][j];
            gains[j][c] = g;
            mass[j][c] += g * unitMass;
          }
        }
        if (rho.some((r) => !r)) {
          // Only an azimuth tangency needs the moving source thresholds.
          // Retain the line coefficients and analytic arcs of its visibility.
          // This interval represents a continuum of impacts, including folds.
          work.unresolved++;
          folds.push({ mid, speed, cosine, supports, gains, missing: rho.map((r) => !r) });
        }
      }
    }
    if (previous)
      stats.orderWork.push({
        k,
        ...Object.fromEntries(Object.keys(work).map((name) => [name, work[name] - previous[name]])),
      });
    prepared.push({ k, density, mass, folds });
    for (const j of [0, 1]) for (let c = 0; c < 3; c++) uniform[j][c] += mass[j][c];
  }
  for (let c = 0; c < 3; c++) uniform[1][c] += rest[c];
  // A unit incoming field includes every depth even with a dark lamp.
  // Bound its return independently of the shadow for the feedback operator.
  for (const op of second?.accepted ?? [])
    for (const b of op.branches)
      for (let c = 0; c < 3; c++)
        uniform[1][c] +=
          (op.incidence[1] - op.incidence[0]) *
          extent *
          Math.min(b.gains[1][c], b.averaged?.[c] ?? Infinity) *
          (1 + pad);

  Object.assign(stats, {
    setup: work,
    proofScalarOperands: prepared.reduce(
      (sum, r) => sum + 19 + r.folds.reduce((n, f) => n + 23 + f.supports.flat().length * 2, 0),
      0,
    ),
  });
  // For perpendicular source travel each side's exposed fraction is
  // monotone at every depth. Clamp each threshold separately at its
  // two physical travel limits before integrating; the sides can move
  // in opposite directions. This bounds every intermediate configuration.

  const sweepWork = {
    bands: 0,
    predicates: 0,
    arcIntegrals: 0,
    quantileEvaluations: extremes.reduce((s, q) => s + q.evaluations, 0),
  };
  const sweptCuts = thresholds(
    {
      levels: [0, 1].map((side) =>
        extremes[0].levels[side].map((pair, i) => {
          const pairs = extremes.map((q) => q.levels[side][i]);
          return [Math.min(...pairs.map((v) => v[0])), Math.max(...pairs.map((v) => v[1]))];
        }),
      ),
    },
    depth,
    count,
  );
  const combined = {
    density: [0, 1].map(() => [zero(), zero()]),
    mass: [zero(), zero()],
    swept: [zero(), zero()],
  };
  for (const row of prepared) {
    row.swept = tangentMass(row.folds, sweptCuts, sweepWork, middle, count);
    row.folds.length = 0;
    for (let j = 0; j < 2; j++)
      for (let c = 0; c < 3; c++) {
        combined.mass[j][c] += row.mass[j][c];
        combined.swept[j][c] += row.swept[j][c];
        for (let s = 0; s < 2; s++) combined.density[s][j][c] += row.density[s][j][c];
      }
  }
  const audit = options.audit === true;
  if (!audit) prepared.length = 0;
  stats.sweepSetup = sweepWork;
  stats.retainedResponseScalars = 24 + 3 + 6;
  stats.retainedIncidenceEndpoints = 2 * stats.incidenceComponents;
  stats.ms = performance.now() - start;
  function integral(t, power, source = incident) {
    if (source !== incident && source.shutterFamily !== incident) return;
    const start = performance.now(),
      measure = source.measure.at(t);
    if (!measure?.sideWidths || power?.length !== 3 || !power.every((x) => Number.isFinite(x) && x >= 0))
      return;
    const exposed = source.exposedSides(t),
      lit = exposed.some(Boolean);
    const width = measure.sideWidths.map((x, k) => (exposed[k] ? x : [0, 0])),
      smooth = source.smoothRange;
    const work = {
      bands: 0,
      predicates: 0,
      arcIntegrals: 0,
      quantileEvaluations: 0,
      combinedLaws: 1,
      auditOrders: prepared.length,
    };
    const byOrder = [];
    const errorTerms = { regular: [zero(), zero()], tangent: [zero(), zero()], smooth: zero(), tail: zero() };
    function value({ density, mass, swept }, explain) {
      const foldMass = swept;
      const sum = [zero(), zero()];
      for (const j of [0, 1])
        for (let c = 0; c < 3; c++) {
          // Roundoff of the finite-emitter CDF displaces at most this
          // fraction of unoccluded source area on each side of the shadow.
          const regular = density[0][j][c] * width[0][j] + density[1][j][c] * width[1][j],
            singular = foldMass[j][c];
          const physical = !lit
            ? 0
            : Math.max(
                0,
                Math.min(
                  j ? mass[1][c] : Infinity,
                  regular + singular + (j ? 1 : -1) * 2 * source.areaRound * mass[1][c],
                ),
              );
          sum[j][c] = physical * smooth[j][c] * power[c];
          if (!explain) continue;
          errorTerms.regular[j][c] += regular * smooth[0][c] * power[c];
          errorTerms.tangent[j][c] += singular * smooth[0][c] * power[c];
          if (j) errorTerms.smooth[c] += physical * (smooth[1][c] - smooth[0][c]) * power[c];
        }
      return sum;
    }
    const direct = value(combined, true);
    for (const row of prepared) byOrder.push({ k: row.k, interval: value(row, false) });
    const tail = rest.map((v, k) => (lit ? v : 0) * smooth[1][k] * power[k]);
    for (let c = 0; c < 3; c++) {
      direct[1][c] += tail[c];
      errorTerms.tail[c] = tail[c];
    }
    const complement = direct.map((row) => row.slice());
    const pieces = (second?.accepted ?? []).map((op) =>
      op.outgoing(t, source.displacement ?? 0, power, measure),
    );
    if (pieces.some((p) => !p)) return;
    for (const piece of pieces)
      for (const j of [0, 1])
        for (let c = 0; c < 3; c++) {
          direct[j][c] += piece.whole[j][c];
          const r = byOrder.find((row) => row.k === second.order);
          if (r) r.interval[j][c] += piece.whole[j][c];
        }
    const local = pieces.length ? combineReturnPrograms(pieces, box, n) : undefined;
    work.ms = performance.now() - start;
    return {
      local,
      complement,
      direct,
      supply: measure.supply,
      maximum: lit ? smooth[1] : zero(),
      unit: uniform,
      tail,
      byOrder,
      errorTerms,
      work,
    };
  }
  return {
    integral,
    stats,
    unit: uniform,
    rebind: (field) =>
      meridianFootprint(lines, ball, field, rec, side, box, orders, rest, status, {
        ...options,
        stripFront: undefined,
        second: undefined,
      }),
  };
}

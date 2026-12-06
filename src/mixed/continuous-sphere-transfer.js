import { seatEdgeReturn, prepareReturnFamily } from './seat-edge-return.js';
import { frontStripTransfer } from './front-strip-transfer.js';
import { meridianFootprint } from './meridian-footprint.js';
// Lift a bounded planar incident field through a homogeneous spherical
// interface. The returned component only includes exterior legs ending in
// that field's domain. Other terminal fields are additive operands.
import { dot, sub, scale, add, at, unit, cross as crossForOrbit } from './geometry.js';
import { exitMeasures, prepareExitTail } from './sphere-exit-measure.js';
import { reflectionMeasure } from './sphere-reflection-measure.js';
import { pencilEnvelope } from './pencil-envelope.js';
import { prepareSphereCarrier } from './sphere-carrier-field.js';
import { prepareSphereDonorSupport } from './sphere-donor-support.js';
const mag = (v) => Math.hypot(...v),
  eps = 3e-11;
const corners = (box) => Array.from({ length: 8 }, (_, i) => box.map((v, k) => v[(i >> k) & 1]));
function coords(n, d) {
  const c = Math.min(1, Math.max(0, -dot(n, d))),
    alpha = Math.atan2(mag(at(d, n, c)), c);
  return { alpha, e: unit(at(d, n, c)) };
}
function interfaceLaw(alpha, ior) {
  const c = Math.cos(alpha),
    beta = Math.asin(Math.sin(alpha) / ior),
    ct = Math.cos(beta);
  const s = (c - ior * ct) / (c + ior * ct),
    p = (ior * c - ct) / (ior * c + ct);
  return { rot: Math.PI - 2 * beta, ct, R: (s * s + p * p) / 2 };
}
const circle = (n, e, angle) => add(scale(n, Math.cos(angle)), scale(e, Math.sin(angle)));
function lowerSupport(s, n) {
  if (s.vertices) return Math.min(...s.vertices.map((p) => dot(p, n)));
  if (s.axes)
    return (
      dot(s.center, n) -
      s.fillet * mag(n) -
      s.axes.reduce((z, u, i) => z + Math.abs(dot(u, n)) * (s.halfSize[i] - s.fillet), 0)
    );
  return dot(s.center, n) - s.radius * mag(n);
}
export function compileSphereTransfer(g, ball, incident, domain, stats = {}) {
  const start = performance.now(),
    { point, direction: d, pointRadius, angleRadius, tolerance } = domain;
  const miss = (s) => {
    stats.decline = s;
  };
  if (
    ball.m.kind !== 'dielectric' ||
    !(ball.m.ior > 1) ||
    ball.region.scattering.some((x) => x !== 0) ||
    !incident
  )
    return miss('unsupported interface');
  if (
    !(pointRadius >= 0 && angleRadius >= 0 && tolerance > 0) ||
    !Number.isFinite(pointRadius + angleRadius + tolerance) ||
    Math.abs(mag(sub(point, ball.center)) - ball.radius) > 1e-9 ||
    Math.abs(mag(d) - 1) > 1e-10
  )
    return miss('invalid interface domain');
  const r = ball.radius,
    n = unit(sub(point, ball.center)),
    { alpha, e } = coords(n, d);
  const nRadius = 2 * Math.asin(Math.min(1, pointRadius / (2 * r))) + eps,
    aw = nRadius + angleRadius + eps;
  const lo = alpha - aw,
    hi = alpha + aw;
  if (lo <= 0 || hi >= Math.PI / 2) return miss('normal or grazing basis limit');
  const law = interfaceLaw(alpha, ball.m.ior),
    a = interfaceLaw(lo, ball.m.ior),
    b = interfaceLaw(hi, ball.m.ior);
  const rotError = Math.max(Math.abs(a.rot - law.rot), Math.abs(b.rot - law.rot)) + eps;
  // Unit-normalisation is Lipschitz with factor 2/min norm.
  const frameError = nRadius + (2 * (angleRadius + nRadius + aw + eps)) / Math.sin(lo) + eps;
  const cos = [Math.cos(hi), Math.cos(lo)],
    cosT = [b.ct, a.ct];
  function reflectMax(a, b) {
    return Math.max(...a.flatMap((u) => b.map((v) => ((u - v) / (u + v)) ** 2)));
  }
  const highR = Math.min(
    1,
    (reflectMax(
      cos,
      cosT.map((c) => c * ball.m.ior),
    ) +
      reflectMax(
        cos.map((c) => c * ball.m.ior),
        cosT,
      )) /
      2 +
      eps,
  );
  const ratio = incident.sigma.map((_, k) => highR * Math.exp(-2 * r * b.ct * ball.region.sigma[k]));
  if (ratio.some((v) => v >= 1)) return miss('unbounded geometric tail');
  const { floor, normal: N, box, unitRange } = incident,
    plane = floor.center,
    keep = [],
    P = corners(box);
  const fieldMax = unitRange[1],
    spectrum = domain.maximumSpectrum;
  if (spectrum?.length !== 3 || !spectrum.every((x) => Number.isFinite(x) && x >= 0))
    return miss('source envelope');
  if (
    !incident.air.every((s) => ball.center.every((x, k) => Math.abs(x - s.center[k]) + r <= s.half[k] + eps))
  )
    return miss('air boundary crosses sphere');
  const fMax = Math.max(...P.map((p) => mag(sub(p, ball.center)))) + r;
  let tail;
  for (let k = 0; ; k++) {
    // All future exits sum to at most the power left in the interior.
    tail = fieldMax.map((m, i) => m * ratio[i] ** Math.max(0, k - 1) * (1 + eps));
    if (k && tail.every((q, i) => q * spectrum[i] <= tolerance)) break;
    if (k > 256) return miss('family too close to grazing for explicit orbital modes');
    stats.ordersConsidered = (stats.ordersConsidered ?? 0) + 1;
    const pos = at(ball.center, circle(n, e, k * law.rot), r),
      dir = circle(n, e, k * law.rot + alpha);
    const pe = r * Math.min(2, frameError + k * rotError) + eps,
      de = Math.min(2, frameError + k * rotError + aw) + eps;
    const den = -dot(dir, N),
      h = dot(sub(pos, plane), N);
    if (den + de <= 0 || h - pe > fMax * (den + de)) continue;
    if (den > de) {
      const t = h / den,
        hit = at(pos, dir, t),
        te = (pe + Math.abs(t) * de) / (den - de);
      const spread = pe + te + (Math.abs(t) + te) * de + eps;
      if (hit.some((v, i) => v + spread < box[i][0] || v - spread > box[i][1])) continue;
    }
    const ext = pos.map((v) => [v - pe, v + pe]),
      pencil = [...corners(ext), ...P],
      planes = pencilEnvelope(pencil);
    const candidates = [];
    for (const s of g.shapes) {
      if (s === floor || s === ball) continue;
      stats.setupSeparations = (stats.setupSeparations ?? 0) + 1;
      if (planes.some(([x, y, z, h]) => lowerSupport(s, [x, y, z]) > h + eps)) continue;
      if (
        s.vertices &&
        (pencil.every((p) => dot(s.n, sub(p, s.center)) > eps) ||
          pencil.every((p) => dot(s.n, sub(p, s.center)) < -eps))
      )
        continue;
      if (!s.vertices) return miss('curved foreground on selected exterior chord');
      candidates.push(s);
    }
    keep.push({ k, candidates });
  }
  Object.assign(stats, {
    ordersStored: keep.map((s) => s.k),
    remainingCandidates: keep.map((s) => s.candidates.length),
    tail,
    ms: performance.now() - start,
  });
  function read(p, wo, t, le, w = {}) {
    if (
      wo?.length !== 3 ||
      Math.abs(mag(wo) - 1) > 1e-10 ||
      mag(sub(wo, scale(d, -1))) > 2 * Math.sin(angleRadius / 2) + 1e-14 ||
      mag(sub(p, point)) > pointRadius + 1e-14 ||
      Math.abs(mag(sub(p, ball.center)) - r) > 1e-9 ||
      !le?.every((v, k) => v >= 0 && v <= spectrum[k]) ||
      le.length !== 3 ||
      !(t >= incident.travel[0] && t <= incident.travel[1])
    )
      return;
    const n = unit(sub(p, ball.center)),
      { alpha, e } = coords(n, scale(wo, -1)),
      { ct, rot, R } = interfaceLaw(alpha, ball.m.ior);
    const loss = ball.region.sigma.map((v) => Math.exp(-2 * r * ct * v)),
      rgb = [0, 0, 0],
      error = tail.map((q, i) => q * le[i]);
    w.interfaceEvaluations = (w.interfaceEvaluations ?? 0) + 1;
    for (const { k, candidates } of keep) {
      const origin = k ? at(ball.center, circle(n, e, k * rot), r) : p,
        out = circle(n, e, k * rot + alpha),
        den = -dot(N, out);
      if (den <= 0) continue;
      const length = dot(N, sub(origin, plane)) / den,
        hit = at(origin, out, length);
      // Set the exactly constant coordinate of the planar carrier.
      for (let i = 0; i < 3; i++) if (box[i][0] === box[i][1] && Math.abs(N[i]) === 1) hit[i] = box[i][0];
      if (!hit.every((v, i) => v >= box[i][0] && v <= box[i][1])) continue;
      let blocked = false;
      for (const s of candidates) {
        w.sheetTests = (w.sheetTests ?? 0) + 1;
        const h = dot(s.n, sub(s.center, origin)) / dot(s.n, out);
        if (!(h >= 0 && h < length)) continue;
        const v = at(origin, out, h);
        if (s.sides.every((n, j) => dot(n, sub(v, s.vertices[j])) >= 0)) {
          blocked = true;
          break;
        }
      }
      if (blocked) continue;
      const L = incident.read(hit, scale(out, -1), t, le, w);
      if (!L) return;
      w.floorReads = (w.floorReads ?? 0) + 1;
      for (let i = 0; i < 3; i++) {
        const weight =
          Math.exp(-length * incident.sigma[i]) * (k ? (1 - R) ** 2 * loss[i] ** k * R ** (k - 1) : R);
        rgb[i] += weight * L.rgb[i];
        error[i] += weight * L.error[i] + eps * Math.abs(weight * L.rgb[i]);
      }
    }
    return { rgb, error };
  }
  return { read, stats };
}

// Collect the same finite carrier domain over the entire angular disk and
// every exit of the ball. Its physical box limits are line coordinates;
// there is no shadow tessellation or sampled incident supply.
export function collectSphereTransfer(g, ball, incident, receiver, side, box, options, prepared) {
  const up = incident.normal.findIndex((v) => v === 1);
  if (up < 0 || (incident.sweepClear && !incident.sweepClear(ball, box))) return;
  // Integrate the throughput of the aperture in line space just once.
  // A distinct incident operand may be rebound on that same transfer.
  const unit = {
    ...incident,
    unitRange: [
      [1, 1, 1],
      [1, 1, 1],
    ],
  };
  const source = {
    direct: unit,
    up,
    floor: incident.floor,
    air: incident.air,
    sigma: incident.sigma,
    travel: incident.travel,
  };
  const sourceGeometry = prepared ?? prepareSphereCarrier(g, ball, source);
  const fast = options?.reciprocal === true;
  // The change of variables supplies an alternate complete-cap enclosure.
  // It is valid without testing visibility (the latter only reduces its upper bound).
  // Verify the box and medium with the same geometry admission as the angular form.
  const cap = sourceGeometry?.bindReceiver(receiver, side, box, fast ? { passiveBound: true } : options);
  if (!cap) return;
  const front =
    reflectionMeasure(g, ball, incident, receiver, side, box) ??
    (fast
      ? {
          clear: false,
          K: [
            [0, 0, 0],
            [Infinity, Infinity, Infinity],
          ],
          reason: 'uniform front-image visibility unresolved',
        }
      : undefined);
  // Refine the largest remaining angular enclosures. Every other exit
  // stays charged in cap.higher, including the infinite tail.
  const highest = cap.byOrder
    .map((v, k) => ({ k, value: v ? Math.max(...v) : 0 }))
    .filter((x) => x?.k && x.value > 0)
    .sort((a, b) => b.value - a.value)
    .slice(0, 12);
  const selected = fast ? [] : highest.map((x) => x.k);
  let rest;
  if (fast) {
    const budget = options.maxModes ?? 64,
      limit = options.tailUnitTolerance ?? 1e-7;
    if (
      !Number.isSafeInteger(budget) ||
      budget < 1 ||
      budget > 128 ||
      !(limit > 0) ||
      !front ||
      !incident.measure
    )
      return;
    const tailAfter = prepareExitTail(ball, incident, receiver, side, box);
    if (!tailAfter) return;
    let k = 0;
    do {
      selected.push(++k);
      rest = tailAfter(k);
    } while (rest && Math.max(...rest) > limit && k < budget);
    if (!rest) return;
  }
  const exits = exitMeasures(ball, incident, receiver, side, box, [0, ...selected]);
  const zero = exits?.rows.shift();
  if (front && zero && zero.fold.every((v) => v === 0))
    for (let i = 0; i < 3; i++) {
      front.K[1][i] = Math.min(front.K[1][i], zero.density[i]);
      if (front.clear) front.K[0][i] = Math.max(front.K[0][i], zero.regularLower[i]);
    }
  if (fast && !exits) return;
  const summed = { density: [0, 0, 0], fold: [0, 0, 0], modes: exits?.rows.length ?? 0 };
  if (fast)
    for (const row of exits.rows)
      for (let i = 0; i < 3; i++) {
        summed.density[i] += row.density[i] * (1 + eps);
        summed.fold[i] += row.fold[i] * (1 + eps);
      }
  const useMeridian =
    fast &&
    options.joint !== false &&
    (options.joint || summed.fold.some((x) => x > (options.tailUnitTolerance ?? 1e-7)));
  const stripFront =
    useMeridian && incident.shutter && options.joint?.axialFront !== false
      ? frontStripTransfer(ball, incident, receiver, side, box, sourceGeometry)
      : undefined;
  const secondOrder = exits?.rows.find((r) => r.k === 2);
  const second =
    secondOrder &&
    useMeridian &&
    incident.shutter &&
    options.joint?.conicExit !== false &&
    prepareReturnFamily(ball, incident, receiver, side, box, sourceGeometry, 2, {}, secondOrder);
  const joint =
    useMeridian &&
    exits &&
    zero &&
    meridianFootprint(
      sourceGeometry.lineGeometry,
      ball,
      incident,
      receiver,
      side,
      box,
      [zero, ...exits.rows],
      rest,
      cap.status,
      { ...options.joint, stripFront, second, audit: options.audit },
    );
  if (fast && !options.audit) exits.rows.length = 0;
  const signature = (scene, b, source, receiver) => {
    const hull = box.map(([l, h], k) => [
      Math.min(l, source.box[k][0], b.center[k] - b.radius),
      Math.max(h, source.box[k][1], b.center[k] + b.radius),
    ]);
    const occupants = scene.shapes
      .filter((s) =>
        hull.every(([lo, hi], k) => {
          const axis = [0, 0, 0];
          axis[k] = 1;
          return lowerSupport(s, axis) <= hi + eps && -lowerSupport(s, scale(axis, -1)) >= lo - eps;
        }),
      )
      .map((s) => [s.index, s.vertices, s.center, s.radius, s.fillet, s.axes, s.halfSize, s.m.kind]);
    return JSON.stringify([
      occupants,
      source.box,
      source.floor.vertices,
      source.normal,
      source.sigma,
      source.air.map((a) => [a.center, a.half]),
      b.center,
      b.radius,
      b.region.sigma,
      b.region.scattering,
      b.m.ior,
      receiver.vertices,
      receiver.m.color,
    ]);
  };
  if (fast && front.K[1].some((v) => !Number.isFinite(v))) return;
  const key = signature(g, ball, incident, receiver);
  let familyGains;
  function bind(scene, b, field, rec) {
    if (incident.shutter && scene !== g && (field === incident || field.shutterFamily === incident)) {
      field = incident.forGeometry(scene);
      if (!field) return;
    }
    return bindVerified(scene, b, field, rec);
  }
  function bindVerified(scene, b, field, rec, authenticated = false) {
    // Both live shapes have a swept separating plane from the optical
    // hull. The authored snapshot authenticated every stationary operand.
    if (!authenticated && signature(scene, b, field, rec) !== key) return;
    const sameFamily = field === incident || field.shutterFamily === incident;
    const currentJoint = sameFamily ? joint : joint && joint.rebind(field);
    // For these two finite diffuse domains, changing the direction at a
    // passive ball cannot increase the sup norm. The projected solid
    // angle of its apparent disk bounds each leg of the feedback loop.
    function aperture(domain, material, normal) {
      const D =
        Math.hypot(...domain.map(([lo, hi], k) => Math.max(0, lo - b.center[k], b.center[k] - hi))) - eps;
      const height = dot(
        sub(
          b.center,
          domain.map(([lo]) => lo),
        ),
        normal,
      );
      // For an entire disk above a plane, the vector area is pi sin²(theta)
      // along its axis. Dot with the receiver normal before taking the max.
      const s2 = D > b.radius ? (b.radius / D) ** 2 : 1;
      const projected =
        height >= b.radius && D > b.radius
          ? (s2 * (height + eps)) / D
          : Math.min(1, (2 * s2) / (1 + Math.sqrt(Math.max(0, 1 - s2))));
      return material.color.map((x) => x * Math.min(1, projected) * (1 + eps));
    }
    function gains() {
      const BF = aperture(field.box, field.floor.m, field.normal),
        FB = aperture(box, rec.m, scale(rec.n, side ? -1 : 1)),
        loop = BF.map((v, k) => v * FB[k]);
      const area = field.box.reduce((product, [l, h], k) => (k === up ? product : product * (h - l)), 1);
      const floorToBench = cap.unit[1].map((v, k) =>
        fast
          ? Math.min(
              v,
              currentJoint ? currentJoint.unit[1][k] : Infinity,
              ((front.K[1][k] + summed.density[k]) * area + summed.fold[k] + rest[k]) * (1 + eps),
            )
          : v,
      );
      // Each diffuse domain can also see its own light through the ball.
      // F' is the additional light at the floor, D is the known first-pass
      // bench supply and S is the original floor supply. Bound all four legs:
      // F' <= a*(S+F'+B), B <= D+g*F'+b*B. Eliminate both unknowns.
      const floorGain = BF.map((a) => (a < 1 ? a / (1 - a) : Infinity));
      const denominator = FB.map((v, k) => 1 - v - floorToBench[k] * floorGain[k] - eps);
      const feedback = { floorSelf: BF, benchSelf: FB, floorToBench, benchToFloor: BF, denominator };
      return { BF, FB, loop, floorToBench, feedback, floorGain, denominator };
    }
    const { floorToBench, feedback, floorGain, denominator, loop } = sameFamily
      ? (familyGains ??= gains())
      : gains();
    let lastT, lastJoint;
    const jointWork = { sourceBinds: 0, declines: 0 };
    function prepareSource(t) {
      if (!currentJoint) return;
      if (t !== lastT) {
        lastJoint = currentJoint.integral(t, [1, 1, 1], sameFamily ? field : undefined);
        lastT = t;
        jointWork.sourceBinds++;
        if (!lastJoint) jointWork.declines++;
      }
      return lastJoint;
    }
    function atSource(t, spectrum, settled = false) {
      if (
        !(t >= field.travel[0] && t <= field.travel[1]) ||
        spectrum?.length !== 3 ||
        !spectrum.every((x) => Number.isFinite(x) && x >= 0)
      )
        return;
      const measured = prepareSource(t);
      let interval, maximum;
      if (measured) {
        interval = measured.direct.map((row) => row.map((x, c) => x * spectrum[c]));
        maximum = measured.maximum;
        // A fully visible front image can also certify a positive lower
        // mass on thin domains. Both bounds use the same aperture moment.
        for (let c = 0; c < 3; c++) {
          if (!maximum[c]) continue;
          interval[0][c] = Math.max(interval[0][c], front.K[0][c] * measured.supply[0][c] * spectrum[c]);
          const upper =
            (front.K[1][c] + summed.density[c]) * measured.supply[1][c] +
            (summed.fold[c] + rest[c]) * maximum[c];
          interval[1][c] = Math.min(interval[1][c], upper * spectrum[c]);
        }
      } else {
        const range = field.bound(field.box, [t, t]);
        maximum = range[1];
        interval = cap.unit.map((v, j) => v.map((x, i) => x * range[j][i] * spectrum[i]));
        const integral = field.measure?.at(t);
        if (front && integral) {
          for (let j = 0; j < 2; j++)
            for (let i = 0; i < 3; i++) {
              let higher = fast ? (j ? rest[i] * range[1][i] : 0) : cap.higher[j][i] * range[j][i];
              if (fast && j)
                higher += summed.density[i] * integral.supply[1][i] + summed.fold[i] * range[1][i];
              if (j && !fast)
                for (const row of exits?.rows ?? []) {
                  const old = cap.byOrder[row.k][i] * range[1][i];
                  const replacement = row.density[i] * integral.supply[1][i] + row.fold[i] * range[1][i];
                  higher -= Math.max(0, old * (1 - 2e-8) - replacement);
                }
              const y = (front.K[j][i] * integral.supply[j][i] + higher) * spectrum[i];
              interval[j][i] = (j ? Math.min : Math.max)(interval[j][i], y);
            }
        }
      }
      const preFeedback = interval[1].slice();
      if (settled) {
        if (!denominator.every((v) => Number.isFinite(v) && v > 0)) return;
        for (let k = 0; k < 3; k++) {
          const returned = floorToBench[k] * floorGain[k] * maximum[k] * spectrum[k];
          interval[1][k] = ((interval[1][k] + returned) * (1 + eps)) / denominator[k];
        }
      }
      if (
        interval[0].some(
          (x, k) => !Number.isFinite(x) || !Number.isFinite(interval[1][k]) || x > interval[1][k],
        )
      )
        return;
      const dark = Object.freeze([Object.freeze([0, 0, 0]), Object.freeze([0, 0, 0])]);
      Object.freeze(interval[0]);
      Object.freeze(interval[1]);
      Object.freeze(interval);
      return (p, wo) => {
        if (
          p?.length !== 3 ||
          !p.every((x, k) => x >= box[k][0] && x <= box[k][1]) ||
          wo?.length !== 3 ||
          !wo.every(Number.isFinite)
        )
          return;
        if (dot(wo, rec.n) * (side ? -1 : 1) <= 0) return dark;
        if (!measured?.local) return interval;
        const part = measured.local(p, wo);
        return interval.map((row, j) =>
          row.map((v, c) => {
            const d = (measured.complement[j][c] + part[j][c]) * spectrum[c];
            return j ? Math.min(v, d + (v - preFeedback[c]) + eps * Math.abs(v)) : Math.max(v, d * (1 - eps));
          }),
        );
      };
    }
    // External input to either domain is still required for a whole-room result.
    function outgoing(t, spectrum) {
      const evalRange = atSource(t, spectrum, true);
      if (!evalRange) return;
      function enclose(I) {
        if (I[0].some((v, k) => v === 0 && I[1][k] > 0)) return Object.freeze({ interval: I });
        const rgb = Object.freeze(I[0].map((v, k) => (v + I[1][k]) / 2)),
          error = Object.freeze(I[1].map((v, k) => Math.max(v - rgb[k], rgb[k] - I[0][k])));
        return Object.freeze({ rgb, error, interval: I });
      }
      const center = box.map(([l, h]) => (l + h) / 2),
        normal = scale(rec.n, side ? -1 : 1);
      const front = enclose(evalRange(center, normal)),
        back = enclose(evalRange(center, scale(normal, -1)));
      return (p, wo) => {
        const v = evalRange(p, wo);
        return v && (v === front.interval ? front : v === back.interval ? back : enclose(v));
      };
    }
    let directRead;
    function read(p, t, rgb) {
      if (
        !directRead ||
        directRead.t !== t ||
        !rgb?.every((v, k) => v === directRead.spectrum[k]) ||
        rgb.length !== 3
      ) {
        const evaluate = atSource(t, rgb);
        if (!evaluate) return;
        directRead = { t, spectrum: Array.from(rgb), evaluate, normal: scale(rec.n, side ? -1 : 1) };
      }
      return directRead.evaluate(p, directRead.normal);
    }
    function airFloorExit(boundAir,mirrorIndex) {
      if (!boundAir?.belongsTo(scene)) return;
      const air = boundAir.floorExit(field.box, b,mirrorIndex);
      if (!air) return;
      const upper = Object.freeze(air.upper.map((x, k) => x * floorToBench[k] * (1 + eps)));
      if (!upper.every(Number.isFinite)) return;
      const zero = Object.freeze([0, 0, 0]),
        interval = Object.freeze([zero, upper]),
        dark = Object.freeze([zero, zero]);
      return {
        air,
        upper,
        read: (p, wo) => {
          if (
            !p?.every((v, k) => v >= box[k][0] && v <= box[k][1]) ||
            p.length !== 3 ||
            wo?.length !== 3 ||
            !wo.every(Number.isFinite)
          )
            return;
          return dot(wo, rec.n) * (side ? -1 : 1) > 0 ? interval : dark;
        },
      };
    }
    return {
      prepareSource,
      jointWork,
      joint: currentJoint,
      airFloorExit,
      solarFloorExit: airFloorExit,
      atSource,
      outgoing,
      feedback,
      loop,
      read,
    };
  }
  return {
    ...bind(g, ball, incident, receiver),
    // Resolve a real authored edit once. The outgoing function and the
    // first-pass check below read the same authenticated moving operand.
    bindEdit:
      incident.forGeometry &&
      ((scene, b, rec, spectrum) => {
        if (scene.shapes[ball.index] !== b || scene.shapes[receiver.index] !== rec) return;
        const field = incident.forGeometry(scene);
        if (!field) return;
        const op = bindVerified(scene, b, field, rec, true);
        if (!op) return;
        const outgoing = op.outgoing(field.sourceDisplacement, spectrum ?? field.authoredSpectrum);
        return outgoing && { op, field, outgoing, t: field.sourceDisplacement };
      }),
    stripFront,
    second,
    bind,
    unit: cap.unit,
    front,
    exits,
    joint,
    summed,
    rest,
    higher: cap.higher,
    tail: cap.tail,
    stats: cap.stats,
    status: cap.status,
  };
}

// All surface normals, all meridian planes and all exterior incidences use
// the same five line inequalities and one incident field. Work on the orbit
// is restricted by its physical angular support before any material read.
export function prepareContinuousBall(g, ball, field, { maximumSpectrum, tolerance = 1e-8 } = {}) {
  const start = performance.now(),
    up = field?.normal.findIndex((v) => v === 1);
  if (
    !(up >= 0 && tolerance > 0) ||
    maximumSpectrum?.length !== 3 ||
    !maximumSpectrum.every((v) => Number.isFinite(v) && v >= 0)
  )
    return;
  if (field.ownsGeometry && !field.ownsGeometry(g)) {
    field = (field.shutterFamily ?? field).forGeometry(g);
    if (!field) return;
  }
  if (field.sweepClear && !field.sweepClear(ball, field.box)) return;
  const carrier = prepareSphereCarrier(g, ball, {
    direct: {
      ...field,
      unitRange: [
        [1, 1, 1],
        [1, 1, 1],
      ],
    },
    up,
    floor: field.floor,
    air: field.air,
    sigma: field.sigma,
    travel: field.travel,
  });
  if (!carrier) return;
  const tau = 2 * Math.PI,
    r = ball.radius,
    C = ball.center;
  const donorSupport = prepareSphereDonorSupport(ball, field.box, up, g.shapes, field.donorSupport);
  const supportEdges = carrier.support.map(({ d, m }) => ({
    d, m, pad: eps * (1 + mag(d) + r * mag(m)),
  }));
  const peak = field.unitRange[1].map((v, k) => v * maximumSpectrum[k]),
    stats = { ...carrier.stats, donorSupport: donorSupport?.stats, supportLengthEvaluations: 2 * supportEdges.length, ms: performance.now() - start };
  function evaluate(point, wo, t, spectrum, w, support) {
    if (
      point?.length !== 3 ||
      wo?.length !== 3 ||
      spectrum?.length !== 3 ||
      Math.abs(mag(wo) - 1) > 1e-10 ||
      Math.abs(mag(sub(point, C)) - r) > 1e-9 ||
      !spectrum.every((v, i) => Number.isFinite(v) && v >= 0 && v <= maximumSpectrum[i]) ||
      !(t >= field.travel[0] && t <= field.travel[1])
    )
      return;
    const n = unit(sub(point, C)),
      c = dot(n, wo);
    if (!(c >= 0 && c <= 1 + 1e-12)) return;
    if (support?.excludes(point, wo, w)) {
      w.excludedDonorOrbits = (w.excludedDonorOrbits ?? 0) + 1;
      return { rgb: [0, 0, 0], error: [0, 0, 0] };
    }
    const d = scale(wo, -1),
      sn = mag(at(d, n, c)),
      alpha = Math.atan2(sn, c),
      e =
        sn > 1e-14
          ? scale(at(d, n, c), 1 / sn)
          : unit(crossForOrbit(n, Math.abs(n[0]) < 0.8 ? [1, 0, 0] : [0, 1, 0]));
    const law = interfaceLaw(alpha, ball.m.ior),
      step = law.rot / tau,
      phase = alpha / tau;
    const moment = scale(crossForOrbit(n, e), r * sn);
    let arcs = [[0, 1]];
    for (const edge of supportEdges) {
      const x = dot(edge.d, n),
        y = dot(edge.d, e),
        a = dot(edge.m, moment) + edge.pad,
        rad = Math.hypot(x, y);
      w.supportTests = (w.supportTests ?? 0) + 1;
      if (a >= rad) continue;
      if (a < -rad) {
        arcs = [];
        break;
      }
      const mid = (Math.atan2(y, x) / tau + 1) % 1,
        half = Math.acos(-a / rad) / tau + eps,
        l = mid - half,
        h = mid + half;
      const allowed =
        l < 0
          ? [
              [0, h],
              [1 + l, 1],
            ]
          : h > 1
            ? [
                [0, h - 1],
                [l, 1],
              ]
            : [[l, h]];
      arcs = arcs.flatMap(([a, b]) =>
        allowed.map(([u, v]) => [Math.max(a, u), Math.min(b, v)]).filter(([u, v]) => u <= v),
      );
      if (!arcs.length) break;
    }
    const rgb = [0, 0, 0],
      error = [0, 0, 0];
    w.interfaceEvaluations = (w.interfaceEvaluations ?? 0) + 1;
    if (!arcs.length) return { rgb, error };
    const T =
      0.5 *
      ((4 * c * ball.m.ior * law.ct) / (c + ball.m.ior * law.ct) ** 2 +
        (4 * ball.m.ior * c * law.ct) / (ball.m.ior * c + law.ct) ** 2);
    const loss = ball.region.sigma.map((s) => Math.exp(-2 * r * s * law.ct)),
      decay = loss.map((a) => law.R * a);
    const first = loss.map((a) => T * T * a),
      mass = first.map((v, k) =>
        v === 0 ? 0 : v / (T + law.R * -Math.expm1(-2 * r * ball.region.sigma[k] * law.ct)),
      );
    const logs = loss.map(
      (_, k) => (T < 0.5 ? Math.log1p(-T) : Math.log(law.R)) - 2 * r * ball.region.sigma[k] * law.ct,
    );
    let last = 0;
    for (let k = 0; k < 3; k++)
      if (mass[k] * peak[k] > tolerance) {
        const need = Math.ceil(Math.log(tolerance / (mass[k] * peak[k])) / logs[k]) + 1;
        if (!Number.isSafeInteger(need) || need > 1e6) return;
        last = Math.max(last, need);
      }
    for (let k = 0; k < 3; k++)
      error[k] =
        mass[k] * field.unitRange[1][k] * spectrum[k] * (last ? Math.exp(last * logs[k]) : 1) * (1 + eps);
    w.highestChargedOrder = Math.max(w.highestChargedOrder ?? 0, last);
    // A short near-period factors the arithmetic progression into strips.
    // Each strip is monotone in unwrapped phase, so two divisions find
    // its first/last supported integer. Exact resonance uses one phase.
    let period = 1,
      best = Infinity;
    for (let q = 1; q <= Math.min(last + 1, 48); q++) {
      const gap = Math.abs(q * step - Math.round(q * step)),
        cost = q + last * gap;
      if (cost < best) {
        best = cost;
        period = q;
      }
    }
    const delta = period * step - Math.round(period * step),
      keep = new Set(),
      tol = 2e-11 + 8 * Number.EPSILON * last;
    for (let j = 0; j < period && j <= last; j++) {
      const m = Math.floor((last - j) / period),
        base = phase + j * step,
        end = base + m * delta;
      for (const [l, h] of arcs)
        for (
          let z = Math.ceil(Math.min(base, end) - h - tol);
          z <= Math.floor(Math.max(base, end) - l + tol);
          z++
        ) {
          w.phaseIntervals = (w.phaseIntervals ?? 0) + 1;
          const a = delta ? (l + z - base - tol) / delta : 0,
            b = delta ? (h + z - base + tol) / delta : m;
          for (
            let u = Math.max(0, Math.ceil(Math.min(a, b)));
            u <= Math.min(m, Math.floor(Math.max(a, b)));
            u++
          )
            keep.add(j + period * u);
        }
    }
    for (const k of keep) {
      const angle = tau * ((k * step) % 1),
        p = k ? at(C, circle(n, e, angle), r) : point,
        out = circle(n, e, angle + alpha);
      const v = carrier.incoming(p, out, t, spectrum, undefined, w);
      if (!v) return;
      w.orbitTerms = (w.orbitTerms ?? 0) + 1;
      for (let i = 0; i < 3; i++) {
        const a = k ? first[i] * decay[i] ** (k - 1) : law.R,
          lo = v.interval[0][i],
          hi = v.interval[1][i];
        rgb[i] += (a * (hi + lo)) / 2;
        error[i] += (a * (hi - lo)) / 2 + eps * a * (hi + lo);
      }
    }
    return { rgb, error };
  }
  return {
    read: (point, wo, t, spectrum, w = {}) => evaluate(point, wo, t, spectrum, w, donorSupport),
    from(position, aperture) {
      if (position?.length !== 3 || !position.every(Number.isFinite) || !(mag(sub(position, C)) > r)) return;
      const b = position.slice();
      const base = donorSupport?.from(b);
      const cut = aperture && donorSupport?.aperture(b,aperture,up);
      const support = cut?.excludes ? {
        excludes: (point,wo,w) => cut.excludes(point,w) || base.excludes(point,wo,w),
      } : base;
      return {
        stats: base?.stats,
        cut,
        donorAperture: (chart, axis, side) => donorSupport?.aperture(b, chart, axis, side),
        read: (point, t, spectrum, w = {}) =>
          point?.length === 3 ? evaluate(point, unit(sub(b, point)), t, spectrum, w, support) : undefined,
      };
    },
    stats,
    domain: field.box,
    collectExitFamily: (receiver, side, box, order, work) =>
      prepareReturnFamily(ball, field, receiver, side, box, carrier, order, work),
    collectStationaryExit: (receiver, side, box, order, work) =>
      seatEdgeReturn(ball, field, receiver, side, box, carrier, order, work),
    collectFront: (receiver, side, box) => frontStripTransfer(ball, field, receiver, side, box, carrier),
    collect: (receiver, side, box, options) =>
      collectSphereTransfer(g, ball, field, receiver, side, box, options ?? { reciprocal: true }, carrier),
  };
}

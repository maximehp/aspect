// Complete escape and absorption after isotropic redistribution inside a
// homogeneous convex dielectric. A cone about the nearest interface admits
// escape through whichever physical face is reached first.
import { exact, addQ, subQ, mulQ, divQ, crossQ, dotQ, absQ } from '../authored-scalar.js';
import { reciprocalDepth } from './reciprocal-depth.js';
import { axialEscape, renewalExit } from './axial-escape.js';
import { axialCollisions } from './axial-collision.js';
import { convexScatteringReach } from './convex-scattering-reach.js';
import { prismAngularResponse } from './prism-angular-response.js';
import { refractedPupilResponse } from './refracted-pupil-response.js';
import { collisionPotential, flight } from './volume-collision-moments.js';
import { collisionChain, convexMoments } from './convex-collision-chain.js';
import { volumeDeficit } from './volume-deficit.js';
import { isotropicFlightSum, interiorDepth } from './isotropic-flight-sum.js';
import { refractedVolumeSource } from './refracted-volume-source.js';
import {
  interval as I,
  add,
  mul,
  div,
  sqrt,
  angle,
  logRatio,
  beerEnclosure,
  pi,
} from '../elementary-interval.js';
const axes = [0, 1, 2],
  one = I(1),
  zero = I(0),
  neg = (v) => [-v[1], -v[0]],
  sub = (a, b) => add(a, neg(b));
const dot = (a, b) => axes.reduce((s, j) => add(s, mul(a[j], b[j])), zero);
const diffQ = (a, b) => a.map((v, j) => subQ(v, b[j]));
const meanQ = (points) =>
  axes.map((j) =>
    divQ(
      points.reduce((s, v) => addQ(s, v[j]), exact(0)),
      exact(points.length),
    ),
  );
const spectrum = (v) => v?.length === 3 && v.every((x) => Number.isFinite(x) && x >= 0);
const bounded = (q) => [Math.max(0, Math.min(1, q[0])), Math.max(0, Math.min(1, q[1]))];
const square = (a) => {
  const h = [Math.max(0, a[0], -a[1]), Math.max(-a[0], a[1])];
  return mul(h, h);
};
function interfaceLaw(mu, ratio) {
  mu = bounded(mu);
  const transmitted = sub(one, mul(square(ratio), sub(one, square(mu))));
  if (transmitted[1] <= 0) return { R: one };
  const cos = bounded(sqrt(transmitted));
  const pair = (a, b) => (add(a, b)[0] > 0 ? bounded(div(square(sub(a, b)), square(add(a, b)))) : [0, 1]);
  const s = pair(mul(ratio, mu), cos),
    p = pair(mu, mul(ratio, cos));
  return { cos, R: [Math.min(s[0], p[0]), transmitted[0] <= 0 ? 1 : Math.max(s[1], p[1])] };
}
function mixBand(t, a, b) {
  const ends = t.map((w) => add(mul(I(w), a), mul(sub(one, I(w)), b)));
  return [Math.max(0, Math.min(...ends.map((v) => v[0]))), Math.max(...ends.map((v) => v[1]))];
}
function bodyGeometry(solid) {
  if (
    !solid.vertices?.length ||
    !solid.faces?.length ||
    solid.vertices.some((p) => p.length !== 3 || !p.every(Number.isFinite))
  )
    return;
  const points = solid.vertices.map((p) => p.map(exact)),
    center = meanQ(points),
    faces = [],
    edges = new Set(),
    used = new Set();
  let area = zero,
    volume3 = zero,
    diameter2 = exact(0);
  for (const p of points)
    for (const q of points) {
      const d = diffQ(p, q),
        sq = dotQ(d, d);
      if (subQ(sq, diameter2).n > 0n) diameter2 = sq;
    }
  for (const ids of solid.faces) {
    if (
      !Array.isArray(ids) ||
      ids.length < 3 ||
      new Set(ids).size !== ids.length ||
      ids.some((j) => !Number.isInteger(j) || !points[j])
    )
      return;
    const P = ids.map((j) => points[j]),
      origin = P[0],
      C = meanQ(P);
    const chord = P.map((v, j) => diffQ(P[(j + 1) % P.length], v));
    const raw = P.reduce(
      (n, v, j) => {
        const a = crossQ(diffQ(v, C), chord[j]);
        return n.map((x, i) => addQ(x, a[i]));
      },
      axes.map(() => exact(0)),
    );
    const metric = sqrt(I(dotQ(raw, raw)));
    if (!(metric[0] > 0)) return;
    if (
      P.some((v) => dotQ(raw, diffQ(v, origin)).n !== 0n) ||
      points.some((v) => dotQ(raw, diffQ(v, origin)).n > 0n)
    )
      return;
    for (const [j, a] of ids.entries()) {
      if (P.some((v) => dotQ(raw, crossQ(chord[j], diffQ(v, P[j]))).n < 0n)) return;
      const edge = a + ',' + ids[(j + 1) % ids.length];
      if (edges.has(edge)) return;
      used.add(a);
      edges.add(edge);
    }
    const A = mul(I(0.5), metric),
      h = div(I(dotQ(raw, diffQ(origin, center))), metric);
    if (!(h[0] > 0)) return;
    const normal = raw.map((v) => div(I(v), metric));
    faces.push({ normal, area: A, raw, metric, origin, center: C, points: P, centreDistance: h[0] });
    area = add(area, A);
    volume3 = add(volume3, mul(A, h));
  }
  if (used.size !== points.length || [...edges].some((e) => !edges.has(e.split(',').reverse().join(','))))
    return;
  const diameter = sqrt(I(diameter2));
  const radius = sqrt(
    I(
      points
        .map((p) => {
          const d = diffQ(p, center);
          return dotQ(d, d);
        })
        .reduce((a, b) => (subQ(a, b).n > 0n ? a : b)),
    ),
  )[1];
  return {
    faces,
    area,
    volume: div(volume3, I(3)),
    height: div(volume3, area)[1],
    diameter: diameter[1],
    radius,
  };
}

// Inscribe a chart in a real material face. A point of chart radius r
// has at least (1-r) times the centre's clearance to all other planes.
function faceChart(f, faces) {
  const edges = f.points.map((p, j) => diffQ(f.points[(j + 1) % f.points.length], p));
  let largest = exact(0),
    basis;
  for (const [i, a] of edges.entries())
    for (const b of edges.slice(i + 1)) {
      const v = crossQ(a, b),
        area2 = dotQ(v, v);
      if (subQ(area2, largest).n > 0n) {
        largest = area2;
        basis = [a, b];
      }
    }
  let scale = exact(0.5);
  for (const [i, edge] of edges.entries()) {
    const inward = crossQ(f.raw, edge);
    const width = addQ(...basis.map((b) => absQ(dotQ(inward, b))));
    if (!width.n) continue;
    const available = divQ(dotQ(inward, diffQ(f.center, f.points[i])), width);
    if (subQ(available, scale).n < 0n) scale = available;
  }
  if (scale.n <= 0n) return;
  const [u, v] = basis.map((b) => b.map((q) => mulQ(q, scale)));
  const cross = crossQ(u, v),
    area2 = dotQ(cross, cross);
  const dual = [crossQ(v, cross), crossQ(cross, u)].map((b) => b.map((q) => I(divQ(q, area2))));
  const clearance = faces.flatMap((g) => {
    const h = dotQ(g.raw, diffQ(g.origin, f.center));
    return h.n > 0n ? [div(I(h), g.metric)[0]] : [];
  });
  return {
    center: f.center.map(I),
    basis: [u.map(I), v.map(I)],
    dual,
    jacobian: sqrt(I(area2)),
    depth: Math.max(0, Math.min(...clearance)),
  };
}

function escapeCone(eta) {
  const a = div(one, I(eta)),
    critical = sqrt(sub(one, mul(a, a)));
  // Even for an index-matched interface the finite cap mu>=1/2 remains
  // usable. The flight also never exceeds the physical body diameter.
  const low = (1 + critical[1]) / 2,
    rat = div(critical, I(low)),
    t = sqrt(sub(one, mul(rat, rat)));
  const den = add(one, t);
  const simple = {
    mass: mul(I(0.5), mul(sub(one, I(low)), div(mul(I(4), t), mul(den, den))))[0],
    length: div(one, I(low))[1],
  };
  const cones = [simple];
  if (critical[0] > 0 && a[1] < 1) {
    const M = sub(a, mul(critical, angle(div(a, critical))));
    const width = mul(I(2), a),
      L = mul(I(0.5), logRatio(sub(one, a), add(one, a), width));
    const moment = sub(L, a),
      D = add(one, a);
    if (M[0] > 0 && moment[0] > 0) {
      // Ts >= 4 sqrt(1-c²/mu²)/(1+1/eta)². Jensen uses the mean
      // inverse cosine under this same measure in the Beer survival.
      cones.push({ mass: div(mul(I(2), M), mul(D, D))[0], length: div(moment, M)[1] });
    }
  } else if (eta === 1) cones.push({ mass: 0.5, length: Infinity });
  return cones;
}
export function convexVolumeReturn(solid, geometrySlot) {
  const authored = solid?.material;
  if (
    authored?.kind !== 'dielectric' ||
    !(authored.ior >= 1 && Number.isFinite(authored.ior)) ||
    (authored.phase ?? 'isotropic') !== 'isotropic' ||
    (authored.anisotropy ?? 0) !== 0 ||
    authored.emission ||
    solid.emission ||
    !spectrum(authored.absorption) ||
    !spectrum(authored.scattering)
  )
    return;
  const m = {
    ior: authored.ior,
    absorption: authored.absorption.slice(),
    scattering: authored.scattering.slice(),
  };
  const work = { geometryBuilt: 0, geometryComparisons: 0 };
  const unchanged = (old, next) =>
    old?.length === next?.length &&
    next?.every(
      (row, i) =>
        row.length === old[i].length &&
        row.every((v, k) => {
          work.geometryComparisons++;
          return v === old[i][k];
        }),
    );
  const same =
    geometrySlot?.body &&
    unchanged(geometrySlot.vertices, solid.vertices) &&
    unchanged(geometrySlot.faces, solid.faces);
  const body = same ? geometrySlot.body : bodyGeometry(solid);
  if (!body) return;
  if (!same) {
    work.geometryBuilt++;
    if (geometrySlot)
      Object.assign(geometrySlot, {
        body,
        vertices: solid.vertices.map((v) => v.slice()),
        faces: solid.faces.map((f) => f.slice()),
      });
  }
  const cones = escapeCone(m.ior),
    sigma = m.absorption.map((v, c) => add(I(v), I(m.scattering[c]))),
    albedo = sigma.map((s, c) =>
      m.scattering[c] === 0 ? zero : m.absorption[c] === 0 ? one : bounded(div(I(m.scattering[c]), s)),
    );
  const certain = (c) => m.absorption[c] === 0 && (m.scattering[c] > 0 || m.ior === 1);
  function first(h, c) {
    if (m.scattering[c] === 0 && m.absorption[c] === 0 && m.ior === 1) return 1;
    return Math.max(
      0,
      ...cones.map((v) => {
        const path = Number.isFinite(v.length)
          ? Math.min(body.diameter, mul(I(h), I(v.length))[1])
          : body.diameter;
        return mul(I(v.mass), beerEnclosure(mul(sigma[c], I(path))[1]))[0];
      }),
    );
  }
  const axial = axialEscape(body.faces, m.ior, sigma, albedo);
  const beforeReset = axes.map((c) => Math.max(first(body.height,c), ...axial.map(f=>f.read(undefined,c).first)));
  const uniform = axes.map((c) => {
    if (certain(c)) return 1;
    const p = I(beforeReset[c]);
    return Math.max(bounded(div(p, add(sub(one, albedo[c]), mul(albedo[c], p))))[0],
      ...axial.map(f=>f.read(undefined,c).escape));
  });
  const effectiveExit = axes.map(c=>renewalExit(albedo[c],uniform[c],beforeReset[c]));
  function escapeAt(h,cell) {
    const escape = [],
      firstExit = [];
    for (const c of axes) {
      const p = I(first(h[1], c));
      firstExit.push(p[0]);
      const local=cell?axial.map(f=>f.read(cell,c)):[];
      const exit=I(Math.max(p[0],beforeReset[c],...local.map(v=>v.first)));
      const alpha = albedo[c],
        r = add(exit, mul(sub(one, exit), mul(alpha, I(uniform[c]))));
      escape.push([
        certain(c) ? 1 : Math.max(uniform[c], bounded(r)[0],...local.map(v=>v.escape)),
        m.absorption[c] ? Math.min(1, beerEnclosure(Math.max(0, mul(I(m.absorption[c]), I(h[0]))[0]))[1]) : 1,
      ]);
    }
    return { escape, firstExit };
  }
  function at(point) {
    if (point?.length !== 3 || !point.every(Number.isFinite)) return;
    const p = point.map(exact),
      h = body.faces.map((f) => dotQ(f.raw, diffQ(f.origin, p)));
    if (h.some((v) => v.n < 0n)) return;
    const distances = h.map((v, j) => div(I(v), body.faces[j].metric));
    return escapeAt([
      Math.max(0, Math.min(...distances.map((v) => v[0]))),
      Math.min(body.height, ...distances.map((v) => v[1])),
    ],point.map(I));
  }
  // Under spatially uniform Lambertian incidence the mean path length of
  // the lossless scattering process is at most 4 eta² V/A. Independent
  // continuous absorption and Jensen give an all-orders escape lower.
  const meanPath = div(mul(I(4), mul(mul(I(m.ior), I(m.ior)), body.volume)), body.area);
  const diffuseEscape = m.absorption.map((v) => (v ? beerEnclosure(mul(I(v), meanPath)[1])[0] : 1));
  let footprints;
  const invEta = div(one, I(m.ior));
  const transmit = (c) => (m.ior === 1 ? 1 : Math.max(0, sub(one, I(interfaceLaw(I(c), invEta).R[1]))[0]));
  const normalTransmission = transmit(1);
  function fromWindow(window) {
    // The central homothetic half of a physical facet lies strictly away
    // from its other supporting planes. Every refracted direction therefore
    // has at least this much material before another interface.
    const half = exact(0.5);
    const box = (P) =>
      axes.map((j) => [Math.min(...P.map((p) => I(p[j])[0])), Math.max(...P.map((p) => I(p[j])[1]))]);
    footprints ??= body.faces.map((f) => {
      const P = f.points.map((p) => p.map((q, j) => mulQ(half, addQ(q, f.center[j]))));
      const gaps = body.faces
        .filter((g) => g.points.some((v) => dotQ(f.raw, diffQ(v, f.origin)).n !== 0n))
        .map((g) => Math.min(...P.map((p) => div(I(dotQ(g.raw, diffQ(g.origin, p))), g.metric)[0])));
      return { f, cell: box(P), whole: box(f.points), depth: Math.max(0, Math.min(...gaps)) };
    });
    const entered = [0, 0, 0],
      redistributed = [0, 0, 0],
      returned = [0, 0, 0],
      ceiling = [0, 0, 0],
      rows = [];
    for (const [j, footprint] of footprints.entries()) {
      const { f, cell, whole, depth } = footprint;
      const irradiance = window.collectInto(solid, cell, f.normal, transmit, normalTransmission, footprint);
      if (!irradiance) return;
      const incident = window.incidentUpper(whole, f.normal, footprint);
      const upper = window.faceMeanUpper?.(j,incident) ?? incident;
      const area = mul(pi, f.area),
        core = mul(I(0.25), area);
      const power = irradiance.map((v) => (v ? Math.max(0, mul(I(v), core)[0]) : 0));
      let admitted;
      if (window.facetSupply) {
        f.chart ??= faceChart(f, body.faces);
        if (f.chart) admitted = window.facetSupply(solid, f, whole, transmit, footprint);
      }
      const panelEntered = [0, 0, 0],
        panelScattered = [0, 0, 0];
      for (const p of admitted?.pupils ?? []) {
        const thickness = Math.max(
          ...body.faces.flatMap((g) => g.points.map((x) => mul(I(p.sign), sub(p.plane, I(x[p.k])))[1])),
        );
        p.response = refractedPupilResponse(p, thickness, m.ior, albedo, sigma, f, body.faces);
        const profile = p.response?.profile;
        if (!profile) continue;
        for (const c of axes) {
          panelEntered[c] = Math.max(panelEntered[c], add(I(panelEntered[c]), I(profile.entered[c]))[0]);
          panelScattered[c] = Math.max(
            panelScattered[c],
            add(I(panelScattered[c]), I(profile.scattered[c]))[0],
          );
        }
      }
      const localized = [0, 0, 0];
      for (const term of admitted?.sources ?? []) {
        const L = sqrt(term.heading.reduce((s, q) => add(s, square(q)), zero));
        if (L[0] <= 0) continue;
        const wi = term.heading.map((q) => div(q, L)),
          mu = bounded(dot(wi, f.normal));
        const entry = interfaceLaw(mu, invEta);
        if (!entry.cos) continue;
        term.inward = wi.map((v, j) =>
          sub(mul(sub(mul(mu, invEta), entry.cos), f.normal[j]), mul(invEta, v)),
        );
        const reach = body.faces.flatMap((g) => {
          const h = dotQ(g.raw, diffQ(g.origin, f.center)),
            out = dot(g.normal, term.inward)[1];
          return h.n > 0n && out > 0 ? [div(div(I(h), g.metric), I(out))[0]] : [];
        });
        const H = reach.length ? Math.max(f.chart.depth, Math.min(...reach)) : f.chart.depth;
        term.height = H;
        term.scattered = term.weighted.map((w, c) => {
          const hit = bounded(sub(one, beerEnclosure(Math.max(0, mul(sigma[c], I(H))[0]))));
          return w ? Math.max(0, mul(I(w), mul(albedo[c], hit))[0]) : 0;
        });
        for (const c of axes) localized[c] = Math.max(0, add(I(localized[c]), I(term.scattered[c]))[0]);
      }
      for (const c of axes) {
        if (upper[c]) ceiling[c] = Math.max(0, add(I(ceiling[c]), mul(area, I(upper[c])))[1]);
        const optical = mul(I(depth), sigma[c]);
        const collision = bounded(sub(one, beerEnclosure(Math.max(0, optical[0]))));
        let S = mul(I(power[c]), mul(albedo[c], collision));
        if (admitted) {
          const tau = Math.max(0, mul(sigma[c], I(f.chart.depth))[0]);
          const C = bounded(sub(one, beerEnclosure(tau)));
          S = I(
            Math.max(
              S[0],
              panelScattered[c],
              localized[c],
              mul(I(admitted.weighted[c]), mul(albedo[c], C))[0],
            ),
          );
          power[c] = Math.max(power[c], admitted.power[c], panelEntered[c]);
        }
        if (!power[c]) continue;
        entered[c] = Math.max(0, add(I(entered[c]), I(power[c]))[0]);
        redistributed[c] = Math.max(0, add(I(redistributed[c]), S)[0]);
        returned[c] = Math.max(0, add(I(returned[c]), mul(S, I(uniform[c])))[0]);
      }
      rows.push({ face: j, depth, power, ...(admitted ? { footprint: admitted } : {}) });
    }
    return { entered, redistributed, returned, ceiling:window.powerCeiling?ceiling.map((q,c)=>Math.min(q,window.powerCeiling[c])):ceiling, rows };
  }
  // Every pair of interior points has an unobstructed straight connection.
  // First-scattered power therefore supplies a uniform volumetric emission
  // after another redistribution. A common part persists at every order.
  let renewal;
  function collisionSupply() {
    if (renewal) return renewal;
    const moments = (body.moments ??= convexMoments(body));
    const D = I(body.diameter),
      d2 = mul(D, D),
      fourPi = mul(I(4), pi);
    const fill = div(mul(I(3), body.volume), mul(fourPi, mul(d2, D)));
    renewal = axes.map((c) => {
      if (!m.scattering[c]) return { unit: 0 };
      const depth = mul(sigma[c], D),
        survival = beerEnclosure(depth[1])[0];
      const collision = sub(one, beerEnclosure(Math.max(0, depth[0])));
      // The cubed radial exit distance has spherical mean 3V/(4pi).
      // Concavity gives a common lower on the next redistribution.
      const continuation = mul(albedo[c], mul(fill, collision))[0];
      const kernel = div(mul(I(m.scattering[c]), I(survival)), mul(fourPi, d2));
      const second = div(kernel, mul(fourPi, mul(sigma[c], square(I(m.ior)))));
      const oldTail = div(mul(second, I(continuation)), sub(one, I(continuation)));
      const chain = collisionChain(body, moments, sigma[c], m.scattering[c], m.ior);
      const guided = axialCollisions(body, axial, sigma[c], m.scattering[c], m.ior);
      const credited = Math.max(0, oldTail[0], chain?.floor ?? 0, ...guided.map(g => g.floor));
      let radial;
      return { unit: Math.max(0, add(second, I(credited))[0]), credited, chain, guided,
        get straightReturns() {
          const law = radial ??= isotropicFlightSum(sigma[c],m.scattering[c]);
          if (!law) return;
          return {
            rate: law.rate, amplitude: law.amplitude,
            point: (x,y)=>law.point(body.faces,x,y),
            ball: (x,y,r)=>law.ball(body.faces,x,y,r),
          };
        },
      };
    });
    return renewal;
  }
  function scatteredSupply(power) {
    return collisionSupply().map(({ unit }, c) => (power[c] ? Math.max(0, mul(I(power[c]), I(unit))[0]) : 0));
  }
  let reach, depth;
  function collisionDepth() {
    if (depth) return depth;
    const prior = geometrySlot?.depthResponse;
    if (
      prior?.body === body &&
      prior.material.ior === m.ior &&
      axes.every(
        (c) =>
          prior.material.absorption[c] === m.absorption[c] &&
          prior.material.scattering[c] === m.scattering[c],
      )
    )
      return (depth = prior.field);
    depth = reciprocalDepth(body, m);
    if (geometrySlot) geometrySlot.depthResponse = { body, material: m, field: depth };
    return depth;
  }
  const scatteringReach = () => (reach ??= convexScatteringReach(body, m));
  function withIncident(input, scatteredFloor = [0, 0, 0], components, primarySource, secondarySource) {
    const limits = input?.range;
    if (
      !limits ||
      limits.length !== 2 ||
      !limits.every(spectrum) ||
      limits[0].some((v, c) => v > limits[1][c])
    )
      return;
    const read = (f, p, d) => input.at?.(f, p, d) ?? limits;
    const deficit = volumeDeficit(body, m, limits[1], input.absorbedPowerLimit);
    const angular =
      components &&
      prismAngularResponse(
        body,
        m.ior,
        components,
        limits[1],
        albedo,
        effectiveExit,
        sigma,
      );
    function upperOver(f, delta) {
      const r = sqrt(delta.reduce((s, v) => add(s, square(v)), zero));
      if (r[0] <= 0) return limits[1];
      const wo = delta.map((v) => div(v, r)),
        mu = bounded(dot(wo, f.normal)),
        eta = I(m.ior);
      const entry = interfaceLaw(mu, div(one, eta));
      const tangent = wo.map((v, j) => sub(v, mul(mu, f.normal[j])));
      const spec = angular.external(tangent.map((v, j) => sub(mul(mu, f.normal[j]), v)));
      if (!entry.cos) return spec;
      const inward = tangent.map((v, j) => neg(add(div(v, eta), mul(entry.cos, f.normal[j]))));
      const { continuation } = angular.budgets(inward);
      return axes.map((c) => Math.min(limits[1][c], mixBand(entry.R, [0, spec[c]], [0, continuation[c]])[1]));
    }
    function inspectFace(id, barycentric, outgoing) {
      const f = body.faces[id];
      if (
        !f ||
        barycentric?.length !== f.points.length ||
        !barycentric.every((v) => Number.isFinite(v) && v >= 0) ||
        !barycentric.some(Boolean) ||
        outgoing?.length !== 3 ||
        !outgoing.every(Number.isFinite) ||
        !outgoing.some(Boolean)
      )
        return;
      const weights = barycentric.map(exact),
        sum = weights.reduce(addQ, exact(0));
      const pos = axes.map((j) =>
          divQ(
            f.points.reduce((s, p, k) => addQ(s, mulQ(weights[k], p[j])), exact(0)),
            sum,
          ),
        );
      return inspectCell(id,pos,outgoing);
    }
    function inspectCell(id, pos, outgoing, comparison = deficit) {
      const f=body.faces[id],cell=pos.map(I);
      const w = outgoing.map(I),
        len = sqrt(dot(w, w));
      if (!(len[0] > 0)) return;
      const wo = w.map((v) => div(v, len)),
        mu = dot(wo, f.normal);
      if (mu[0] <= 0) return;
      const eta = I(m.ior),
        start = interfaceLaw(mu, div(one, eta));
      const tangential = wo.map((v, j) => sub(v, mul(mu, f.normal[j])));
      const spec = read(
        id,
        cell,
        wo.map((_, j) => sub(mul(mu, f.normal[j]), tangential[j])),
      );
      if (!start.cos) return { bounds: spec, scattered: [0, 0, 0] };
      const inward = tangential.map((v, j) => neg(add(div(v, eta), mul(start.cos, f.normal[j]))));
      const budget = angular?.budgets(inward);
      const exits = [];
      for (const [j, g] of body.faces.entries())
        if (j !== id) {
          const D = dot(inward, g.normal);
          if (D[1] <= 0) continue;
          const h = div(I(dotQ(g.raw, diffQ(g.origin, pos))), g.metric);
          const range = [
            Math.max(0, div(h, I(D[1]))[0]),
            D[0] > 0 ? Math.min(body.diameter, div(h, D)[1]) : body.diameter,
          ];
          if (range[0] <= range[1]) exits.push({ j, g, D, range });
        }
      if (!exits.length) return;
      const distance = [Math.min(...exits.map((x) => x.range[0])), Math.min(...exits.map((x) => x.range[1]))];
      const hits = exits.filter((x) => x.range[0] <= distance[1]);
      const primary = primarySource?.(cell, inward, distance[0]);
      const secondary = secondarySource?.(cell, inward, distance[0]);
      let far = limits,
        T = [0, 1];
      if (hits.length === 1) {
        const hit = hits[0],
          end = interfaceLaw(hit.D, eta);
        T = bounded(sub(one, end.R));
        if (end.cos && T[1] > 0) {
          const p = cell.map((v, j) => add(v, mul(distance, inward[j])));
          const d = inward.map((v, j) =>
            add(mul(eta, sub(v, mul(hit.D, hit.g.normal[j]))), mul(end.cos, hit.g.normal[j])),
          );
          far = read(hit.j, p, d);
        }
      }
      const bounds = [[], []],
        scattering = [];
      const meanSource = comparison?.along(
        cell,
        cell.map((v, j) => add(v, mul(distance, inward[j]))),
        distance,
      );
      for (const c of axes) {
        const lo = limits[0][c],
          hi = limits[1][c],
          path = mul(sigma[c], distance);
        const B = [beerEnclosure(Math.max(0, path[1]))[0], beerEnclosure(Math.max(0, path[0]))[1]];
        const residual = certain(c) ? lo : Math.max(0, mul(albedo[c], mul(I(uniform[c]), I(lo)))[0]);
        const atExit = mixBand(
          T,
          [far[0][c], Math.min(far[1][c], budget?.ballistic[c] ?? hi)],
          [residual, budget?.continuation[c] ?? hi],
        );
        const scattered = mul(albedo[c], [Math.max(0, mul(I(uniform[c]), I(lo))[0]), hi]);
        if (angular) scattered[1] = Math.min(scattered[1], angular.collision[c]);
        if (meanSource) scattered[1] = Math.min(scattered[1], meanSource[c]);
        scattered[0] = Math.max(scattered[0], scatteredFloor[c]);
        scattering.push(
          scatteredFloor[c]
            ? Math.max(0, mul(I(scatteredFloor[c]), mul(sub(one, B), sub(one, start.R)))[0])
            : 0,
        );
        const arrival = mixBand(B, atExit, scattered);
        const extra = add(I(primary?.[c] ?? 0), I(secondary?.[c] ?? 0))[0];
        if (extra > 0) {
          arrival[0] = Math.max(arrival[0], add(I(arrival[0]), I(extra))[0]);
          scattering[c] = Math.max(scattering[c], add(I(scattering[c]), mul(I(extra), sub(one, start.R)))[0]);
        }
        const value = mixBand(start.R, [spec[0][c], spec[1][c]], arrival);
        bounds[0].push(value[0]);
        bounds[1].push(Math.min(hi, value[1]));
      }
      return {
        bounds,
        scattered: scattering,
        ...(meanSource && { meanSource }),
        ...(primary ? { primary } : {}),
        ...(secondary ? { secondary } : {}),
      };
    }
    function contact(comparison) {
      return (id, point, outgoing) => {
        const f = body.faces[id];
        if (
          !f ||
          dotQ(f.raw, diffQ(point, f.origin)).n ||
          body.faces.some((g) => dotQ(g.raw, diffQ(point, g.origin)).n > 0n)
        ) return;
        return inspectCell(id, point, outgoing, comparison)?.bounds;
      };
    }
    return {
      inspectFace,
      deficit,
      readContact: contact(deficit),
      withVolumeBudget(source) {
        const tagged = input.budget && source?.exceptional ? {
          ...source,
          exceptional: source.exceptional.map((q,c)=>q ? mul(I(q),I(input.budget[c].absorbed))[1] : 0),
        } : source;
        const comparison = volumeDeficit(body, m, limits[1], input.absorbedPowerLimit, tagged);
        return { deficit: comparison, readContact: contact(comparison) };
      },
      readFace: (...args) => inspectFace(...args)?.bounds,
      ...(angular ? { angular, upperOver } : {}),
    };
  }
  const preparedWindows = new WeakMap();
  function withWindow(window) {
    if (!window?.incidentOn) return;
    if (!preparedWindows.has(window)) {
      const input = window.incidentOn(solid);
      if (!input) return;
      const power = window.preparedPower ?? fromWindow(window);
      // The two analytical admissions can credit overlapping photons from
      // the same lamp and face. Compare their bounds before summing faces.
      function mergeSources(old, next, source) {
        if (!old) return next;
        if (!next) return old;
        const best =
          (key) =>
          (...args) => {
            const a = old[key](...args),
              b = next[key](...args);
            return a.map((v, c) => Math.max(v, b[c]));
          };
        return { ...old, source, pupil: next, point: best('point'), chord: best('chord') };
      }
      // Two constructions on the same source and entry face can describe
      // overlapping photons. Keep their identities through escape.
      const scatterMeasures = new Map();
      function retainMeasure(face, source, modes, power) {
        const key = face + ',' + source;
        if (!scatterMeasures.has(key)) scatterMeasures.set(key, []);
        scatterMeasures.get(key).push({ modes, power });
      }
      function windowTerms(potential) {
        return power.rows.flatMap((r) => {
          const f = body.faces[r.face],
            foot = r.footprint,
            joint = new Map();
          for (const s of foot?.sources ?? []) {
            const field = potential
              ? collisionPotential(f, s, m.ior, albedo, sigma, body.diameter)
              : refractedVolumeSource(f, s, m.ior, albedo, sigma);
            if (field) {
              joint.set(s.source, field);
              if (potential) retainMeasure(r.face, s.source, field.modes, s.scattered);
            }
          }
          for (const p of foot?.pupils ?? []) {
            const profile = p.response?.profile;
            const field = potential
              ? profile && collisionPotential(profile, profile, m.ior, albedo, sigma, body.diameter)
              : p.response;
            if (field) {
              joint.set(p.source, mergeSources(joint.get(p.source), field, p.source));
              if (potential) retainMeasure(r.face, p.source, field.modes, profile.scattered);
            }
          }
          return [...joint.values()];
        });
      }
      const sources = windowTerms(false),
        potentials = windowTerms(true);
      const sum = (a, b) => a.map((v, c) => (b[c] ? Math.max(v, add(I(v), I(b[c]))[0]) : v));
      function along(terms) {
        return terms.length
          ? (p, d, L) => terms.reduce((v, t) => sum(v, t.chord(p, d, L)), [0, 0, 0])
          : undefined;
      }
      const primarySource = along(sources),
        second = along(potentials);
      const supply = collisionSupply();
      // Apply the same law to the actual first-collision distributions.
      // Alternatives on a source and entry face can overlap. Their excess
      // over the common per-watt floor competes before adding other faces.
      const positive = (x) => (Number.isFinite(x) && x > 0 ? x : 0);
      const addLower = (x, y) => (x && y ? positive(add(I(x), I(y))[0]) : x || y);
      const chains = supply.map(({ credited }, c) => {
        const groups = [];
        for (const alternatives of scatterMeasures.values()) {
          const rows = [];
          for (const donor of alternatives) {
            const mode = donor.modes[c],
              weight = donor.power[c];
            if (!mode || !weight) continue;
            const law = collisionChain(body, body.moments, sigma[c], m.scattering[c], m.ior, mode, supply[c].straightReturns);
            // Reverse the whole sequence between isotropic collisions.
            // Its final straight connector now ends at the known source
            // distribution. This comparison holds everywhere in the body.
            const reciprocal = supply[c].guided.map(g => g.bound(mode.center, I(mode.variance)));
            if (law || reciprocal.length)
              rows.push({ law, weight, minimum: Math.max(law?.floor ?? 0, ...reciprocal) });
          }
          if (rows.length) groups.push(rows);
        }
        const floor = groups.reduce(
          (v, rows) =>
            addLower(
              v,
              Math.max(
                ...rows.map(({ minimum, weight }) => positive(mul(I(weight), sub(I(minimum), I(credited)))[0])),
              ),
            ),
          0,
        );
        return { groups, floor };
      });
      const scatteredFloor = scatteredSupply(power.redistributed).map((v, c) => addLower(v, chains[c].floor));
      const later = (p, d, L, screened = false) => {
        let depth;
        return supply.map(({ chain, credited }, c) => {
          const powerIn = power.redistributed[c];
          if (!chain || !powerIn || !(L > 0)) return 0;
          const t = flight(sigma[c], L);
          if (!t.p) return 0;
          const { groups, floor } = chains[c];
          if (screened && groups.length)
            depth ??= interiorDepth(body.faces, p.map((v, j) => add(v, mul(I(L / 2), d[j]))));
          // Remove the uniform credit under the same normalized flight
          // measure before multiplying by its lower mass.
          const amount = (law, weight, minimum) => {
            const value = Math.max(minimum, law?.meanAlong(p, d, t, L, depth) ?? 0);
            return positive(mul(I(weight), sub(I(value), I(credited)))[0]);
          };
          const conditioned = groups.reduce(
            (v, rows) => addLower(v, Math.max(...rows.map(r => amount(r.law, r.weight, r.minimum)))),
            0,
          );
          const excess = sub(I(Math.max(conditioned, amount(chain, powerIn, 0))), I(floor));
          return positive(mul(I(t.p), excess)[0]);
        });
      };
      const secondarySource = supply.some((r, c) => r.chain && power.redistributed[c])
        ? (p, d, L) => sum(second?.(p, d, L) ?? [0, 0, 0], later(p, d, L))
        : second;
      const planes = body.faces.map((f) => ({ face: f, origin: f.origin.map(I) }));
      function sourceAt(position, terms) {
        if (position?.length !== 3 || !position.every(Number.isFinite)) return;
        const cell = position.map(I);
        let exactPosition;
        for (const { face, origin } of planes) {
          const h = dot(
            face.normal,
            origin.map((v, k) => sub(v, cell[k])),
          );
          if (h[1] < 0) return;
          if (h[0] < 0 && dotQ(face.raw, diffQ(face.origin, (exactPosition ??= position.map(exact)))).n < 0n)
            return;
        }
        return terms.reduce((v, s) => sum(v, s.point(cell)), [0, 0, 0]);
      }
      function towards(f, cell, delta, depth) {
        const L = sqrt(delta.reduce((r, v) => add(r, square(v)), zero));
        if (L[0] <= 0) return [0, 0, 0];
        const wo = delta.map((v) => div(v, L)),
          mu = bounded(dot(wo, f.normal)),
          ratio = div(one, I(m.ior));
        const enter = interfaceLaw(mu, ratio);
        if (!enter.cos) return [0, 0, 0];
        const d = wo.map((v, j) => sub(mul(sub(mul(mu, ratio), enter.cos), f.normal[j]), mul(ratio, v)));
        return sum(
          primarySource?.(cell, d, depth) ?? [0, 0, 0],
          secondarySource?.(cell, d, depth) ?? [0, 0, 0],
        );
      }
      function bind(incident, floor, ceiling) {
        const field = withIncident(incident, floor, incident.components, primarySource, secondarySource);
        const donors = footprints.map((f) => ({
          ...f,
          source: floor.map((v, c) =>
            v
              ? Math.max(0, mul(I(v), sub(one, beerEnclosure(Math.max(0, mul(sigma[c], I(f.depth))[0]))))[0])
              : 0,
          ),
        }));
        const onward = window.outwardFrom(
          solid,
          donors,
          incident.range[1],
          transmit,
          field.upperOver,
          field.angular?.projected,
          ceiling,
          (primarySource || secondarySource) && towards,
        );
        let deposition;
        function scatteredAperture(id, cosine, work) {
          const port = collisionDepth().aperture(id, cosine, work);
          if (!port) return;
          if (!deposition) {
            const reduced =
              field.angular?.collision ?? incident.range[1].map((v, c) => mul(I(v), albedo[c])[1]);
            const scale = mul(mul(I(4), pi), mul(I(m.ior), I(m.ior)));
            const peak = reduced.map((v, c) => (v ? mul(I(v), mul(scale, sigma[c]))[1] : 0));
            const total = peak.map((q, c) => {
              if (!q) return [0, 0];
              const again = mul(albedo[c], sub(one, I(effectiveExit[c])));
              const den = sub(one, again);
              const cap = mul(I(q), body.volume)[1];
              const high =
                den[0] > 0 && Number.isFinite(ceiling[c])
                  ? Math.min(cap, div(mul(I(ceiling[c]), albedo[c]), den)[1])
                  : cap;
              const rate = incident.budget?.[c].scattered;
              const room = incident.ingress?.[c];
              const shared = Number.isFinite(rate) && Number.isFinite(room)
                ? mul(I(rate),I(room))[1] : Infinity;
              return [power.redistributed[c], Math.min(high,shared)];
            });
            deposition = { reduced, peak, total };
          }
          const { reduced, peak, total } = deposition;
          const mass = port.mass(0, 1);
          const illuminate = (measure) =>
            measure?.map((q, c) => [
              q[0] && floor[c] ? Math.max(0, mul(I(q[0]), I(floor[c]))[0]) : 0,
              q[1] && reduced[c] ? mul(I(q[1]), I(reduced[c]))[1] : 0,
            ]);
          const radiance = illuminate(mass);
          const weighted = port.collect(total, peak);
          const etendue = mul(body.faces[id].area, port.projected);
          let fromFirstScatter = [0, 0, 0];
          let fromRenewal = [0, 0, 0];
          if (cosine[0] !== cosine[1])
            for (const donors of scatterMeasures.values()) {
              const best = [0, 0, 0];
              const renewed = [0, 0, 0];
              for (const donor of donors)
                donor.modes.forEach((mode, c) => {
                  if (!mode) return;
                  const q = port.escapeComparison(mode.center, c);
                  const power = I(donor.power[c]);
                  best[c] = Math.max(best[c], mul(power, I(q.first))[0]);
                  renewed[c] = Math.max(renewed[c], mul(power, I(q.renewed))[0]);
                });
              fromFirstScatter = sum(fromFirstScatter, best);
              fromRenewal = sum(fromRenewal, renewed);
            }
          const flux = radiance.map((q, c) => {
            const incident = mul(q, etendue);
            return [
              Math.max(0, incident[0], weighted?.[c][0] ?? 0, fromRenewal[c]),
              Math.min(incident[1], weighted?.[c][1] ?? Infinity, ceiling[c]),
            ];
          });
          const inSubvolume = (...cut) => illuminate(port.throughCut(...cut));
          return { radiance, flux, port, deposition, inSubvolume, fromFirstScatter, fromRenewal };
        }
        return {
          ...field,
          scatteredFloor: floor,
          onward,
          scatteredAperture,
          scatteringMeasures: {
            groups: scatterMeasures.size,
            alternatives: [...scatterMeasures.values()].reduce((s, a) => s + a.length, 0),
          },
        };
      }
      function withReturns(gain, extraFloor, ceiling, emission, incidentLower, absorbedPowerLimit, budget, ingress) {
        const cap = gain.map((g, c) =>
          g < 1 ? Math.min(emission[c], div(I(input.range[1][c]), sub(one, I(g)))[1]) : emission[c],
        );
        const extra = gain.map((g, c) => (g && cap[c] ? mul(I(g), I(cap[c]))[1] : 0));
        const incident = {
          range: [[0, 0, 0], cap],
          absorbedPowerLimit,
          budget,
          ingress,
          components: input.components && [...input.components, { peak: extra }],
          at(f, p, d) {
            const [lo, hi] = input.at(f, p, d);
            const supplied = incidentLower?.(f, p, d);
            return [
              supplied ? lo.map((v, c) => (supplied[c] ? Math.max(v, add(I(v), I(supplied[c]))[0]) : v)) : lo,
              hi.map((v, c) => Math.min(cap[c], add(I(v), I(extra[c]))[1])),
            ];
          },
        };
        const floor = scatteredFloor.map((v, c) =>
          extraFloor[c] ? Math.max(v, add(I(v), I(extraFloor[c]))[0]) : v,
        );
        return bind(incident, floor, ceiling);
      }
      preparedWindows.set(window, {
        ...bind(input, scatteredFloor, power.ceiling),
        power,
        withReturns,
        transmit,
        primarySource,
        sources,
        secondarySource,
        laterSource: later,
        potentials,
        firstSourceAt: (p) => sourceAt(p, sources),
        secondSourceAt: (p) => sourceAt(p, potentials),
      });
    }
    return preparedWindows.get(window);
  }
  return {
    work,
    faces: body.faces,
    area: body.area,
    volume: body.volume,
    height: body.height,
    diameter: body.diameter,
    cones,
    axial,
    beforeReset,
    effectiveExit,
    sigma,
    albedo,
    uniform,
    at,
    first,
    isotropicDepth: h=>escapeAt(h),
    meanPath,
    diffuseEscape,
    scatteredSupply,
    collisionSupply,
    scatteringReach,
    collisionDepth,
    withIncident: (input) => withIncident(input),
    fromWindow,
    withWindow,
  };
}

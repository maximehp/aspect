// Continuous comparison between complete solutions with the same passive
// interface/streaming laws. Values at dielectric events are reduced radiance
// (radiance / index²). No camera, registered directions or field samples.
import { exact, subQ, dotQ, crossQ } from '../authored-scalar.js';
import { axialEscape, renewalExit } from './axial-escape.js';
import { interval, add, mul, div, sqrt, angle, beerEnclosure } from '../elementary-interval.js';

const one = interval(1),
  zero = interval(0);
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const channels = [0, 1, 2];
const rgb = (x) => Array.isArray(x) && x.length === 3 && x.every((v) => Number.isFinite(v) && v >= 0);
const passive = (x) => rgb(x) && x.every((v) => v <= 1);
const minusQ = (a, b) => a.map((x, i) => subQ(x, b[i]));

function convexBoundary(solid, facets) {
  if (
    solid.vertices.length < 4 ||
    solid.faces.length < 4 ||
    !solid.vertices.every((p) => p?.length === 3 && p.every(Number.isFinite))
  )
    return false;
  const vertices = solid.vertices.map((p) => p.map(exact)),
    edges = new Set();
  for (const face of solid.faces) {
    if (
      face.length < 3 ||
      new Set(face).size !== face.length ||
      face.some((i) => !Number.isInteger(i) || !vertices[i])
    )
      return false;
    const points = face.map((i) => vertices[i]);
    const normal = crossQ(minusQ(points[1], points[0]), minusQ(points[2], points[0]));
    const depths = vertices.map((p) => dotQ(normal, minusQ(p, points[0])).n);
    if (normal.every((v) => !v.n) || !depths.some((d) => d < 0n) || depths.some((d) => d > 0n)) return false;
    const metric = sqrt(interval(dotQ(normal, normal)));
    facets.push({
      raw: normal,
      metric,
      normal: normal.map((x) => div(interval(x), metric)),
      origin: points[0],
      points,
    });
    for (let i = 0; i < points.length; i++) {
      const next = (i + 1) % points.length,
        edge = face[i] + ',' + face[next];
      if (edges.has(edge) || dotQ(normal, minusQ(points[i], points[0])).n !== 0n) return false;
      const inward = crossQ(normal, minusQ(points[next], points[i]));
      if (points.some((p) => dotQ(inward, minusQ(p, points[i])).n < 0n)) return false;
      edges.add(edge);
    }
  }
  return edges.size > 0 && [...edges].every((edge) => edges.has(edge.split(',').reverse().join(',')));
}

// For the supporting plane nearest x, directions in its critical cone
// first hit some face with an incidence cosine at least as large. Integrate
// a positive lower bound on polarized transmission over that entire cone.
function escapeCone(index, depth, extinction) {
  const t = div(one, interval(index)),
    t2 = mul(t, t);
  const critical = sqrt(sub(one, t2));
  if (!(critical[0] > 0)) return 0;
  const mass = sub(t, mul(critical, angle(div(t, critical))));
  if (!(mass[0] > 0)) return 0;
  // J = atanh(t) - t. Bound the remaining positive odd powers geometrically.
  let power = t,
    J = zero;
  for (let i = 3; i <= 15; i += 2) {
    power = mul(power, t2);
    J = add(J, div(power, interval(i)));
  }
  J = add(J, div(mul(power, t2), mul(interval(17), sub(one, t2))));
  const inverseCosine = Math.min(div(one, critical)[1], div(J, mass)[1]);
  const linear = sub(one, critical);
  const factor = add(one, div(mul(linear, linear), mass));
  const lower = div(mul(interval(2), mass), mul(factor, factor))[0];
  const tau = mul(mul(interval(depth), interval(extinction)), interval(inverseCosine))[1];
  return Math.max(0, mul(interval(lower), beerEnclosure(tau))[0]);
}

const bounds = (points) =>
  channels.map((k) => [Math.min(...points.map((p) => p[k])), Math.max(...points.map((p) => p[k]))]);
const boxBounds = (c, h) =>
  channels.map((k) => [sub(interval(c[k]), interval(h[k]))[0], add(interval(c[k]), interval(h[k]))[1]]);
function separation(a, b) {
  // The largest separating-axis distance is a lower bound on every chord.
  return Math.max(
    0,
    ...channels.map((k) =>
      Math.max(sub(interval(a[k][0]), interval(b[k][1]))[0], sub(interval(b[k][0]), interval(a[k][1]))[0]),
    ),
  );
}

function mediumLaw(m) {
  const scatter = m.scattering ?? [0, 0, 0],
    absorb = m.absorption ?? [0, 0, 0];
  if (!rgb(scatter) || !rgb(absorb) || (m.anisotropy ?? 0) !== 0 || (m.phase ?? 'isotropic') !== 'isotropic')
    return;
  const sigma = channels.map((k) => add(interval(scatter[k]), interval(absorb[k])));
  const albedo = channels.map((k) =>
    !scatter[k] ? 0 : absorb[k] === 0 ? 1 : Math.min(1, div(interval(scatter[k]), sigma[k])[1]),
  );
  if (!albedo.every(Number.isFinite)) return;
  return { sigma, albedo };
}

export function collisionFeedback(room, g) {
  const surfaces = [],
    ambient = [],
    interiors = [],
    redirects = [];
  const addSurface = (law) => {
    if (!passive(law)) return false;
    surfaces.push(law);
    return true;
  };
  for (const s of g.shapes) {
    const m = s.m;
    if (m.kind === 'thinGlass') {
      if (!(m.ior >= 1) || !Number.isFinite(m.ior) || !passive(m.transmittance) || !s.vertices) return;
      redirects.push(bounds(s.vertices));
    } else if (m.kind === 'dielectric') {
      if (!(m.ior > 1) || !Number.isFinite(m.ior) || !s.region) return;
      if (s.radius) redirects.push(boxBounds(s.center, [s.radius, s.radius, s.radius]));
    } else if (m.kind === 'diffuse') {
      if (!addSurface(m.color)) return;
    } else if (m.kind === 'mirror' || m.kind === 'glossy') {
      if (m.kind === 'glossy' && !(m.roughness > 0 && m.roughness <= 1)) return;
      if (!addSurface(m.reflectance)) return;
    } else return;
  }
  for (const m of room.media ?? []) {
    const law = mediumLaw(m);
    if (
      !law ||
      !rgb(m.half) ||
      m.half.includes(0) ||
      m.center?.length !== 3 ||
      !m.center.every(Number.isFinite)
    )
      return;
    ambient.push({ ...law, center: m.center, half: m.half });
  }
  for (const solid of room.solids ?? []) {
    if (solid.material.kind !== 'dielectric') continue;
    const law = mediumLaw(solid.material);
    const facets = [];
    if (!law || !convexBoundary(solid, facets)) return;
    const alpha = law.sigma.map((s, c) =>
      solid.material.scattering?.[c] ? div(interval(solid.material.scattering[c]), s) : zero,
    );
    const axial = axialEscape(facets, solid.material.ior, law.sigma, alpha);
    const box = bounds(solid.vertices);
    const depth = Math.min(...box.map(([lo, hi]) => mul(sub(interval(hi), interval(lo)), interval(0.5))[1]));
    interiors.push({ ...law, index: solid.material.ior, box, depth, axial, alpha });
  }
  // The scene geometry service currently supplies only non-scattering balls.
  if (g.regions.some((r) => r.ball && r.scattering.some((v) => v !== 0))) return;
  for (const body of interiors) {
    const foreign = [...redirects, ...interiors.filter((s) => s !== body).map((s) => s.box)];
    const clearance = Math.min(Infinity, ...foreign.map((s) => separation(body.box, s)));
    // One homogeneous exterior volume. For overlaps use only the basic
    // passivity comparison until the exterior interval law is established.
    const air = ambient.length === 1 ? ambient[0] : undefined;
    const airDistance = air
      ? Math.max(
          0,
          Math.min(
            ...channels.flatMap((k) => [
              // Inward bounds on the distance to the authored air box boundary.
              sub(interval(body.box[k][0]), sub(interval(air.center[k]), interval(air.half[k])))[0],
              sub(add(interval(air.center[k]), interval(air.half[k])), interval(body.box[k][1]))[0],
            ]),
          ),
        )
      : 0;
    body.firstExit = body.sigma.map((s) => (clearance > 0 ? escapeCone(body.index, body.depth, s[1]) : 0));
    body.renewal = channels.map((k) =>
      Math.max(
        body.firstExit[k],
        ...body.axial.map((f) => {
          if (!(clearance > 0)) return 0;
          const { escape, first } = f.read(undefined, k);
          return renewalExit(body.alpha[k], escape, first);
        }),
      ),
    );
    const exterior = (exit) => channels.map((k) => {
      if (!foreign.length) return exit[k];
      if (!air || !(airDistance > 0 && clearance > 0)) return 0;
      const tau = Math.max(0, mul(air.sigma[k], interval(Math.min(airDistance, clearance)))[0]);
      return Math.max(0, mul(interval(exit[k]), sub(one, beerEnclosure(tau)))[0]);
    });
    body.exteriorEvent = exterior(body.firstExit);
    body.exteriorRenewal = exterior(body.renewal);
  }
  const maximum = (items, k) => Math.max(0, ...items.map((s) => s[k]));
  const surface = channels.map((k) => maximum(surfaces, k));
  const air = channels.map((k) =>
    maximum(
      ambient.map((a) => a.albedo),
      k,
    ),
  );
  // A single combined region can use its escaping fraction in the global
  // comparison. Other solid volumes are also covered by their own rows.
  function response({ surface: ds, ambient: da, solid: dw, terminal: dt }) {
    if (![ds, da, dw, dt].every(rgb))
      throw TypeError('Supply RGB uniform residual bounds for all four domains');
    return channels.map((k) => {
      const outside = [{ d: dt[k], r: 0 }];
      if (surfaces.length) outside.push({ d: ds[k], r: surface[k] });
      if (ambient.length) outside.push({ d: da[k], r: air[k] });
      function ratio(d, loss) {
        if (d === 0) return 0;
        return loss > 0 ? div(interval(d), interval(loss))[1] : Infinity;
      }
      let cap = Math.max(...outside.map(({ d, r }) => ratio(d, sub(one, interval(r))[0])));
      for (const body of interiors) {
        const w = interval(body.albedo[k]),
          p = interval(body.exteriorRenewal[k]);
        for (const { d, r } of outside) {
          const loss = add(sub(one, w), mul(mul(w, p), sub(one, interval(r))))[0];
          const drive = dw[k] === 0 && d === 0 ? 0 : add(interval(dw[k]), mul(mul(w, p), interval(d)))[1];
          cap = Math.max(cap, ratio(drive, loss));
        }
      }
      return cap;
    });
  }
  return {
    response,
    surface,
    ambient: air,
    solids: interiors.map((b) => ({
      albedo: b.albedo,
      depth: b.depth,
      firstExit: b.firstExit,
      renewal: b.renewal,
      exteriorEvent: b.exteriorEvent,
      exteriorRenewal: b.exteriorRenewal,
    })),
  };
}

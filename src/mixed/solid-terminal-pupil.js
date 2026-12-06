// Projected measure at a receiver of the rays which can connect two exterior
// domains through one homogeneous solid before a redistribution. Internal
// reflection preserves these constraints for any number of encounters.
import { interval as I, add, mul, div, sqrt, angle, pi } from '../elementary-interval.js';
import { projectedBoundaryMass } from './projected-boundary-mass.js';
import { crossQ, dotQ } from '../authored-scalar.js';
import { conservedAxes } from './prism-angular-response.js';
import { planarSolidCollision } from './planar-solid-collision.js';
import { finitePupilMeasure } from './finite-pupil-measure.js';
import { sphereAngularWindow } from './sphere-angular-concentration.js';

import { convexFlightAngle } from './swept-aperture.js';
const axes = [0, 1, 2],
  one = I(1);
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const dot = (a, b) => a.reduce((s, v, j) => add(s, mul(v, b[j])), I(0));
const abs = (q) => [Math.max(0, q[0], -q[1]), Math.max(-q[0], q[1])];
const square = (q) => mul(abs(q), abs(q));
const norm = (v) => sqrt(v.reduce((s, x) => add(s, square(x)), I(0)));
const delta = (a, b) => a.map((x, j) => sub(x, b[j]));
const cross = (a, b) =>
  axes.map((j) => {
    const k = (j + 1) % 3,
      l = (j + 2) % 3;
    return sub(mul(a[k], b[l]), mul(a[l], b[k]));
  });
const cap = (x) => Math.max(0, Math.min(1, x));
function meridianFraction(height, radius) {
  if (!(height > radius)) return 1;
  const q = div(I(radius), I(height)),
    c = sqrt(sub(one, square(q)));
  return c[0] > 0 ? Math.min(1, div(mul(I(2), angle(div(q, c))), pi)[1]) : 1;
}
const disjoint = (a, b) => a[1] < b[0] || b[1] < a[0];

// External reflection preserves the absolute component. Across each
// exterior interface its interior value is one of the two Snell bands.
// Allowing either face type independently can only enlarge the support.
function compatible(outgoing, incoming) {
  return (
    outgoing.every((a, j) => !disjoint(a.exterior, incoming[j].exterior)) ||
    outgoing.every((a, j) => a.interior.some((x) => incoming[j].interior.some((y) => !disjoint(x, y))))
  );
}

// Express |v·e|/|v| using the transverse norm. The same axial component
// occurs in numerator and denominator, even for a receiver touching a face.
function axial(d, e) {
  const a = abs(dot(d, e)),
    t = norm(cross(d, e));
  const low = norm([I(a[0]), I(t[1])])[1],
    high = norm([I(a[1]), I(t[0])])[0];
  return [low > 0 ? cap(div(I(a[0]), I(low))[0]) : 0, high > 0 ? cap(div(I(a[1]), I(high))[1]) : 1];
}
function bands(d, e, eta) {
  const u = axial(d, e),
    v = div(u, eta),
    ct = sqrt(sub(one, div(sub(one, square(u)), square(eta))));
  return { exterior: u, interior: [v, ct] };
}

// Across an extrusion every specular encounter preserves the absolute
// axial optical momentum inside. Entry and exit can each be a cap or a
// side. In external squared cosine coordinates their offsets cancel or
// differ by exactly eta²-1. This covers prompt reflection as well.
export function axialReturns(u, eta) {
  const shift = sub(square(eta), one);
  const spans = [u];
  for (const sign of [-1, 1]) {
    const q = add(square(u), mul(I(sign), shift));
    if (q[1] >= 0 && q[0] <= 1) spans.push(sqrt([Math.max(0, q[0]), Math.min(1, q[1])]));
  }
  const result = [];
  for (const [a, b] of spans.sort((x, y) => x[0] - y[0])) {
    const last = result.at(-1);
    if (last && a <= last[1]) last[1] = Math.max(last[1], b);
    else result.push([a, b]);
  }
  return result;
}

// Solid angle is d(absolute cosine) d(azimuth) on each sign.
// Antipodal pairing bounds normalized projected density by two for
// every receiving normal. A separated transverse disk also limits
// the azimuth and a one-sided receiver removes the opposite sign.
function axialDensity(e, v, boxDelta, radius) {
  const gap = norm(cross(v, e))[0];
  if (!(gap > radius)) return 2;
  const s = div(I(radius), I(gap)),
    c = sqrt(sub(one, square(s)));
  if (!(c[0] > 0)) return 2;
  const z = dot(boxDelta, e);
  const sides = z[0] > 0 || z[1] < 0 ? 1 : 2;
  return Math.min(2, div(mul(I(2 * sides), angle(div(s, c))), pi)[1]);
}

export function terminalTarget(box) {
  const center = box.map((b) => I(b[0] / 2 + b[1] / 2));
  return { box, center, radius: norm(delta(box, center))[1] };
}
export function solidTerminalPupil(body, shape, facets, restrictAxial = false) {
  const eta = I(shape.material.ior);
  // Keep the receiver law independent of the room in which it was first used.
  const sphere = Boolean(body.box.sphere),
    box = body.box.map((r) => r.slice()),
    center = body.center,
    radius = body.radius;
  const invariant = facets ? conservedAxes(facets) : [];
  const basis = invariant.map((f) => f.normal);
  // Between visits a reflecting plane parallel to the extrusion
  // preserves signed axial speed. Departure through a supporting cap
  // moves away forever. Every return therefore connects two sides,
  // preserving the same internal absolute optical momentum.
  function returningAxes(chart) {
    if (!invariant.length || !chart) return [];
    const normal = crossQ(chart.axisU, chart.axisV);
    return invariant.flatMap(({ raw }, j) => (dotQ(raw, normal).n ? [] : [j]));
  }
  const planes = facets?.map((f) => ({
    boundary: projectedBoundaryMass(f.points.map((p) => p.map(I))),
    origin: f.origin.map(I),
    unit: f.normal,
    area: f.area[1],
    box: axes.map((j) => [
      Math.min(...f.points.map((p) => I(p[j])[0])),
      Math.max(...f.points.map((p) => I(p[j])[1])),
    ]),
  }));
  const collision = planarSolidCollision(facets, planes, shape.material);
  const clearSphere = sphere && !shape.material.scattering?.some(Boolean);
  function target(t) {
    const window = clearSphere
      ? sphereAngularWindow(radius, eta[0], norm(delta(t.center, center))[0], t.radius)
      : undefined;
    const support = basis.map((e) => bands(delta(t.box, box), e, eta));
    return {
      ...t,
      window,
      bands: support,
      returns: restrictAxial ? support.map((b) => axialReturns(b.exterior, eta)) : undefined,
    };
  }
  function receiver(cell, n, uncut) {
    let pupil = uncut;
    if (planes) {
      let faces = 0;
      for (const f of planes) {
        if (dot(f.unit, delta(cell, f.origin))[1] <= 0) continue;
        const p = Math.min(finitePupilMeasure(f, cell, n), f.boundary(cell)?.(n)?.[1] ?? 1);
        if (p) faces = add(I(faces), I(p))[1];
      }
      pupil = Math.min(pupil, faces);
    }
    const outgoing = basis.map((e) => bands(delta(cell, box), e, eta));
    const v = delta(cell, center),
      D = norm(v),
      h = dot(v, n);
    const sine = D[0] > radius ? div(I(radius), I(D[0]))[1] : 1;
    const density = [];
    function through(t) {
      if (!pupil) return 0;
      if (sphere && sine < 1) {
        // Source endpoints must lie in the ray plane through C and P. About
        // CP they lie in two opposite angular windows with half width asin(r/H).
        const H = div(norm(cross(delta(t.center, center), v)), I(D[1]))[0];
        const fraction = meridianFraction(H, t.radius);
        const sin2 = square(I(sine)),
          cos = sqrt(sub(one, sin2));
        // For a whole front-facing cap the transverse cosine terms cancel
        // between opposite sectors. Across the horizon use unit projection.
        const projected =
          -h[1] >= radius ? mul(sin2, div(I(-h[0]), I(D[0])))[1] : div(mul(I(2), sin2), add(one, cos))[1];
        let limit = Math.min(pupil, mul(I(fraction), I(projected))[1]);
        if (t.window) {
          // Opposite meridians can have different admitted incidence
          // sets. Bound the positive receiver projection on each one.
          const mass = mul(I(fraction), mul(sin2, I(t.window(sine))));
          // dOmega <= 2*pi*sine² sin(i) di after azimuth integration.
          limit = Math.min(limit, mul(I(2), mass)[1]);
          if (cos[0] > 0) {
            const weight = Math.max(0, add(div([-h[1], -h[0]], D), div(I(sine), cos))[1]);
            limit = Math.min(limit, mul(mass, I(Math.min(weight, div(one, cos)[1])))[1]);
          }
        }
        return limit;
      }
      if (!compatible(outgoing, t.bands)) return 0;
      if (!restrictAxial) return pupil;
      let result = pupil;
      for (const [j, spans] of t.returns.entries()) {
        const [a, b] = outgoing[j].exterior;
        let width = 0;
        for (const [l, h] of spans) {
          const low = Math.max(l, a),
            high = Math.min(h, b);
          if (high > low) width = add(I(width), sub(I(high), I(low)))[1];
        }
        if (!width) return 0;
        if (width >= 1) continue;
        density[j] ??= axialDensity(basis[j], v, delta(cell, box), radius);
        result = Math.min(result, mul(I(width), I(density[j]))[1]);
      }
      return result;
    }
    return { pupil, through, axial: outgoing };
  }
  // Unprojected angular mass averaged on a complete gas chord.
  // Use the unoccluded ball for the meridian fraction. Shadows can
  // select precisely these meridians, so intersect their mass separately.
  function chord(p, q, ball) {
    const hull = (a, b) => a.map((x, j) => [Math.min(x[0], b[j][0]), Math.max(x[1], b[j][1])]);
    if (!sphere) {
      const outgoing = basis.map((e) => bands(delta(hull(p, q), box), e, eta));
      return (t) => (compatible(outgoing, t.bands) ? ball : 0);
    }
    const a = delta(p, center),
      b = delta(q, center);
    const far = Math.max(norm(a)[1], norm(b)[1]);
    if (!(far > 0)) return () => ball;
    return (t) => {
      const r = delta(t.center, center);
      // The cross product is affine along the segment. Preserve the
      // common parameter before taking its transverse norm.
      const h = div(norm(hull(cross(r, a), cross(r, b))), I(far))[0];
      return Math.min(ball, mul(I(ball), I(meridianFraction(h, t.radius)))[1]);
    };
  }
  return {
    target,
    chord,
    receiver,
    collision,
    compatible,
    returningAxes,
    flightAngle: facets && convexFlightAngle(facets),
  };
}

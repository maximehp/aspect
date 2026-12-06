// Lambertian collection of a sphere's apparent disk through homogeneous air.
// Input directions point from the receiver into the scene. This primitive
// requires a clear receiver-to-sphere segment throughout the visible disk.
// The two incoming expressions are sphere radiance and the air source per
// unit extinction, each constant + linear in direction. The latter must be
// spatially constant on the segment. Neither law is inferred from samples.
import { dot } from '../cpu-geometry.js';

const finiteVector = (v) => v?.length === 3 && Array.from(v).every(Number.isFinite);
const finiteBox = (box) =>
  box?.length === 3 && box.every((b) => b?.length === 2 && b.every(Number.isFinite) && b[0] <= b[1]);
const zero = [0, 0, 0];

// Prove the entire bundle clear using authored bounds. The domain is the
// intersection of the receiver face with three world-coordinate intervals.
// Overlap of an enclosing box says only that a stronger proof is needed.
export function qualifyClearSphereBundle(scene, sphere, receiver, domain) {
  if (
    !sphere?.radius ||
    receiver?.m?.kind !== 'diffuse' ||
    !scene.shapes.includes(sphere) ||
    !scene.shapes.includes(receiver) ||
    !finiteBox(domain)
  )
    throw new RangeError('Expected an authored sphere, matte receiver and finite domain.');
  const lo = domain.map(([l], k) => Math.min(l, sphere.center[k] - sphere.radius));
  const hi = domain.map(([, h], k) => Math.max(h, sphere.center[k] + sphere.radius));
  const disjoint = ({ min, max }) => min.some((x, k) => x > hi[k] || max[k] < lo[k]);
  const extent = (c, half) => ({ min: c.map((x, k) => x - half[k]), max: c.map((x, k) => x + half[k]) });
  const vertexBounds = (vs) => ({
    min: lo.map((_, k) => Math.min(...vs.map((p) => p[k]))),
    max: hi.map((_, k) => Math.max(...vs.map((p) => p[k]))),
  });
  let shapeTests = 0,
    regionTests = 0,
    medium;
  for (const shape of scene.shapes) {
    if (shape === sphere || shape === receiver) continue;
    shapeTests++;
    const bounds =
      shape.bounds ??
      (shape.vertices
        ? vertexBounds([...shape.vertices, ...(shape.enclosureVertices ?? [])])
        : extent(shape.center, [shape.radius, shape.radius, shape.radius]));
    if (!disjoint(bounds))
      return { supported: false, reason: 'Possible intervening surface.', shape, shapeTests };
  }
  for (const region of scene.regions) {
    if (region.ball === sphere) continue;
    regionTests++;
    const bounds = region.half
      ? extent(region.center, region.half)
      : vertexBounds(region.facets.flatMap((f) => f.vertices));
    if (disjoint(bounds)) continue;
    if (
      medium ||
      region.ball ||
      region.facets ||
      !lo.every((x, k) => x >= bounds.min[k] && hi[k] <= bounds.max[k])
    )
      return {
        supported: false,
        reason: 'Exterior medium changes within the bundle.',
        region,
        shapeTests,
        regionTests,
      };
    medium = region;
  }
  return {
    supported: true,
    domain: domain.map((b) => b.slice()),
    extinction: Array.from(medium?.sigma ?? zero),
    medium,
    shapeTests,
    regionTests,
  };
}

// I(a) = int_u^1 v^(a-1)(1-v²) dv. Factor out (1-u)² before evaluating
// so narrow apparent disks do not lose significance. For positive integer a
// the remaining expression is a finite geometric sum, with no logarithms.
function diskPowerIntegrals(u, width) {
  const w2 = width * width;
  let i0;
  if (width < 0.02) {
    i0 = w2;
    let power = w2 * width;
    for (let n = 3; power > Number.EPSILON * i0; n++) {
      i0 += power / n;
      power *= width;
    }
  } else {
    i0 = -Math.log(u) - (width * (1 + u)) / 2;
  }
  const span = (width * (1 + u)) / u;
  const values = [(span * span) / 2 - i0, w2 / u, i0];
  let sum = 0,
    power = 1;
  return function integral(a) {
    while (values.length <= a + 2) {
      const j = values.length - 2;
      sum += 2 * j * power;
      power *= u;
      values.push((w2 * (sum + j * power)) / (j * (j + 2)));
    }
    return values[a + 2];
  };
}

export function affineAngularRadiance(constant, linear = [zero, zero, zero]) {
  if (!finiteVector(constant) || linear?.length !== 3 || !linear.every(finiteVector))
    throw new RangeError('Expected finite RGB constants and three angular coefficient vectors.');
  const c = Array.from(constant);
  const g = linear.map((v) => Array.from(v));
  return {
    constant: c,
    linear: g,
    evaluate(direction) {
      return c.map((v, k) => v + dot(g[k], direction));
    },
  };
}

// The convergence test bounds the pointwise error of Beer transmission.
// An unsupported optical depth/tolerance is explicit. No quadrature fallback.
export function prepareClearSphereToMatte(sphere, normal, albedo, extinction, tolerance = 1e-9, domain) {
  if (
    !finiteVector(sphere?.center) ||
    !Number.isFinite(sphere.radius) ||
    sphere.radius <= 0 ||
    !finiteVector(normal) ||
    Math.abs(Math.hypot(...normal) - 1) > 1e-12 ||
    !finiteVector(albedo) ||
    !albedo.every((v) => v >= 0 && v <= 1) ||
    !finiteVector(extinction) ||
    !extinction.every((v) => v >= 0) ||
    !(tolerance >= 1e-14 && tolerance < 1) ||
    (domain !== undefined && !finiteBox(domain))
  )
    throw new RangeError('Invalid geometry, material, extinction or transmission tolerance.');
  const center = Array.from(sphere.center),
    radius = sphere.radius;
  const n = Array.from(normal),
    rho = Array.from(albedo),
    sigma = Array.from(extinction);

  function transmissionSeries(length) {
    const depth = sigma.map((s) => s * length);
    if (!Number.isFinite(length) || Math.max(...depth) > 2) return;
    const terms = [];
    let last = [1, 1, 1];
    for (;;) {
      const next = depth.map((t, k) => (-last[k] * t) / (terms.length + 1));
      const remainder = next.map(Math.abs);
      if (Math.max(...remainder) <= tolerance) return { terms, remainder, length };
      terms.push(next);
      last = next;
    }
  }
  const bounds = domain?.map((b) => b.slice());
  let family;
  if (bounds) {
    const farthest = Math.hypot(
      ...bounds.map(([l, h], k) => Math.max(Math.abs(l - center[k]), Math.abs(h - center[k]))),
    );
    const tangent = Math.sqrt(Math.max(0, farthest - radius)) * Math.sqrt(farthest + radius);
    family = transmissionSeries(tangent);
  }
  function prepareInputs(sphereLaw, airLaw) {
    return sigma.map((_, k) => {
      const air = airLaw.constant[k],
        airGradient = Array.from(airLaw.linear[k]);
      const constant = sphereLaw.constant[k] - air;
      const gradient = sphereLaw.linear[k].map((x, j) => x - airGradient[j]);
      return {
        air,
        airGradient,
        constant,
        gradient,
        airNormal: dot(n, airGradient),
        contrastNormal: dot(n, gradient),
        contrast: Math.abs(constant) + Math.hypot(...gradient),
        peak: Math.max(
          Math.abs(air) + Math.hypot(...airGradient),
          Math.abs(sphereLaw.constant[k]) + Math.hypot(...sphereLaw.linear[k]),
        ),
      };
    });
  }
  const darkResult = () => ({ value: [0, 0, 0], truncationBound: [0, 0, 0] });

  function bindPosition(point) {
    if (!finiteVector(point)) throw new RangeError('Expected a finite receiver position.');
    if (bounds && !point.every((x, k) => x >= bounds[k][0] && x <= bounds[k][1]))
      return { supported: false, reason: 'Receiver position is outside the prepared domain.' };
    const delta = center.map((c, k) => c - point[k]);
    const D = Math.hypot(...delta);
    if (!Number.isFinite(D) || !(D > radius))
      return { supported: false, reason: 'Expected a finite exterior distance.' };
    const axis = delta.map((x) => x / D);
    const height = dot(n, delta),
      h = height / D;
    if (height <= -radius)
      return {
        supported: true,
        dark: true,
        order: 0,
        radialDifferences: 0,
        apply: darkResult,
        applyPrepared: darkResult,
        propagateResidual() {
          return [0, 0, 0];
        },
      };
    const q = radius / D,
      near = D - radius;
    const tangent = Math.sqrt(near) * Math.sqrt(D + radius);
    const mu0 = tangent / D,
      capWidth = (q * q) / (1 + mu0);
    // A floating-point authored tangency may put a tiny sliver below the
    // receiver horizon. Bound the absolute integral of its negative cosine.
    const horizonLoss = 2 * capWidth * Math.min(1, Math.max(0, radius - height) / near);
    if (horizonLoss > tolerance) return { supported: false, reason: 'Receiver horizon cuts the cap.' };
    const series = bounds ? family : transmissionSeries(tangent);
    if (!series) return { supported: false, reason: 'Optical depth exceeds this expansion.' };
    const u = near / tangent,
      width = (2 * q) / (1 + q) / (1 + u),
      m = 0.5 * mu0;
    // Mj = int_mu0^1 mu^j dmu for j=0,1,2. At finite extinction the
    // integrand contains exp(-sigma t), t the distance to the near ball hit.
    const vacuum = [capWidth, (q * q) / 2, (capWidth * (1 + mu0 + mu0 * mu0)) / 3];
    const moments = sigma.map(() => vacuum.slice());
    const order = series.terms.length,
      ratio = tangent / series.length;
    const difference = order ? diskPowerIntegrals(u, width) : undefined;
    let relativePower = 1;
    for (let d = 0; d < order; d++) {
      relativePower *= ratio;
      // v=t/tangent, mu=m(v+1/v). These are analytical power integrals
      // over the entire disk, including the tangency at its rim.
      const basis = [
        m * difference(d),
        m * m * (difference(d + 1) + difference(d - 1)),
        m ** 3 * (difference(d + 2) + 2 * difference(d) + difference(d - 2)),
      ];
      for (let k = 0; k < 3; k++) {
        const weight = relativePower * series.terms[d][k];
        for (let j = 0; j < 3; j++) moments[k][j] += weight * basis[j];
      }
    }
    const remainder = series.remainder.map((e) => e * relativePower * ratio);
    function project(constant, gradient, normalGradient, weights) {
      const axial = dot(gradient, axis);
      return (
        2 * h * (constant * weights[1] + axial * weights[2]) +
        (normalGradient - h * axial) * (weights[0] - weights[2])
      );
    }
    function applyPrepared(inputs, outgoing) {
      if (!finiteVector(outgoing)) throw new RangeError('Expected a finite outgoing direction.');
      if (dot(n, outgoing) <= 0) return darkResult();
      const value = [],
        truncationBound = [];
      for (let k = 0; k < 3; k++) {
        const law = inputs[k];
        // J + exp(-sigma t)(L-J) solves the specified homogeneous air chord.
        value.push(
          rho[k] *
            (project(law.air, law.airGradient, law.airNormal, vacuum) +
              project(law.constant, law.gradient, law.contrastNormal, moments[k])),
        );
        truncationBound.push(rho[k] * (2 * capWidth * law.contrast * remainder[k] + horizonLoss * law.peak));
      }
      return { value, truncationBound };
    }
    return {
      supported: true,
      dark: false,
      order,
      radialDifferences: order ? order + 4 : 0,
      // Positive operator bounds for arbitrary deviations from the input
      // laws. The source deviation must hold everywhere along each air chord.
      // Use the exact vacuum gain plus the horizon allowance as an upper cap.
      propagateResidual(sphereSup, airSup) {
        if (![sphereSup, airSup].every((v) => finiteVector(v) && v.every((x) => x >= 0)))
          throw new RangeError('Expected nonnegative RGB bounds on both incoming functions.');
        const full = 2 * h * vacuum[1];
        return rho.map((reflectance, k) => {
          const transmitted = 2 * h * moments[k][1];
          const error = 2 * capWidth * remainder[k] + horizonLoss;
          const gain = (estimate) => Math.max(0, Math.min(full + horizonLoss, estimate + error));
          return (
            reflectance *
            (gain(transmitted) * sphereSup[k] + (sigma[k] === 0 ? 0 : gain(full - transmitted) * airSup[k]))
          );
        });
      },
      applyPrepared,
      apply(sphereLaw, airLaw, outgoing) {
        return applyPrepared(prepareInputs(sphereLaw, airLaw), outgoing);
      },
    };
  }
  // One source binding serves the whole continuous spatial domain. A caller
  // may instead bind position first when comparing multiple incident laws.
  bindPosition.withRadiance = (sphereLaw, airLaw) => {
    const inputs = prepareInputs(sphereLaw, airLaw);
    return (point, outgoing) => {
      const cap = bindPosition(point);
      return cap.supported ? cap.applyPrepared(inputs, outgoing) : cap;
    };
  };
  return bindPosition;
}

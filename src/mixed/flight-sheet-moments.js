import { interval as I, add, mul, div, sqrt, logRatio, beerEnclosure } from '../elementary-interval.js';
import { orientedApertureAngle, orientedTriangleAngle } from './swept-aperture.js';

const axes = [0, 1, 2],
  zero = I(0),
  one = I(1);
const neg = (x) => [-x[1], -x[0]],
  sub = (a, b) => add(a, neg(b));
const plus = (a, b) => a.map((x, j) => add(x, b[j]));
const diff = (a, b) => a.map((x, j) => sub(x, b[j]));
const scale = (a, k) => a.map((x) => mul(x, k));
const dot = (a, b) => a.reduce((s, x, j) => add(s, mul(x, b[j])), zero);
const norm = (a) => sqrt(dot(a, a));
const cross = (a, b) =>
  axes.map((i) => {
    const j = (i + 1) % 3,
      k = (i + 2) % 3;
    return sub(mul(a[j], b[k]), mul(a[k], b[j]));
  });
const unit = (a) => scale(a, div(one, norm(a)));
const sign = (x) => (x[0] > 0 ? 1 : x[1] < 0 ? -1 : 0);

// The two adjacent faces share both radial edge integrals.
function edge(a, A, B, tangent, length) {
  const sum = add(A, B),
    lower = sub(sum, length);
  if (!(lower[0] > 0)) return;
  const inverse = logRatio(lower, add(sum, length), mul(I(2), length));
  const s = dot(a, tangent),
    h = cross(a, tangent);
  const distance = mul(I(0.5), add(sub(mul(add(s, length), B), mul(s, A)), mul(dot(h, h), inverse)));
  return { inverse, distance };
}

// On a plane n.r=h>0 write J(f)=integral h*f/|r|^3 dA.
// For affine t=c+g.r with g tangent, integration by parts gives
// J(t f)=c J(f)+h*(integral g.grad(f)/|r| - boundary(g.m*f/|r|)).
// m is the outward conormal. The edge primitive supplies both radial
// weights, including integral r/|r| from the difference of end radii.
function planarFlux(points, n, h, g, c) {
  points = [...new Set(points)];
  const radii = points.map(norm);
  const triangle = (j, k) => {
    const det = dot(points[0], cross(diff(points[j], points[0]), diff(points[k], points[0])));
    return orientedTriangleAngle(points[0], points[j], points[k], radii[0], radii[j], radii[k], det);
  };
  const orientation = sign(dot(n, cross(diff(points[1], points[0]), diff(points[2], points[0]))));
  if (!orientation) return;
  const mass = mul(
    I(orientation),
    points.length === 3 ? triangle(1, 2) : add(triangle(1, 2), triangle(2, 3)),
  );
  const normal = scale(n, h);
  let potential = neg(mul(h, mass)),
    first = scale(normal, mass),
    tangent = axes.map(() => zero);
  let boundary = zero,
    boundaryVector = axes.map(() => zero);
  for (let i = 0; i < points.length; i++) {
    const j = (i + 1) % points.length,
      a = points[i],
      d = diff(points[j], a),
      length = norm(d);
    if (!(length[0] > 0)) return;
    const u = scale(d, div(one, length)),
      m = scale(cross(u, n), I(orientation));
    const e = edge(a, radii[i], radii[j], u, length);
    if (!e) return;

    potential = add(potential, mul(dot(a, m), e.inverse));
    first = diff(first, scale(m, mul(h, e.inverse)));
    tangent = plus(tangent, scale(m, e.distance));
    if (!g) continue;
    const radial = plus(scale(diff(a, scale(u, dot(a, u))), e.inverse), scale(u, sub(radii[j], radii[i])));
    const b = dot(g, m);
    boundary = add(boundary, mul(b, e.inverse));
    boundaryVector = plus(boundaryVector, scale(radial, b));
  }
  const radial = plus(tangent, scale(normal, potential));
  if (!g) return { potential, radial };
  const time = sub(mul(c, mass), mul(h, boundary));
  const mixed = plus(scale(first, c), scale(diff(scale(g, potential), boundaryVector), h));
  const squared = add(mul(c, time), dot(g, mixed));
  return { time, mixed, squared, distance2: mul(h, add(mul(c, potential), dot(g, radial))) };
}

// Translate the sheet parallel to itself in displacement space. For any
// stationary density F, A(t)=integral over the translated sheet satisfies
// integral A(t)dt=A(1)-integral t A'(t)dt. Each edge transports signed
// flux through its swept parallelogram. For the first time moment the
// corresponding weights are 1/2 and t^2/2. No normal speed divisor.
function parallelMoments(center, u, v, p, w, n, height, slope) {
  const velocity = diff(w, scale(n, slope)),
    base = diff(p, center);
  const corners = [
    diff(diff(base, u), v),
    diff(plus(base, u), v),
    plus(plus(base, u), v),
    plus(diff(base, u), v),
  ];
  const end = corners.map((x) => plus(x, velocity));
  const bounds = center.map((x, j) => add(x, add(mul([-1, 1], u[j]), mul([-1, 1], v[j]))));
  return parallelSweep(corners, end, bounds, p, w, n, height, slope, sign(dot(n, cross(u, v))));
}
function parallelSweep(corners, end, bounds, p, w, n, height, slope, orientation) {
  const last =
    new Set(end).size < 3
      ? { time: zero, squared: zero, mixed: axes.map(() => zero), distance2: zero }
      : planarFlux(
          end,
          n,
          height,
          axes.map(() => zero),
          one,
        );
  if (!last) return;
  let mass = last.time,
    time = last.squared,
    first = last.mixed,
    distance2 = last.distance2;
  for (let i = 0; i < 4; i++) {
    const j = (i + 1) % 4,
      a = corners[i],
      e0 = diff(corners[j], a),
      e1 = diff(end[j], end[i]),
      velocity = diff(end[i], a);
    if (a === corners[j] && end[i] === end[j]) continue;
    const e = norm(e0)[0] >= norm(e1)[0] ? e0 : e1;
    const area = dot(n, cross(e, velocity));
    const points = [a, corners[j], end[j], end[i]];
    const direction = -orientation * sign(area);
    if (!direction) {
      // Even exact parallel edges have padded endpoints. Charge their
      // entire possible sweep using |r|>=h instead of dividing by zero.
      const size = Math.max(...[e0, e1].flatMap((d) => dot(n, cross(d, velocity)).map(Math.abs))),
        width = [-size, size];
      const error = div(width, mul(height, height));
      mass = add(mass, error);
      time = add(time, error);
      first = first.map((x) => add(x, div(width, height)));
      distance2 = add(distance2, width);
      continue;
    }
    const reciprocal = area[0] > 0 ? div(one, area) : neg(div(one, neg(area)));
    const g = scale(cross(n, e), reciprocal);
    const flux = planarFlux(points, n, height, g, neg(dot(g, a)));
    if (!flux) return;
    const s = I(direction);
    mass = sub(mass, mul(s, flux.time));
    time = sub(time, mul(s, flux.squared));
    first = diff(first, scale(flux.mixed, s));
    distance2 = sub(distance2, mul(s, flux.distance2));
  }
  time = mul(I(0.5), time);
  if (!(mass[0] > 0)) return;
  // Restore a possibly nonzero normal displacement pointwise. At height
  // ratio k, density changes between k and 1/k², and density times r²
  // changes between k and 1. This also covers uncertain parallelism.
  const endHeight = add(height, slope);
  if (!(endHeight[0] > 0)) return;
  const k = div(endHeight, height),
    inverse = div(one, mul(k, k));
  const ratio = [Math.min(1, k[0], inverse[0]), Math.max(1, k[1], inverse[1])];
  const error = mul(mass, sub(ratio, one));
  const donor = diff(plus(scale(p, mass), scale(diff(w, scale(n, slope)), time)), first).map((x, j) => {
    return add(x, mul(bounds[j], [-Math.max(-error[0], error[1]), Math.max(-error[0], error[1])]));
  });
  mass = mul(mass, ratio);
  time = mul(time, ratio);
  distance2 = mul(distance2, [Math.min(1, k[0]), Math.max(1, k[1])]);
  first = diff(plus(scale(p, mass), scale(w, time)), donor);
  const radii = corners.flatMap((x, i) => [norm(x), norm(plus(end[i], scale(n, slope)))]);
  return finish(mass, time, first, donor, distance2, height, slope, radii, norm(w));
}

// r = p + t(q-p) - y, y on a finite parallelogram. A nonzero
// normal displacement changes the product domain into a single prism.
// All moments use the same measure (n.r)/|r|^3 dA_y dt for 0<=t<=1.
export function flightSheetMoments(center, u, v, p, q) {
  const w = diff(q, p),
    base = diff(p, center);
  const axis = unit(cross(u, v)),
    side = sign(dot(axis, base));
  if (!side || sign(dot(axis, diff(q, center))) !== side) return;
  const n = scale(axis, I(side)),
    height = dot(n, base),
    slope = dot(n, w);
  const orientation = sign(slope) * side;
  if (!orientation) return parallelMoments(center, u, v, p, w, n, height, slope);
  const prism = prismMoments(u, v, p, w, base, n, height, slope, orientation);
  return conditioned(prism, () => parallelMoments(center, u, v, p, w, n, height, slope), height, slope);
}
function conditioned(prism, project, height, slope) {
  // Cancellation in the prism's time numerator is measurable in the
  // returned interval. Compare it with the physical height change.
  const width = (x) => (x.time[1] - x.time[0] + x.mass[1] - x.mass[0]) / x.mass[0];
  if (prism && width(prism) <= Math.max(-slope[0], slope[1]) / height[0]) return prism;
  const flat = project();
  return flat && (!prism || width(flat) < width(prism)) ? flat : prism;
}
function prismMoments(u, v, p, w, base, n, height, slope, orientation) {
  const jac = slope[0] > 0 ? slope : neg(slope);
  const vectors = [scale(u, I(2)), scale(v, I(2)), w];
  const lengths = vectors.map(norm),
    directions = vectors.map(unit);
  const corners = Array.from({ length: 8 }, (_, i) => {
    const r = plus(plus(base, i & 1 ? u : u.map(neg)), i & 2 ? v : v.map(neg));
    return i & 4 ? plus(r, w) : r;
  });
  const radii = corners.map(norm),
    edges = [];
  for (const j of axes) {
    const bit = 1 << j;
    const row = [];
    for (let i = 0; i < 8; i++)
      if (!(i & bit)) {
        const value = edge(corners[i], radii[i], radii[i + bit], directions[j], lengths[j]);
        if (!value) return;
        row[i] = value;
      }
    edges.push(row);
  }
  let mass = zero,
    first = axes.map(() => zero),
    distance2 = zero,
    volume = zero;
  for (const j of axes) {
    const a = (j + 1) % 3,
      b = (j + 2) % 3,
      A = 1 << a,
      B = 1 << b;
    const raw = cross(vectors[a], vectors[b]),
      normal = unit(raw);
    for (const i of [0, 1 << j]) {
      const ids = [i, i + A, i + A + B, i + B],
        r = corners[i];
      const omega = orientedApertureAngle(
        ids.map((k) => corners[k]),
        ids.map((k) => radii[k]),
        dot(r, raw),
      );
      const h = dot(normal, r);
      // div(r_parallel/|r|)=1/|r|+h²/|r|³ on a face.
      let potential = neg(mul(h, omega)),
        tangent = axes.map(() => zero);
      for (const [k, index, s] of [
        [a, i, 1],
        [b, i + A, 1],
        [a, i + B, -1],
        [b, i, -1],
      ]) {
        const outward = scale(cross(directions[k], normal), I(s));
        const e = edges[k][index];
        potential = add(potential, mul(dot(outward, corners[index]), e.inverse));
        tangent = plus(tangent, scale(outward, e.distance));
      }
      // grad_parallel |r| gives the tangential first moment of 1/|r|.
      const moment = plus(tangent, scale(normal, mul(h, potential)));
      const outward = scale(normal, I(i ? orientation : -orientation));
      const projection = dot(n, outward),
        depth = dot(outward, r);
      mass = sub(mass, mul(projection, potential));
      first = diff(first, scale(moment, projection));
      volume = add(volume, mul(depth, potential));
      distance2 = add(distance2, mul(depth, dot(n, moment)));
    }
  }
  // -grad_n(1/|r|) gives the flux. The first moment also differentiates
  // r itself. Homogeneity gives the two volume divisors 2 and 3.
  mass = div(mass, jac);
  if (!(mass[0] > 0 && Number.isFinite(mass[1]))) return;
  first = plus(first, scale(n, mul(I(0.5), volume))).map((x) => div(x, jac));
  distance2 = div(distance2, mul(I(3), jac));
  const numerator = sub(dot(n, first), mul(height, mass));
  const time = div(slope[0] > 0 ? numerator : neg(numerator), jac);
  const donor = diff(plus(scale(p, mass), scale(w, time)), first);
  return finish(mass, time, first, donor, distance2, height, slope, radii, lengths[2]);
}
function finish(mass, time, first, donor, distance2, height, slope, radii, length) {
  if (!(mass[0] > 0 && Number.isFinite(mass[1]))) return;
  if (![time, distance2, ...donor].every((x) => x.every(Number.isFinite)) || distance2[1] <= 0) return;
  const fraction = div(time, mass),
    second = div(distance2, mass);
  const near = Math.max(0, Math.min(height[0], add(height, slope)[0])),
    far = Math.max(...radii.map((x) => x[1]));
  const secant = div(add(second, mul(I(near), I(far))), add(I(near), I(far)));
  const meanDistance = [
    Math.max(near, secant[0], norm(first.map((x) => div(x, mass)))[0]),
    Math.min(far, sqrt(second)[1]),
  ];
  const travel = add(mul(length, [Math.max(0, fraction[0]), Math.min(1, fraction[1])]), meanDistance);
  const limit = add(length, I(far))[1];
  // Jensen and the endpoint secant of exp(-sigma*l) under the joint
  // flux measure retain the donor leg and observation leg together.
  function attenuated(sigma) {
    if (!sigma[1]) return mass;
    const lo = beerEnclosure(mul(sigma, travel)[1])[0];
    const a = near,
      b = limit;
    const f = beerEnclosure(Math.max(0, mul(sigma, I(a))[0]));
    const g = beerEnclosure(Math.max(0, mul(sigma, I(b))[0]));
    const t = div(sub(travel, I(a)), sub(I(b), I(a)));
    const hi = Math.min(1, f[1], add(f, mul(t, sub(g, f)))[1]);
    return mul(mass, [lo, hi]);
  }
  return { mass, time, donor, distance2, travel, attenuated };
}

// Two pairs of lateral limits at each end define an affine opening on
// one sheet. In displacement space every lateral boundary remains flat.
// Coincident limits at a physical opening or closing share one endpoint.
export function movingSheetMoments(axis, plane, start, end, p, q) {
  const transverse = axes.filter((j) => j !== axis);
  if (
    transverse.length !== 2 ||
    ![start, end].every(
      (r) => r.length === 2 && r.every(([l, h]) => Number.isFinite(l) && Number.isFinite(h) && l <= h),
    )
  )
    return;
  const w = diff(q, p),
    side = sign(sub(p[axis], plane));
  if (!side || sign(sub(q[axis], plane)) !== side) return;
  const n = axes.map((j) => I(j === axis ? side : 0)),
    height = mul(I(side), sub(p[axis], plane)),
    slope = dot(n, w);
  const bounds = axes.map((j) => {
    if (j === axis) return plane;
    const k = transverse.indexOf(j);
    return [Math.min(start[k][0], end[k][0]), Math.max(start[k][1], end[k][1])];
  });
  function limits(r, x) {
    const points = new Map();
    return [
      [0, 0],
      [1, 0],
      [1, 1],
      [0, 1],
    ].map((bits) => {
      const y = r.map((v, j) => v[bits[j]]);
      const key = y.join(',');
      if (!points.has(key))
        points.set(
          key,
          axes.map((j) => sub(x[j], j === axis ? plane : I(y[transverse.indexOf(j)]))),
        );
      return points.get(key);
    });
  }
  const a = limits(start, p),
    b = limits(end, q);
  const orientation = (axis === 1 ? -1 : 1) * side;
  const flat = () =>
    parallelSweep(a, limits(end, diff(q, scale(n, slope))), bounds, p, w, n, height, slope, orientation);
  if (!sign(slope)) return flat();
  const prism = movingVolume(a, b, p, w, n, height, slope);
  return conditioned(prism, flat, height, slope);
}

function movingVolume(a, b, p, w, n, height, slope) {
  const jac = sign(slope) > 0 ? slope : neg(slope);
  const faces = [a, b, ...a.map((x, i) => [x, a[(i + 1) % 4], b[(i + 1) % 4], b[i]])];
  const all = [...a, ...b],
    inside = scale(all.reduce(plus), I(1 / 8));
  let mass = zero,
    first = axes.map(() => zero),
    volume = zero,
    distance2 = zero;
  for (const face of faces) {
    const points = [...new Set(face)];
    if (points.length < 3) continue;
    const r = points[0],
      normal = unit(cross(diff(points[1], r), diff(points[2], r)));
    const direction = sign(dot(normal, diff(r, inside)));
    if (!direction) return;
    const outward = scale(normal, I(direction)),
      depth = dot(outward, r);
    const law = planarFlux(points, outward, depth);
    if (!law) return;
    const projection = dot(n, outward);
    mass = sub(mass, mul(projection, law.potential));
    first = diff(first, scale(law.radial, projection));
    volume = add(volume, mul(depth, law.potential));
    distance2 = add(distance2, mul(depth, dot(n, law.radial)));
  }
  mass = div(mass, jac);
  first = plus(first, scale(n, mul(I(0.5), volume))).map((x) => div(x, jac));
  distance2 = div(distance2, mul(I(3), jac));
  const numerator = sub(dot(n, first), mul(height, mass));
  const time = div(sign(slope) > 0 ? numerator : neg(numerator), jac);
  const donor = diff(plus(scale(p, mass), scale(w, time)), first);
  return finish(mass, time, first, donor, distance2, height, slope, all.map(norm), norm(w));
}

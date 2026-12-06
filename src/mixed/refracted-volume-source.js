// A finite source supplies a continuous three-dimensional first-collision
// source through one physical interface. In the material chart every
// aperture condition is affine along a straight internal flight.
import { interval as I, add, mul, div, sqrt, pi, angle, beerEnclosure } from '../elementary-interval.js';
const axes = [0, 1, 2],
  one = I(1),
  zero = I(0),
  neg = (q) => [-q[1], -q[0]],
  sub = (a, b) => add(a, neg(b));
const dot = (a, b) => a.reduce((s, v, i) => add(s, mul(v, b[i])), zero);
const zeroRGB = () => [0, 0, 0];
const minProduct = (a, b) => (a && b ? Math.max(0, mul(I(a), I(b))[0]) : 0);
const plus = (a, b) => (a && b ? Math.max(0, add(I(a), I(b))[0]) : a || b);
export function clipRayInterval(range, conditions, possible) {
  const e = possible ? 1 : 0;
  let [lo, hi] = range;
  for (const [a, b] of conditions) {
    const start = a[e],
      slope = b[e];
    if (slope > 0 && start < 0) {
      if (add(I(start), mul(I(hi), I(slope)))[1] < 0) return;
      const crossing = div(I(-start), I(slope))[1 - e];
      if (!Number.isFinite(crossing)) {
        if (!possible) return;
      } else lo = Math.max(lo, crossing);
    }
    if (slope < 0) {
      if (start <= 0) return;
      // Near-parallel planes can have a subnormal slope. Test the finite
      // chord before division, whose reciprocal could otherwise overflow.
      if (add(I(start), mul(I(hi), I(slope)))[0] < 0) {
        const crossing = div(I(start), I(-slope))[e];
        if (!Number.isFinite(crossing)) {
          if (!possible) return;
        } else hi = Math.min(hi, crossing);
      }
    }
    if (!slope && start < 0) return;
    if (hi <= lo) return;
  }
  return [lo, hi];
}
export function refractedVolumeSource(f, term, ior, albedo, sigma) {
  const cone = term.cone;
  if (!cone) return;
  const eta = I(ior),
    cos = dot(f.normal, cone.wi),
    ct = sqrt(sub(one, div(sub(one, mul(cos, cos)), mul(eta, eta))));
  if (cos[0] <= 0 || ct[0] <= 0) return;
  const inward = cone.wi.map((v, j) => sub(mul(sub(div(cos, eta), ct), f.normal[j]), div(v, eta)));
  const slopes = f.chart.dual.map((v) => div(dot(v, inward), ct));
  const rows = f.chart.dual.map((v, j) =>
    slopes[j]
      .slice()
      .reverse()
      .map((m) => v.map((q, k) => add(q, mul(I(m), f.normal[k])))),
  );
  const angular = div(mul(I(cone.omega), cos), mul(mul(I(4), pi), mul(mul(eta, eta), ct)))[0];
  const drive = term.radiance.map((v, c) => minProduct(v, minProduct(albedo[c][0], angular)));
  // An aperture is the intersection of four half spaces. Each obstacle
  // supplies a union of four separating half spaces. Their boundaries
  // are physical entry coordinates, shared by all volume readers.
  function planes(R, possible) {
    return rows.flatMap((pair, j) => {
      const [lower, upper] = possible ? [pair[1], pair[0]] : pair;
      return [
        { normal: lower, offset: I(-R[j][0]) },
        { normal: upper.map(neg), offset: I(R[j][1]) },
      ];
    });
  }
  const aperture = planes(cone.R, false),
    shadows = cone.masks.map((m) => planes(m, true));
  const onLine = (plane, x, d) => [add(dot(plane.normal, x), plane.offset), dot(plane.normal, d)];
  function admittedSpans(x, d, length) {
    if (!(length > 0)) return [];
    const clip = (faces, possible, span) =>
      clipRayInterval(
        span,
        faces.map((p) => onLine(p, x, d)),
        possible,
      );
    const inside = clip(aperture, false, [0, length]);
    if (!inside) return [];
    const cuts = shadows
      .map((m) => clip(m, true, inside))
      .filter(Boolean)
      .sort((a, b) => a[0] - b[0]);
    const spans = [];
    let begin = inside[0];
    for (const [lo, hi] of cuts) {
      if (lo > begin) spans.push([begin, lo]);
      begin = Math.max(begin, hi);
    }
    if (inside[1] > begin) spans.push([begin, inside[1]]);
    return spans;
  }
  function chord(cell, d, length) {
    const x = cell.map((v, j) => sub(v, f.chart.center[j]));
    const h0 = neg(dot(f.normal, x)),
      dh = neg(dot(f.normal, d)),
      out = zeroRGB();
    for (const [begin, end] of admittedSpans(x, d, length)) {
      const width = Math.max(0, sub(I(end), I(begin))[0]),
        mid = mul(I(0.5), add(I(begin), I(end)));
      const height = add(h0, mul(mid, dh)),
        path = add(mid, div(I(Math.max(0, height[1])), I(ct[0])));
      // Jensen on the affine SUM of the incoming and outgoing lengths.
      for (const c of axes)
        if (drive[c]) {
          const source = mul(sigma[c], I(width));
          const factor = mul(source, beerEnclosure(Math.max(0, mul(sigma[c], path)[1])))[0];
          out[c] = plus(out[c], minProduct(drive[c], factor));
        }
    }
    return out;
  }
  function point(cell) {
    const x = cell.map((v, j) => sub(v, f.chart.center[j])),
      h = neg(dot(f.normal, x));
    const ranges = rows.map((pair) => [dot(pair[0], x)[0], dot(pair[1], x)[1]]);
    if (
      h[1] < 0 ||
      ranges.some(([a, b], j) => a < cone.R[j][0] || b > cone.R[j][1]) ||
      cone.masks.some((m) => m.every(([a, b], j) => ranges[j][0] <= b && ranges[j][1] >= a))
    )
      return zeroRGB();
    return drive.map((v, c) =>
      minProduct(v, beerEnclosure(Math.max(0, div(mul(sigma[c], h), I(ct[0]))[1]))[0]),
    );
  }
  // The axial segment and its inscribed discs lie inside one connected
  // illuminated volume. Across a parallel dielectric boundary these
  // discs cover a continuous range of external angles at every depth.
  function ontoParallel(baseNormal) {
    const axis = baseNormal.map(neg);
    function projected(plane, reverse = false) {
      const n = reverse ? plane.normal.map(neg) : plane.normal;
      const c = dot(n, axis),
        t = n.map((q, k) => sub(q, mul(c, axis[k])));
      return { normal: n, offset: reverse ? neg(plane.offset) : plane.offset, side: sqrt(dot(t, t))[1] };
    }
    const walls = aperture.map((p) => projected(p)),
      obstacles = shadows.map((m) => m.map((p) => projected(p, true)));
    return function collect(cell, gap, rim, depth, transmit, air) {
      const x = cell.map((v, j) => sub(v, f.chart.center[j])),
        out = zeroRGB();
      for (const [lo, hi] of admittedSpans(x, axis, depth)) {
        const mid = mul(I(0.5), add(I(lo), I(hi))),
          ctr = x.map((v, j) => add(v, mul(mid, axis[j])));
        const clearance = (p) => add(dot(p.normal, ctr), p.offset)[0];
        const selected = [...walls];
        for (const mask of obstacles) {
          // One separating plane per obstacle suffices. It must also
          // separate the axial endpoints used below.
          let choice = mask[0];
          for (const p of mask) if (clearance(p) > clearance(choice)) choice = p;
          selected.push(choice);
        }
        let radius = rim,
          half = Math.min(sub(mid, I(lo))[0], sub(I(hi), mid)[0]);
        for (const p of selected) {
          const margin = clearance(p);
          if (margin <= 0) {
            radius = 0;
            break;
          }
          if (p.side > 0 && mul(I(radius), I(p.side))[1] > margin)
            radius = Math.min(radius, div(I(margin), I(p.side))[0]);
          const ds = dot(p.normal, axis),
            speed = Math.max(-ds[0], ds[1]);
          if (speed > 0 && mul(I(half), I(speed))[1] > margin)
            half = Math.min(half, div(I(margin), I(speed))[0]);
        }
        if (!(radius > 0 && half > 0)) continue;
        // The admissible radius dominates a tent about this midpoint.
        // D(z) <= (gap + z/eta) tan(o) for all refracted rays.
        const end = add(mid, I(half)),
          slope = div(I(radius), add(gap, div(end, eta)))[0];
        if (!(slope > 0)) continue;
        const S = I(slope),
          co = div(one, sqrt(add(one, mul(S, S))));
        const ci = sqrt(sub(one, div(sub(one, mul(co, co)), mul(eta, eta))));
        const mass = Math.max(0, sub(one, div(angle(S), S))[0]);
        if (!mass) continue;
        const travel = add(div(mid, ci), div(I(Math.max(0, neg(dot(f.normal, ctr))[1])), I(ct[0])));
        const width = mul(I(2), I(half)),
          term = mul(width, I(minProduct(transmit(co[0]), mass)));
        for (const c of axes) {
          const optical = add(mul(sigma[c], travel), div(mul(air[c], gap), co));
          const lower = mul(mul(sigma[c], term), beerEnclosure(optical[1]))[0];
          out[c] = plus(out[c], minProduct(drive[c], lower));
        }
      }
      return out;
    };
  }
  return {
    source: term.source,
    drive,
    maskCount: cone.masks.length,
    omega: cone.omega,
    chord,
    point,
    ontoParallel,
  };
}

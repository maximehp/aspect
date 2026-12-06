// Every exterior return of a homogeneous sphere stays in its incident plane.
// Store the finite donor parts which can escape a flat opaque gate as seen
// from the ball. This test bounds only light on the direct donor leg.
import { interval, add, mul, div, sqrt } from '../elementary-interval.js';
import { momentDonorOcclusion } from './moment-donor-occlusion.js';
import { apertureOrbitBounds, donorMeridianMeasure, insideAperture } from './meridian-aperture.js';
import { cross, dot, sub } from './geometry.js';

const zero = Object.freeze([0, 0, 0]);
const dark = Object.freeze({ rgb: zero, error: zero });
const neg = ([l, h]) => [-h, -l];
const diff = (a, b) => add(a, neg(b));
const distance = (a, b) => diff(interval(a), interval(b));

export function prepareSphereDonorSupport(ball, domain, up, shapes, illuminated) {
  const C = ball.center;
  const axes = [0, 1, 2].filter((k) => k !== up);
  if (
    !domain?.every(([l, h]) => Number.isFinite(l) && Number.isFinite(h) && l <= h) ||
    axes.length !== 2 ||
    domain[up][0] !== domain[up][1]
  )
    return;
  const sign = C[up] >= domain[up][0] ? 1 : -1;
  const work = { inspectedFaces: 0, gates: 0, edgeProofs: 0, roots: 0 };
  const gates = [];
  // Require a real separating plane. In particular, the slightly intersecting
  // contact lid in Limestone cannot justify the shortcut by itself.
  for (const s of shapes) {
    work.inspectedFaces++;
    if (s.m?.kind !== 'diffuse' || s.vertices?.length !== 4) continue;
    const q = s.vertices,
      h = q[0][up];
    if (!(sign * domain[up][0] < sign * h && sign * h < sign * C[up]) || !q.every((v) => v[up] === h))
      continue;
    const ranges = axes.map((k) => [Math.min(...q.map((v) => v[k])), Math.max(...q.map((v) => v[k]))]);
    // Check that the oriented boundary follows all four sides.
    if (
      ranges.some(([l, h]) => !(l < h)) ||
      !q.every((v, i) => {
        const next = q[(i + 1) % 4];
        return (
          axes.every((k, j) => ranges[j].includes(v[k])) && axes.filter((k) => v[k] !== next[k]).length === 1
        );
      }) ||
      new Set(q.map((v) => JSON.stringify(v))).size !== 4
    )
      continue;
    gates.push({ h, ranges });
  }
  const supply = illuminated?.();
  function surviving(impact, axialReach, work) {
    let cuts;
    const r = interval(impact);
    for (const { h, ranges } of gates) {
      const D = distance(sign * C[up], sign * h);
      if (!(axialReach < D[0])) continue;
      const H = distance(sign * h, sign * domain[up][0]);
      const edges = [];
      work.gates++;
      for (const [i, k] of axes.entries()) {
        for (const side of [0, 1]) {
          work.edgeProofs++;
          const x = ranges[i][side],
            b = side ? distance(x, C[k]) : distance(C[k], x);
          if (!(b[0] > r[1])) continue;
          // Signed distance of C from the plane through a donor point and
          // this edge is (Hb+Ds)/sqrt(H²+s²). Its exterior threshold for
          // every possible impact <= r is rationalized here.
          const bb = diff(mul(b, b), mul(r, r));
          const radical = sqrt(add(bb, mul(D, D)));
          work.roots++;
          const margin = div(mul(H, bb), add(mul(b, D), mul(r, radical)));
          const edge = add(interval(x), side ? margin : neg(margin));
          const boundary = side ? edge[0] : edge[1];
          if (Number.isFinite(boundary)) edges.push({ k, side, boundary });
        }
      }
      if (edges.length === 4) {
        work.gateAccepted = true;
        cuts = edges;
        break;
      }
    }
    const parts = [];
    let inside = domain.map((pair) => pair.slice());
    for (const { k, side, boundary } of cuts ?? []) {
      const piece = inside.map((pair) => pair.slice());
      if (side) {
        piece[k][0] = Math.max(piece[k][0], boundary);
        inside[k][1] = Math.min(inside[k][1], boundary);
      } else {
        piece[k][1] = Math.min(piece[k][1], boundary);
        inside[k][0] = Math.max(inside[k][0], boundary);
      }
      if (piece[k][0] <= piece[k][1]) parts.push(piece);
      if (inside[k][1] < inside[k][0]) break;
    }
    if (!cuts) parts.push(inside);
    return supply
      ? parts.flatMap((p) =>
          supply.parts
            .map((v) => p.map(([l, h], i) => [Math.max(l, v[i][0]), Math.min(h, v[i][1])]))
            .filter((v) => v.every(([l, h]) => l <= h)),
        )
      : parts;
  }
  const visible = surviving(ball.radius, ball.radius, work);
  const momentExcludes = momentDonorOcclusion(C, ball.radius, up, axes, domain, gates, visible);
  const further = (p, d, w) => momentExcludes?.(p, d, w) === true;
  function aperture(position, chart, axis, side) {
    const geometry = { gates: 0, edgeProofs: 0, roots: 0 };
    const orbit = apertureOrbitBounds(ball, position, chart, up, geometry);
    const parts = orbit ? surviving(orbit.impact, orbit.axialReach, geometry) : visible;
    const empty =
      [0, 1, 2].includes(axis) &&
      (side === undefined || side === 1 || side === -1) &&
      orbit?.excludesParts(parts, geometry);
    const fast = empty && orbit.membership();
    const result = fast
      ? { projectedMass: [0, 0], excludedClosedDomain: true, work: { meridianSectors: 0, edgeIntegrals: 0 } }
      : donorMeridianMeasure(C, parts, position, chart, axis, side);
    if (!result) return;
    const excludes = fast || (result.excludedClosedDomain && insideAperture(position.slice(), chart));
    geometry.membershipPlanes = excludes ? 4 : 0;
    geometry.membershipScalarBytes = excludes ? 8 * (4 * 3 * 2 + 3) : 0;
    const observer = position.slice();
    return {
      ...result,
      orbit: orbit && { impact: orbit.impact, bottom: orbit.bottom, insidePupil: orbit.insidePupil },
      geometry,
      parts: parts.length,
      excludes: excludes || undefined,
      // Tagged direct donor radiance, for the outgoing direction to position.
      // Its integral and all of its internal returns vanish independently of
      // the donor's incident spectrum. Additional air and room terms are separate.
      projectedRadiance: excludes ? dark : undefined,
      read: excludes
        ? (point, w = {}) =>
            onSphere(point) && dot(sub(point, C), sub(observer, point)) >= 0 && excludes(point, w)
              ? dark
              : undefined
        : undefined,
    };
  }
  const cells = visible.map((p) => ({
    mid: p.map(([l, h], i) => l / 2 + h / 2 - C[i]),
    half: p.map(([l, h]) => h / 2 - l / 2),
  }));
  const scale = 1 + Math.max(...C.map(Math.abs), ...domain.flat().map(Math.abs));
  const centerSize = 1 + Math.max(...C.map(Math.abs));
  const pad = 512 * Number.EPSILON * scale;
  const guard = pad * (2 * centerSize + ball.radius + 1);
  function onSphere(point) {
    return point?.length === 3 && Math.abs(Math.hypot(...sub(point, C)) - ball.radius) <= 1e-9;
  }
  function excludes(point, wo, counters) {
    if (!cells.length) return true;
    const a = point[0] - C[0],
      b = point[1] - C[1],
      c = point[2] - C[2];
    const x = b * wo[2] - c * wo[1],
      y = c * wo[0] - a * wo[2],
      z = a * wo[1] - b * wo[0];
    const ax = Math.abs(x),
      ay = Math.abs(y),
      az = Math.abs(z);
    for (const { mid, half } of cells) {
      counters.donorPlaneTests = (counters.donorPlaneTests ?? 0) + 1;
      if (
        !(Math.abs(x * mid[0] + y * mid[1] + z * mid[2]) > ax * half[0] + ay * half[1] + az * half[2] + guard)
      )
        return further(point, wo, counters);
    }
    return true;
  }
  // Any unit normal within tilt of axis has a great circle contained in
  // |axis·p| <= sin(tilt)|p|. Use the support function of each surviving
  // donor box. This excludes first arrivals only, including every winding.
  function excludesFamily(axis, sine, counters) {
    for (const { mid, half } of cells) {
      counters.donorFamilyBoxTests = (counters.donorFamilyBoxTests ?? 0) + 1;
      const nearest = Math.abs(dot(axis, mid)) - half.reduce((s, x, k) => s + x * Math.abs(axis[k]), 0);
      const farthest = Math.hypot(...mid.map((x, k) => Math.abs(x) + half[k]));
      if (!(nearest > sine * farthest + guard + 2e-6)) return false;
    }
    return true;
  }
  function from(position) {
    const v = sub(position, C);
    const tolerance =
      pad * (centerSize + Math.max(...position.map(Math.abs))) * (centerSize + ball.radius + 1);
    const edgeTolerance = pad * (centerSize + Math.max(...position.map(Math.abs))) * scale;
    const stats = { vertexSides: 0, endpointPairs: 0, fullCones: 0 };
    const polygons = visible.map((box) =>
      [0, 1, 2, 3].map((i) => box.map(([l, h], k) => (k === up ? l : i & (1 << axes.indexOf(k)) ? h : l))),
    );
    const planes = [];
    for (const poly of polygons) {
      const qs = poly.map((p) => sub(p, C));
      const form = qs.map((q) => cross(v, q));
      // Signs certified on a convex projected polygon identify the two
      // extreme meridians. A singular projection retains all corners.
      let lo, hi;
      for (const [i, n] of form.entries()) {
        let left = true,
          right = true;
        for (const [j, q] of qs.entries())
          if (j !== i) {
            stats.vertexSides++;
            const s = dot(n, q);
            left &&= s > edgeTolerance;
            right &&= s < -edgeTolerance;
          }
        if (left) lo = n;
        if (right) hi = n;
      }
      if (lo && hi) {
        planes.push([lo, hi]);
        stats.endpointPairs++;
      } else {
        planes.push(form);
        stats.fullCones++;
      }
    }
    function excludesFrom(point, wo, w) {
      const x = point[0] - C[0],
        y = point[1] - C[1],
        z = point[2] - C[2];
      for (const group of planes) {
        let positive = true,
          negative = true;
        for (const n of group) {
          w.donorBoundaryForms = (w.donorBoundaryForms ?? 0) + 1;
          const d = x * n[0] + y * n[1] + z * n[2];
          positive &&= d > tolerance;
          negative &&= d < -tolerance;
          if (!positive && !negative) return further(point, wo, w);
        }
      }
      return true;
    }
    return { excludes: excludesFrom, stats };
  }
  return {
    excludes,
    excludesFamily,
    read(point, outward, w = {}) {
      if (
        !onSphere(point) ||
        outward?.length !== 3 ||
        !(Math.abs(Math.hypot(...outward) - 1) <= 1e-10) ||
        !(dot(sub(point, C), outward) >= 0)
      )
        return;
      return excludes(point, outward, w) ? dark : undefined;
    },
    from,
    aperture,
    stats: {
      ...work,
      source: supply?.stats,
      parts: cells.length,
      gateAccepted: !!work.gateAccepted,
      numericBoxBytes: 48 * cells.length,
    },
  };
}

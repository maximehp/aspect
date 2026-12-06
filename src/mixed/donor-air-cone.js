// A blocker shadows Z from some point Y of the donor when
// Z = B + lambda (B-Y), lambda >= 0. Eliminate that one scalar in the
// six coordinate inequalities; all remaining predicates are affine in Z.
import { interval as I, add, mul, div, sqrt, pi } from '../elementary-interval.js';
import { intersectRayHalfspaces, possibleFlightOrigins } from './convex-flight-clearance.js';
import { openIntervals } from './illuminated-diffuse-transfer.js';
import { airFlightPrimitive } from './air-flight-primitive.js';
const axes = [0, 1, 2],
  zero = I(0),
  one = I(1),
  neg = (q) => [-q[1], -q[0]],
  sub = (a, b) => add(a, neg(b));
const sq = (q) => {
  const d = [Math.max(0, q[0], -q[1]), Math.max(-q[0], q[1])];
  return mul(d, d);
};
const dot = (a, b) => a.reduce((v, q, j) => add(v, mul(q, b[j])), zero),
  norm = (a) => a.reduce((v, q) => add(v, sq(q)), zero);
const cross = (a, b) =>
  axes.map((j) => sub(mul(a[(j + 1) % 3], b[(j + 2) % 3]), mul(a[(j + 2) % 3], b[(j + 1) % 3])));
const blank = () => [0, 0, 0],
  plus = (x, y) => (x && y ? Math.max(0, add(I(x), I(y))[0]) : x || y);
export function donorShadow(donor, b) {
  const lower = [],
    upper = [],
    planes = [];
  for (const j of axes)
    for (const sign of [1, -1]) {
      const x = b[j][sign === 1 ? 0 : 1],
        y = donor[j][sign === 1 ? 1 : 0];
      const order = sign * (x - y),
        a = mul(I(sign), sub(I(x), I(y)));
      // a*lambda <= sign*(Z_j-x).
      const normal = axes.map((i) => I(i === j ? sign : 0)),
        offset = I(-sign * x);
      if (order === 0) planes.push({ normal, offset });
      else if (order > 0) {
        upper.push({ a, normal, offset });
        planes.push({ normal, offset });
      } else lower.push({ a, normal, offset });
    }
  for (const A of lower)
    for (const B of upper) {
      const normal = A.normal.map((n, j) => sub(mul(B.a, n), mul(A.a, B.normal[j])));
      const offset = sub(mul(B.a, A.offset), mul(A.a, B.offset));
      planes.push({ normal, offset });
    }
  return planes;
}
function rectangle(s, box) {
  const width = box.map((q, j) => (j === s.k ? zero : sub(I(q[1]), I(q[0]))));
  const varAxis = width.map((q) => div(sq(q), I(12)));
  return {
    centre: box.map((q, j) => (j === s.k ? s.plane : mul(I(0.5), add(I(q[0]), I(q[1]))))),
    area: mul(width[s.uv[0]], width[s.uv[1]]),
    varAxis,
    V: varAxis.reduce(add, zero),
  };
}
export function donorAirCone(donors, blocks, shell, inner, sigma) {
  const sources = donors.map((s) => {
    const obstacles = blocks.filter((b) => {
      if (b.receiver === s.id || mul(I(s.sign), sub(b[s.k], s.plane))[1] <= 0) return false;
      const j = b.planeAxis;
      if (
        j !== undefined &&
        (b.onPlane?.(shell[j][0]) || b.onPlane?.(shell[j][1]) || (j === s.k && b.onPlane?.(s.planeQ)))
      )
        return false;
      return true;
    });
    return { ...s, ...rectangle(s, s.box), shadows: obstacles.map((b) => donorShadow(s.box, b)) };
  });
  function chord(P, d, interval) {
    const result = blank();
    if (!interval) return result;
    for (const s of sources) {
      const h0 = mul(I(s.sign), sub(P[s.k], s.plane)),
        slope = mul(I(s.sign), d[s.k]);
      const span = intersectRayHalfspaces(interval, [[h0, slope]], false);
      if (!span) continue;
      const holes = s.shadows
        .map((planes) =>
          intersectRayHalfspaces(
            span,
            planes.map((p) => [add(dot(p.normal, P), p.offset), dot(p.normal, d)]),
            true,
          ),
        )
        .filter(Boolean);
      const open = openIntervals(...span, holes);
      if (!open.length) continue;
      const delta = P.map((q, j) => sub(q, s.centre[j])),
        shift = neg(dot(delta, d)),
        k2 = add(norm(cross(delta, d)), s.V);
      for (const [l, h] of open) {
        const q = airFlightPrimitive(l, h, shift, k2, one, h0, slope, zero, one);
        if (!q) continue;
        for (const c of axes)
          if (s.light[c] > 0) result[c] = plus(result[c], mul(mul(s.area, I(s.light[c])), I(q(sigma[c])))[0]);
      }
    }
    return result;
  }
  function collect(P, target, n, T, radius, glassRadius, obstacles) {
    const result = blank();
    for (const s of sources) {
      if (s.uv.some((j) => P[j][0] < inner[j][0] || P[j][1] > inner[j][1])) continue;
      const H = mul(I(s.sign), sub(P[s.k], s.plane));
      if (H[0] <= 0) continue;
      const cuts = obstacles
        .filter((b) => b.receiver !== s.id)
        .map((b) => possibleFlightOrigins(s.box, target, b, s.uv))
        .filter(Boolean);
      const [x, z] = s.uv,
        edges = [...new Set([...s.box[x], ...cuts.flatMap((q) => q[0])])].sort((a, b) => a - b);
      for (let i = 1; i < edges.length; i++) {
        const lo = edges[i - 1],
          hi = edges[i];
        const holes = cuts.filter(([b]) => b[0] < hi && b[1] > lo).map(([, v]) => v);
        for (const line of openIntervals(...s.box[z], holes)) {
          const box = s.box.map((q, j) => (j === x ? [lo, hi] : j === z ? line : q));
          const { centre, area, V, varAxis } = rectangle(s, box);
          if (V[0] <= 0 || area[0] <= 0) continue;
          const delta = P.map((q, j) => sub(q, centre[j])),
            r2 = norm(delta);
          const extent = box.map((v, j) => sub(P[j], v));
          const nearest = sqrt(norm(extent))[0];
          if (glassRadius && nearest <= glassRadius[1]) continue;
          const exposure = mul(I(s.sign), sub(I(inner[s.k][s.sign > 0 ? 0 : 1]), s.plane));
          const far = mul(I(s.sign), sub(I(inner[s.k][s.sign > 0 ? 1 : 0]), s.plane));
          const l = Math.max(0, div(exposure, H)[1]),
            h = Math.min(1, div(far, H)[0], glassRadius ? sub(one, div(glassRadius, I(nearest)))[0] : 1);
          if (h <= l) continue;
          let shift = zero,
            terminal;
          if (radius) terminal = mul(pi, sq(I(radius)));
          else {
            const facing = neg(dot(n, extent));
            if (facing[0] <= 0) continue;
            const bh = neg(dot(n, delta));
            if (bh[0] <= 0) continue;
            const displacement = n.map((v, j) => div(mul(v, varAxis[j]), bh));
            shift = dot(delta, displacement);
            terminal = div(mul(bh, I(T(Math.min(1, div(I(facing[0]), sqrt(norm(extent)))[0])))), pi);
          }
          const G = sub(add(r2, V), mul(I(2), shift));
          if (G[0] <= 0) continue;
          const tc = div(sub(V, shift), G),
            k2 = sub(div(mul(I(2), V), G), sq(tc)),
            D = sqrt(G);
          const primitive = airFlightPrimitive(l, h, tc, k2, G, zero, one, D, neg(D));
          if (!primitive) continue;
          const weight = div(mul(terminal, mul(sq(area), sq(H))), radius ? G : mul(G, D));
          for (const c of axes)
            if (s.light[c] > 0)
              result[c] = plus(result[c], mul(weight, mul(I(s.light[c]), I(primitive(sigma[c]))))[0]);
        }
      }
    }
    return result;
  }
  return {
    chord,
    collect,
    donors: sources.length,
    predicates: sources.reduce((v, s) => v + s.shadows.reduce((n, a) => n + a.length, 0), 0),
  };
}

// The cone that extends a convex source through a convex opening is
// {(1+s)a - s*q : a in aperture, q in source, s>=0}. Common supporting
// planes touch an edge of one face and a vertex of the other. Translation
// preserves the edge direction. Each vertex-side test is affine in time.
import { at, cross, dot, sub, scale } from './geometry.js';
export function movingApertureSupport(floor, gate, lamp, axis, travel) {
  if (
    !floor?.vertices ||
    !gate?.vertices ||
    !lamp?.vertices ||
    axis?.length !== 3 ||
    !axis.every(Number.isFinite) ||
    travel?.length !== 2 ||
    !travel.every(Number.isFinite) ||
    travel[1] < travel[0]
  )
    return;
  const start = performance.now(),
    base = travel[0],
    end = travel[1] - base;
  const gates = gate.vertices,
    sources = lamp.vertices.map((q) => at(q, axis, base)),
    N = floor.n;
  const gh = gates.map((a) => dot(sub(a, floor.center), N)),
    sign = Math.sign(gh[0]);
  const gH = gh.map((v) => sign * v),
    qH = sources.flatMap((q) => [q, at(q, axis, end)].map((p) => sign * dot(sub(p, floor.center), N)));
  const gap = Math.min(...qH) - Math.max(...gH);
  if (!(Math.min(...gH) > 0 && gap > 1e-8)) return;
  const maxS = Math.max(...gH) / gap;
  const scaleG =
    1 +
    Math.max(
      ...[...floor.vertices, ...gates, ...sources, ...sources.map((q) => at(q, axis, end))]
        .flat()
        .map(Math.abs),
    );
  const eps = 1024 * Number.EPSILON * scaleG ** 3;
  const faces = [];
  let vertexTests = 0,
    candidates = 0;
  function put(edge, origin, point, sourceEdge) {
    const normal = cross(edge, sub(point, origin));
    const rate = cross(edge, scale(axis, sourceEdge ? -1 : 1));
    // Use the stationary aperture point as plane origin in both families.
    const anchor = sourceEdge ? point : origin;
    for (const orientation of [1, -1]) {
      candidates++;
      const n = scale(normal, orientation),
        dn = scale(rate, orientation);
      let l = 0,
        h = end;
      function restrict(a, b) {
        vertexTests++;
        // Keep a plane active only while all aperture vertices are on
        // one side and all source vertices are on the other, up to eps.
        const d = b - a;
        if (a < -eps && b < -eps) {
          h = -1;
          return;
        }
        if (d > 0 && a < -eps) l = Math.max(l, (end * (-eps - a)) / d);
        else if (d < 0 && b < -eps) h = Math.min(h, (end * (-eps - a)) / d);
      }
      const nh = at(n, dn, end);
      for (const a of gates) restrict(dot(n, sub(a, anchor)), dot(nh, sub(a, anchor)));
      for (const q of sources) restrict(-dot(n, sub(q, anchor)), -dot(nh, sub(at(q, axis, end), anchor)));
      if (h >= l && Math.max(Math.hypot(...n), Math.hypot(...nh)) > 1e-12)
        faces.push({ n, dn, anchor, l, h });
    }
  }
  for (const [i, a] of gates.entries())
    for (const q of sources) put(sub(gates[(i + 1) % gates.length], a), a, q, false);
  for (const [i, q] of sources.entries())
    for (const a of gates) put(sub(sources[(i + 1) % sources.length], q), q, a, true);
  function bind(t, inside) {
    if (!(t >= base && t <= travel[1])) return;
    const s = t - base,
      active = faces
        .filter((f) => s >= f.l && s <= f.h)
        .map((f) => {
          const n = at(f.n, f.dn, s);
          return { n, h: dot(n, f.anchor) };
        });
    const black = { rgb: [0, 0, 0], error: [0, 0, 0], area: 0 };
    const zero = Object.freeze({
      ...black,
      rgb: Object.freeze(black.rgb),
      error: Object.freeze(black.error),
    });
    function excluded(p, work) {
      for (const face of active) {
        if (work) work.supportPlanes = (work.supportPlanes ?? 0) + 1;
        if (dot(face.n, p) - face.h < -4 * eps * (1 + 2 * maxS)) return true;
      }
      return false;
    }
    return {
      planes: active.length,
      halfspaces: active.map(({ n, h }) => ({ n, c: -h + 4 * eps * (1 + 2 * maxS) })),
      excluded,
      read(p, wo, work) {
        if (
          p?.length !== 3 ||
          !p.every(Number.isFinite) ||
          wo?.length !== 3 ||
          !wo.every(Number.isFinite) ||
          Math.abs(dot(N, sub(p, floor.center))) > 1e-10 ||
          floor.sides.some((n, i) => dot(n, sub(p, floor.vertices[i])) < 0)
        )
          return;
        if (sign * dot(N, wo) <= 0 || excluded(p, work)) return zero;
        return inside?.(p, wo, work);
      },
    };
  }
  return {
    bind,
    stats: {
      candidates,
      vertexTests,
      retained: faces.length,
      scalarCount: faces.length * 11,
      ms: performance.now() - start,
    },
  };
}

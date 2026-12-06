// A ray from a homogeneous ball to a planar carrier is specified by its
// direction and its moment about the ball centre. Each polygon edge, including
// the ordering of an intervening sheet, is a linear inequality in this pair.
import { cross, dot, sub, unit, scale, at } from './geometry.js';
import { bindSphereCap } from './sphere-carrier-measure.js';
const length = (v) => Math.hypot(...v);
const plus = (v, w) => v.map((x, k) => x + w[k]);
const err = 2e-10;
function faceEdge(center, normal, facePoint, inward, edgePoint) {
  const height = dot(normal, sub(center, facePoint)),
    offset = dot(inward, sub(center, edgePoint));
  return { d: sub(scale(inward, height), scale(normal, offset)), m: cross(normal, inward) };
}
const reverse = (e) => ({ d: scale(e.d, -1), m: scale(e.m, -1) });
function extent(shape) {
  if (shape.vertices)
    return shape.center.map((_, k) => [
      Math.min(...shape.vertices.map((p) => p[k])),
      Math.max(...shape.vertices.map((p) => p[k])),
    ]);
  return shape.center.map((v, k) => [
    shape.bounds?.min[k] ?? v - shape.radius,
    shape.bounds?.max[k] ?? v + shape.radius,
  ]);
}
function support(s, n, p) {
  if (s.vertices) {
    const a = s.vertices.map((v) => dot(n, sub(v, p)));
    return [Math.min(...a), Math.max(...a)];
  }
  const e = extent(s);
  return [0, 1].map((j) => n.reduce((z, x, k) => z + x * (e[k][x >= 0 ? j : 1 - j] - p[k]), 0));
}
// The ball may overlap a coplanar contact by machine roundoff. Only extend
// the top-plane ownership test behind the exit when a complete prism encloses
// every such origin and the extended intersection stays inside the top.
function enclosedContact(g, lid, C, R, up, domain, work) {
  const top = lid.center[up],
    bottomBall = C[up] - R;
  if (!domain || bottomBall <= domain[up][1] + err) return false;
  const reach = Math.hypot(
    ...domain.map(([l, h], k) => Math.max(Math.abs(l - C[k]), Math.abs(h - C[k])) + R),
  );
  const margin = ((top - bottomBall + err) * reach) / (bottomBall - domain[up][1] - err);
  if (!lid.sides.every((n, i) => dot(n, sub(C, lid.vertices[i])) > R + margin + err)) return false;
  const faces = g.shapes.filter((f) => f.vertices && f !== lid);
  function contains(f, p, height) {
    return f.vertices.some((v) => {
      work.coverVertices++;
      return v.every((t, i) => t === (i === up ? height : p[i]));
    });
  }
  for (const base of faces) {
    work.coverFaces++;
    const low = base.center[up];
    if (
      Math.abs(base.n[up]) !== 1 ||
      low >= bottomBall - err ||
      low <= domain[up][1] ||
      base.vertices.length !== lid.vertices.length ||
      !lid.vertices.every((p) => contains(base, p, low))
    )
      continue;
    if (
      lid.vertices.every((p, i) => {
        const q = lid.vertices[(i + 1) % lid.vertices.length];
        return faces.some((f) => {
          work.coverFaces++;
          return (
            f.vertices.length === 4 &&
            f.n[up] === 0 &&
            contains(f, p, top) &&
            contains(f, q, top) &&
            contains(f, p, low) &&
            contains(f, q, low)
          );
        });
      })
    )
      return true;
  }
  return false;
}
// A segment starting inside a convex vertical prism cannot leave and enter
// it again. If it hits any contained face below this lid, the segment crossed
// the lid first. This only reduces visibility of the straight donor operand.
function removeCoveredSheets(sheets, C, R, up, floorY, work, g, domain) {
  const removed = new Set();
  for (const entry of sheets) {
    const lid = entry.shape;
    if (Math.abs(lid.n[up]) !== 1 || lid.center[up] <= floorY || removed.has(lid)) continue;
    work.coverCandidates++;
    if (
      !lid.sides.every((n, i) => {
        work.coverTests++;
        return n[up] === 0 && dot(n, sub(C, lid.vertices[i])) > R + err;
      })
    )
      continue;
    if (C[up] - R < lid.center[up] + err) {
      if (entry.n[up] !== 1 || !enclosedContact(g, lid, C, R, up, domain, work)) continue;
      // The subsequent signed depth test is unconditional on this domain.
      entry.extended = true;
      entry.height = 2 * R + 1;
      work.closedContacts++;
    }
    for (const { shape } of sheets) {
      if (shape === lid || removed.has(shape)) continue;
      if (
        shape.vertices.every((p) => {
          work.coverTests++;
          if (p[up] > lid.center[up]) return false;
          return lid.sides.every((n, j) => {
            work.coverTests++;
            // Exactly aligned edges permit a closed coordinate comparison
            // even when the two authored faces share vertices.
            const a = n.findIndex((v) => Math.abs(v) === 1);
            if (a >= 0 && n.every((v, i) => i === a || v === 0))
              return n[a] * (p[a] - lid.vertices[j][a]) >= 0;
            return dot(n, sub(p, lid.vertices[j])) > err;
          });
        })
      )
        removed.add(shape);
    }
  }
  work.coveredFaces = removed.size;
  return sheets.filter(({ shape }) => !removed.has(shape));
}
export function prepareSphereCarrier(g, ball, incident) {
  if (
    !incident ||
    !ball?.radius ||
    ball.m.kind !== 'dielectric' ||
    !(ball.m.ior > 1) ||
    !ball.region ||
    ball.region.scattering.some((v) => v !== 0)
  )
    return;
  const start = performance.now(),
    { floor, bands, up, air, sigma } = incident,
    C = ball.center,
    R = ball.radius;
  const N = C.map((_, k) => Number(k === up)),
    plane = floor.center,
    H = dot(N, sub(C, plane));
  if (H <= R || !air.every((a) => C.every((x, k) => Math.abs(x - a.center[k]) + R <= a.half[k] + 1e-13)))
    return;
  const all = (incident.direct?.box ?? extent(floor)).map(([l, h], k) => [
    Math.min(l, C[k] - R),
    Math.max(h, C[k] + R),
  ]);
  const candidates = [],
    coverWork = {
      coverTests: 0,
      coverCandidates: 0,
      coveredFaces: 0,
      coverVertices: 0,
      coverFaces: 0,
      closedContacts: 0,
    },
    blockers = [],
    contacts = [];
  const upperPlane = { d: scale(N, -1), m: [0, 0, 0] };
  for (const shape of g.shapes) {
    if (shape === ball || shape === floor) continue;
    const e = extent(shape);
    if (e.some(([l, h], k) => h < all[k][0] - err || l > all[k][1] + err)) continue;
    if (!shape.vertices) return;
    const dist = dot(shape.n, sub(C, shape.center));
    // Each retained face must be outside the open interior. An authored
    // tangent contact has a small excluded collar in the lower integral.
    if (Math.abs(dist) < R + err && !e.some(([l, h], k) => h < C[k] - R - err || l > C[k] + R + err)) {
      const link = ball.contacts?.find((x) => x.other === shape);
      if (!link || Math.abs(dist) < R - err) return;
      contacts.push({ point: link.point, collar: Math.sqrt(8 * R * err) + 1e-6 });
    }
    const domain = incident.direct?.box;
    const fs = domain
      ? [0, 1].map((j) =>
          shape.n.reduce((z, n, k) => z + n * (domain[k][n >= 0 ? j : 1 - j] - shape.center[k]), 0),
        )
      : support(floor, shape.n, shape.center);
    if ((dist > R + err && fs[0] >= err) || (dist < -R - err && fs[1] <= -err)) continue;
    for (const sign of [-1, 1]) {
      if (sign * dist + R < -err || (sign > 0 ? fs[0] : -fs[1]) > err) continue;
      const n = scale(shape.n, sign);
      candidates.push({ shape, n, height: sign * dist });
    }
  }
  const retained = incident.direct
    ? removeCoveredSheets(candidates, C, R, up, plane[up], coverWork, g, incident.direct.box)
    : candidates;
  for (const { shape, n, height, extended } of retained) {
    const beyond = reverse(faceEdge(C, N, plane, n, shape.center));
    blockers.push({
      shape,
      n,
      height,
      extended,
      edges: [beyond, ...shape.sides.map((u, j) => faceEdge(C, n, shape.center, u, shape.vertices[j]))],
    });
  }
  const direct = incident.direct;
  // Pull back the four support inequalities of the incoming function's
  // declared domain. They are independent of any sampled light value.
  const directEdges = [];
  if (direct)
    for (let k = 0; k < 3; k++)
      if (k !== up)
        for (const side of [0, 1]) {
          const u = C.map((_, j) => Number(j === k) * (side ? -1 : 1)),
            p = plane.slice();
          p[k] = direct.box[k][side];
          directEdges.push(faceEdge(C, N, plane, u, p));
        }
  const pieces = direct
    ? [direct.unitRange.map((value) => [{ edges: directEdges, value, thin: false }])]
    : bands.map((b) =>
        b.map((list) =>
          list.map(({ vertices, value }) => {
            const center = vertices.reduce(plus, [0, 0, 0]).map((v) => v / vertices.length);
            const edges = [];
            for (const [j, p] of vertices.entries()) {
              const step = sub(vertices[(j + 1) % vertices.length], p);
              if (length(step) < 1e-14) continue;
              let e = unit(cross(N, step));
              if (dot(e, sub(center, p)) < 0) e = scale(e, -1);
              edges.push(faceEdge(C, N, plane, e, p));
            }
            // A numerically thin support cannot give a positive lower guarantee.
            const thin =
              edges.length < 3 ||
              vertices.some((p, j) => length(sub(p, vertices[(j + 1) % vertices.length])) < 1e-12);
            return { edges, value, thin };
          }),
        ),
      );
  const data = { ball, floor, C, R, H, N, upperPlane, contacts, blockers, pieces, sigma, g, up, incident };
  const count =
    pieces.flat(2).reduce((a, p) => a + p.edges.length, 0) + blockers.reduce((a, b) => a + b.edges.length, 0);
  function incoming(point, d, t, spectrum, readSurface, work = {}) {
    if (
      !(t >= incident.travel[0] && t <= incident.travel[1]) ||
      !spectrum?.every((x) => Number.isFinite(x) && x >= 0) ||
      spectrum.length !== 3 ||
      Math.abs(length(d) - 1) > 1e-9 ||
      Math.abs(length(sub(point, C)) - R) > 1e-8 ||
      dot(d, sub(point, C)) < -err
    )
      return;
    const den = -dot(d, N),
      zero = [0, 0, 0];
    if (den <= 0) return { interval: [zero, zero], miss: true };
    const dist = dot(N, sub(point, plane)) / den,
      p = at(point, d, dist);
    // The exact plane hit also serves the material callback for onward light.
    const margins = floor.sides.map((n, k) => dot(n, sub(p, floor.vertices[k])));
    if (margins.some((v) => v < -err)) return { interval: [zero, zero], miss: true };
    if (direct) {
      p[up] = plane[up];
      if (p.some((v, k) => v < direct.box[k][0] || v > direct.box[k][1]))
        return { interval: [zero, zero], outsideDomain: true };
    }
    const m = cross(sub(point, C), d);
    const val = (e) => {
      work.predicates = (work.predicates ?? 0) + 1;
      return dot(e.d, d) + dot(e.m, m);
    };
    let ambiguous = margins.some((v) => v <= err);
    for (const b of blockers) {
      const h = b.height + dot(b.n, sub(point, C));
      if (h < -err) continue;
      const v = b.edges.map(val);
      if (v.some((x) => x < -err)) continue;
      if (h > err && v.every((x) => x > err)) return { interval: [zero, zero], blocked: true };
      ambiguous = true;
    }
    if (direct) {
      p[up] = plane[up];
      const field = direct.read(p, scale(d, -1), t, spectrum, work);
      if (!field) return;
      const T = sigma.map((s) => Math.exp(-s * dist));
      return {
        point: p,
        interval: [0, 1].map((side) =>
          field.rgb.map((v, k) =>
            side ? T[k] * (v + field.error[k]) : ambiguous ? 0 : T[k] * Math.max(0, v - field.error[k]),
          ),
        ),
      };
    }
    const interval = pieces[0].map(() => [0, 0, 0]),
      T = sigma.map((s) => Math.exp(-s * dist));
    for (const band of pieces)
      for (const [side, list] of band.entries()) {
        if (!side && ambiguous) continue;
        const found = list.filter(
          (f) => (side || !f.thin) && f.edges.every((e) => (side ? val(e) >= -err : val(e) > err)),
        );
        if (found.length)
          for (let k = 0; k < 3; k++)
            interval[side][k] +=
              spectrum[k] * T[k] * (side ? Math.max : Math.min)(...found.map((x) => x.value[k]));
      }
    const side = Number(dot(floor.n, d) > 0);
    const material = !ambiguous && readSurface?.(floor, p, side, scale(d, -1));
    return { point: p, interval, ambiguous, material: material && material.map((v, k) => v * T[k]) };
  }
  return {
    incoming,
    lineGeometry: direct ? { C, R, N, H, contacts, blockers, upperPlane, directEdges } : undefined,
    support: direct ? [upperPlane, ...directEdges] : undefined,
    bindReceiver: (...args) => bindSphereCap(data, ...args),
    stats: {
      ...coverWork,
      edges: count,
      numericEdgeBytes: 48 * count,
      blockerSides: blockers.length,
      contacts: contacts.length,
      ms: performance.now() - start,
    },
  };
}

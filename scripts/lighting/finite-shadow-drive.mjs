// Half spaces of a fully occluded finite pencil. This is an inner
// certificate only. Partial pencils still use the complete material law.
import { cross, dot, sub } from '../../src/mixed/geometry.js';
import { enclosedPoint } from '../../src/mixed/glazed-enclosures.js';
import { gatePencil } from './exterior-aperture-change.mjs';

function obstacle(s) {
  if (s.le || !['diffuse', 'glossy'].includes(s.m.kind)) return;
  if (s.vertices && s.sides) return { v: s.vertices, flat: true };
  if (
    !s.fillet ||
    !s.axes.every((a, i) => s.axes.every((b, j) => Math.abs(dot(a, b) - Number(i === j)) < 1e-13))
  )
    return;
  // All eight corners are strictly inside core + radius ball.
  const h = s.halfSize.map((x) => x - s.fillet * 0.44);
  const v = Array.from({ length: 8 }, (_, i) =>
    s.center.map((c, k) => c + s.axes.reduce((t, a, j) => t + a[k] * h[j] * ((i >> j) & 1 ? 1 : -1), 0)),
  );
  return { v, h, axes: s.axes };
}

function umbra(body, light) {
  const poly = obstacle(body);
  if (!poly) return;
  const { v } = poly,
    planes = [];
  const size = 1 + Math.max(...v.flat().map(Math.abs), ...light.vertices.flat().map(Math.abs));
  // n.x >= h points into the occluded domain. All bounds have a
  // strict inward offset, including on coplanar faces and silhouettes.
  function plane(n, p, interior) {
    const length = Math.hypot(...n);
    if (!(length > 1e-12)) return false;
    const sign = Math.sign(dot(n, sub(interior, p)));
    if (!sign) return false;
    const axis = n.map((x) => (x * sign) / length);
    planes.push([...axis, dot(axis, p) + 2e-8 + 1e-9 * size]);
    return true;
  }
  for (const q of light.vertices) {
    const beyond = body.center.map((x, k) => 2 * x - q[k]);
    const edge = (a, b) => plane(cross(sub(a, q), sub(b, q)), q, body.center);
    if (poly.flat) {
      if (Math.abs(dot(body.n, sub(q, body.center))) < 1e-7) return;
      if (!plane(body.n, v[0], beyond)) return;
      for (let j = 0; j < v.length; j++) if (!edge(v[j], v[(j + 1) % v.length])) return;
    } else {
      const face = poly.axes.map((a, k) => {
        const z = dot(a, sub(q, body.center));
        return z > poly.h[k] ? 1 : z < -poly.h[k] ? -1 : 0;
      });
      if (!poly.axes.some((a, k) => Math.abs(dot(a, sub(q, body.center))) > poly.h[k] + 1e-7)) return;
      for (let k = 0; k < 3; k++)
        if (face[k]) {
          const a = poly.axes[k];
          if (!plane(a, v[face[k] > 0 ? 1 << k : 0], body.center)) return;
        }
      for (let i = 0; i < 8; i++)
        for (let k = 0; k < 3; k++) {
          if (i & (1 << k)) continue;
          const j = (k + 1) % 3,
            l = (k + 2) % 3;
          const front = (t) => face[t] === ((i >> t) & 1 ? 1 : -1);
          if (front(j) !== front(l) && !edge(v[i], v[i + (1 << k)])) return;
        }
    }
  }
  return { body, planes };
}

// For fixed q the shadow of a convex B is q + t(B-q), t >= 1,
// a convex set. For fixed p the same statement holds with p and q
// exchanged. Thus the finite corner tests cover both continuous hulls.
export function shadowDomain(field, id) {
  const lamp = field.g.shapes[id];
  if (
    !lamp?.le ||
    !lamp.vertices ||
    field.paths.some((p) => p.mirror && (!p.sealedReflection || p.sealedReflection !== p.back))
  )
    return;
  const direct = field.paths.filter((p) => !p.pane && !p.mirror);
  if (!direct.length || direct.some((p) => !p.enclosures?.length || p.enclosureBlockers !== p.blockers))
    return;
  const gates = field.g.panes.map((g) => gatePencil(g, lamp));
  if (!gates.length || gates.some((m) => !m)) return;
  // Only common opaque blockers of all one-pane paths. A sheet can
  // affect the stationary sky as well as emitting on its own aperture.
  const through = field.paths.filter((p) => p.pane && !p.mirror);
  const shadows = field.g.shapes
    .filter((s) => through.every((p) => p.blockers.includes(s)))
    .map((s) => umbra(s, lamp))
    .filter(Boolean);
  const enclosure = direct.map((p) => p.enclosures);
  const stats = { queries: 0, gateMiss: 0, blocked: 0, planeTests: 0, boxes: 0 };
  function excludes(body, side, lo, hi = lo) {
    stats.queries++;
    const n = body.n?.map((x) => (side ? -x : x));
    if (
      !enclosure.every((options) =>
        options.some((b) => enclosedPoint(b, lo, n, body) && enclosedPoint(b, hi, n, body)),
      )
    )
      return false;
    if (gates.every((m) => (lo === hi ? m(lo) : m.box(lo, hi)))) {
      stats.gateMiss++;
      return true;
    }
    for (const { body: occluder, planes } of shadows) {
      if (body.index === occluder.index) continue;
      stats.boxes++;
      if (
        planes.every(([x, y, z, h]) => {
          stats.planeTests++;
          return (
            x * (x >= 0 ? lo[0] : hi[0]) + y * (y >= 0 ? lo[1] : hi[1]) + z * (z >= 0 ? lo[2] : hi[2]) > h
          );
        })
      ) {
        stats.blocked++;
        return true;
      }
    }
    return false;
  }
  return { excludes, stats, planes: shadows.reduce((n, s) => n + s.planes.length, 0) };
}

// Every registered nonanalytic escape from an analytically supplied
// surface must first reach a delta interface. An opaque intervening
// surface excludes all later choices, including roulette outcomes.
export function preparedEscapeExclusions(base) {
  const start = performance.now(),
    g = base.g,
    byInterface = [];
  for (const s of g.shapes.filter((s) => ['thinGlass', 'mirror', 'dielectric'].includes(s.m.kind))) {
    const vertices =
      s.vertices ??
      (s.radius &&
        Array.from({ length: 8 }, (_, i) => s.center.map((x, k) => x + ((i >> k) & 1 ? 1 : -1) * s.radius)));
    if (!vertices) return;
    const shadows = g.shapes.map((b) => umbra(b, { vertices })).filter(Boolean);
    byInterface.push({ vertices, shadows });
  }
  const excluded = new Uint8Array(base.rows.length);
  let rows = 0,
    interfaceTests = 0,
    planeTests = 0;
  for (const [i, r] of base.rows.entries()) {
    if (!r.s && !r.r?.knownDirect) continue;
    if (r.s?.contacts?.length) continue;
    const p = r.p;
    if (
      byInterface.every(({ vertices, shadows }) => {
        interfaceTests++;
        if (r.n && vertices.every((q) => dot(r.n, sub(q, p)) < -1e-7)) return true;
        return shadows.some(
          ({ body, planes }) =>
            body.index !== r.s?.index &&
            planes.every(([x, y, z, h]) => {
              planeTests++;
              return x * p[0] + y * p[1] + z * p[2] > h;
            }),
        );
      })
    ) {
      excluded[i] = 1;
      rows++;
    }
  }
  return {
    excluded,
    stats: { ms: performance.now() - start, rows, interfaceTests, planeTests, bytes: excluded.byteLength },
  };
}

// Outside a closed glazed shell an incident straight leg can enter its air
// only through the pane, or terminate on a wall. A missing terminal key
// can denote a skipped direction. It cannot supply light from either path
// when all first interfaces and all local receivers have been excluded.
export function emptyExteriorDrives(archive) {
  const base = archive.nominal.basis,
    escape = preparedEscapeExclusions(base);
  if (!escape) return;
  const start = performance.now(),
    fields = archive.nominal.paths.filter((p) => !p.mirror && !p.pane);
  const boxes = fields.flatMap((path) =>
    path.enclosureBlockers === path.blockers ? (path.enclosures ?? []) : [],
  );
  const known = base.g.regions.filter((r) => r.knownDirect),
    rows = [];
  for (const [i, r] of base.rows.entries()) {
    if (!escape.excluded[i] || archive.covered[i] || !r.s) continue;
    if (
      !known.every((reg) =>
        boxes.some(
          (b) =>
            r.p.some((v, k) => v < b.lo[k] - 1e-6 || v > b.hi[k] + 1e-6) &&
            reg.center.every((v, k) => v - reg.half[k] >= b.lo[k] && v + reg.half[k] <= b.hi[k]),
        ),
      )
    )
      continue;
    if (archive.equations[i].indices.some((id) => base.rows[id].s || base.rows[id].r?.knownDirect)) continue;
    rows.push(i);
  }
  return { rows, stats: { ...escape.stats, empty: rows.length, absoluteMs: performance.now() - start } };
}

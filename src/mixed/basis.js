// Nonnegative material-space trial functions. Common face corners carry common
// coefficients within a side. The two sides have independent optical equations.
import { add, at, cross, dot, firstHit, scale, sub, unit } from './geometry.js';
import { volumeCells, sidesAt } from './volume-cells.js';
import { apertures, apertureValue } from './aperture.js';
import { roundedRows, roundedWeights, roundedNormal } from './rounded-field.js';
import { ltcProfile } from './gloss.js';
import { uvOf, uvPoint } from './sheet-coordinates.js';
import { cavityMouths, sheetOpening, tracePosition } from './contact-charts.js';
export { uvOf, uvPoint } from './sheet-coordinates.js';
const clamp = (x) => Math.min(1, Math.max(0, x));
// A full, uncut emitter gives one geometric reflected footprint. A blind can
// split that footprint into several lobes. Keep its registered response until
// the shape of the visible portions can drive a corresponding refinement.
function clearGlossBeams(g) {
  const beams = [];
  const opticalGeometry = { ...g, regions: [] };
  const reflectors = g.shapes.filter((f) => f.m.kind === 'glossy');
  if (!reflectors.length) return beams;
  for (const path of apertures(g).filter((path) => !path.mirror))
    for (const reflector of reflectors) {
      const lamp = g.shapes[path.owner],
        delta = sub(lamp.center, reflector.center);
      const normal = scale(reflector.n, Math.sign(dot(delta, reflector.n)));
      const drive = (p) => apertureValue(opticalGeometry, [p], reflector.center, normal, reflector.index);
      const free = drive({ ...path, blockers: [] }),
        visible = drive(path);
      if (!free.some((x) => x > 0) || visible.some((x, k) => Math.abs(x - free[k]) > 1e-10 * free[k]))
        continue;
      const virtual = at(lamp.center, reflector.n, -2 * dot(delta, reflector.n));
      const hit = firstHit(g, reflector.center, unit(sub(reflector.center, virtual)), reflector.index);
      if (hit) beams.push({ reflector, virtual, hit });
    }
  return beams;
}
function knots(s, axis, g, side, beams) {
  const k = [0, 0.25, 0.5, 0.75, 1];
  function insert(x, tol = 0.0015) {
    if (x > 0.0001 && x < 0.9999 && k.every((v) => Math.abs(x - v) > tol)) k.push(x);
  }
  function project(point, dir) {
    const den = dot(dir, s.n);
    if (Math.abs(den) < 1e-9) return null;
    const t = dot(sub(s.center, point), s.n) / den;
    return t > 0 ? { uv: uvOf(s, at(point, dir, t)), t } : null;
  }
  const extent = Math.hypot(...sub(s.vertices[axis ? 3 : 1], s.vertices[0]));
  for (const { reflector, virtual, hit } of beams) {
    if (hit.shape !== s || hit.side !== side) continue;
    const mid = uvOf(s, hit.point)[axis];
    const edges = reflector.vertices
      .map((v) => project(v, unit(sub(v, virtual)))?.uv[axis])
      .filter(Number.isFinite);
    const blur = (2 * hit.t * reflector.m.roughness) / extent;
    if (!edges.length || blur >= 0.25) continue;
    const width = Math.max(blur, ...edges.map((v) => Math.abs(v - mid)));
    for (const x of [-2, -1.25, -0.75, -0.35, 0, 0.35, 0.75, 1.25, 2]) insert(mid + width * x);
  }
  for (const region of g.regions.filter((r) => r.ball || r.facets))
    for (const lamp of g.lamps) {
      const dir = unit(sub(region.center, lamp.center)),
        center = project(region.center, dir);
      const radius = region.ball?.radius ?? Math.hypot(...region.half);
      if (
        !center ||
        center.t > 3.2 * radius ||
        center.uv.some((x) => x < -0.1 || x > 1.1) ||
        (dot(s.n, dir) < 0 ? 0 : 1) !== side
      )
        continue;
      const blockers = { shapes: g.shapes.filter((f) => f.region !== region) };
      const landing = firstHit(blockers, region.center, dir);
      if (landing && landing.shape !== s && landing.t < center.t - 0.005) continue;
      if (region.ball) {
        for (const r of [
          -1.2, -0.8, -0.57, -0.45, -0.36, -0.28, -0.21, -0.14, -0.07, 0, 0.07, 0.14, 0.21, 0.28, 0.36, 0.45,
          0.57, 0.8, 1.2,
        ])
          insert(center.uv[axis] + (r * radius) / extent);
      } else {
        const projected = region.facets
          .flatMap((f) => f.vertices)
          .map((v) => project(v, unit(sub(v, lamp.center)))?.uv[axis])
          .filter(Number.isFinite);
        if (!projected.length) continue;
        const lo = Math.min(...projected),
          hi = Math.max(...projected),
          span = hi - lo;
        // Register both boundaries of the finite-source penumbra. The two
        // interfaces can project to very different footprints on a near receiver.
        const vertices = [...new Set(region.facets.flatMap((f) => f.vertices))];
        for (const v of vertices) {
          const cone = lamp.vertices
            .map((l) => project(v, unit(sub(v, l)))?.uv[axis])
            .filter(Number.isFinite);
          if (!cone.length) continue;
          const left = Math.min(...cone),
            right = Math.max(...cone);
          for (const x of [left, (left + right) * 0.5, right]) insert(x, 0.00035);
          const g = Math.abs(dot(s.n, sub(v, s.center))) / extent;
          if (g < 0.01) for (const t of [-3, -1, 1, 3]) insert((left + right) * 0.5 + t * g, 0.0002);
        }
        for (let j = -1; j <= 10; j++) insert(lo + (span * j) / 9);
        // Angular support of a shuttered source can be much smaller than the specimen.
        const beam = project(lamp.center, lamp.n);
        if (beam && Math.abs(beam.uv[axis] - center.uv[axis]) < span) {
          const sourceRadius = Math.sqrt(
            lamp.vertices.reduce((v, p) => v + dot(sub(p, lamp.center), sub(p, lamp.center)), 0) / 4,
          );
          for (let j = -4; j <= 4; j++) insert(beam.uv[axis] + (j * 0.5 * sourceRadius) / extent);
        }
      }
    }
  for (const f of g.shapes) {
    if (
      f === s ||
      !f.vertices ||
      Math.abs(dot(s.n, f.n)) < 0.99999 ||
      f.m.kind !== 'diffuse' ||
      s.m.kind !== 'diffuse'
    )
      continue;
    const signed = dot(s.n, sub(f.center, s.center)),
      gap = Math.abs(signed);
    const small = Math.min(
      extent,
      Math.hypot(...sub(f.vertices[1], f.vertices[0])),
      Math.hypot(...sub(f.vertices[3], f.vertices[0])),
    );
    if (gap < 1e-8 || gap > 0.035 * small || (signed > 0 ? 0 : 1) !== side) continue;
    const uv = f.vertices.map((p) => uvOf(s, p));
    if ([0, 1].some((k) => Math.max(...uv.map((x) => x[k])) <= 0 || Math.min(...uv.map((x) => x[k])) >= 1))
      continue;
    const lo = Math.max(0, Math.min(...uv.map((x) => x[axis]))),
      hi = Math.min(1, Math.max(...uv.map((x) => x[axis])));
    for (const u of [lo, hi])
      for (const g of [-64, -32, -16, -8, -4, -2, -1, 0, 1, 2, 4, 8, 16, 32, 64])
        insert(u + (g * gap) / extent, 0.0001);
    insert((lo + hi) * 0.5);
  }
  return k.sort((a, b) => a - b);
}
function interval(knots, x) {
  let i = 0;
  while (i + 2 < knots.length && knots[i + 1] < x) i++;
  return [i, clamp((x - knots[i]) / (knots[i + 1] - knots[i]))];
}
export function surfaceWeights(s, side, p, wo, visit) {
  if (!s.bas) return;
  if (s.fillet) {
    if (!side) roundedWeights(s, p, roundedNormal(s, p), visit);
    return;
  }
  const ku = s.ku[side],
    kv = s.kv[side];
  const uv = uvOf(s, p),
    [x, u] = interval(ku, uv[0]),
    [y, v] = interval(kv, uv[1]);
  const nu = ku.length,
    offset = (x + nu * y) * s.nd + s.base[side];
  const dir = [];
  if (s.nd === 1) dir.push([0, 1]);
  else {
    // Barycentric coordinates in one octant of the outgoing hemisphere.
    const a = dot(wo, s.u),
      b = dot(wo, s.v),
      c = Math.abs(dot(wo, s.n)),
      t = Math.abs(a) + Math.abs(b) + c;
    dir.push([0, c / t], [a >= 0 ? 1 : 2, Math.abs(a) / t], [b >= 0 ? 3 : 4, Math.abs(b) / t]);
  }
  for (const [id, d] of dir)
    for (const [j, f] of [
      [0, (1 - u) * (1 - v)],
      [1, u * (1 - v)],
      [nu, (1 - u) * v],
      [nu + 1, u * v],
    ]) {
      if (f * d > 0) visit(id + offset + j * s.nd, f * d);
    }
}
const cubeFaces = [
  [3, 2, 1, 0],
  [4, 5, 6, 7],
  [0, 1, 5, 4],
  [1, 2, 6, 5],
  [2, 3, 7, 6],
  [3, 0, 4, 7],
];
function volumeBasis(r, rows, g) {
  let polygons;
  if (r.facets) polygons = r.facets.map((s) => s.vertices);
  else {
    const corners = [
      [-1, -1, -1],
      [1, -1, -1],
      [1, 1, -1],
      [-1, 1, -1],
      [-1, -1, 1],
      [1, -1, 1],
      [1, 1, 1],
      [-1, 1, 1],
    ].map((q) => q.map((v, k) => r.center[k] + v * r.half[k]));
    polygons = cubeFaces.map((f) => f.map((i) => corners[i]));
  }
  const { cells, sheets } = volumeCells(polygons, r, g),
    points = new Map(),
    tetra = [];
  const vertexKey = (p) => p.map((v) => Math.round(1e10 * v)).join(',');
  function node(p, interior) {
    const key = vertexKey(p) + '/' + sidesAt(p, interior, sheets);
    if (!points.has(key)) {
      points.set(key, rows.length);
      rows.push({ p: at(p, sub(interior, p), 0.0001), r });
    }
    return points.get(key);
  }
  let mesh = [];
  for (const cell of cells) {
    const all = cell.flat(),
      center = scale(all.reduce(add), 1 / all.length);
    for (const poly of cell) {
      const centroid = scale(poly.reduce(add), 1 / poly.length);
      for (let j = 0; j < poly.length; j++) {
        const vertices = [center, centroid, poly[j], poly[(j + 1) % poly.length]];
        const [a, b, c] = vertices.slice(1).map((p) => sub(p, center));
        if (Math.abs(dot(a, cross(b, c))) > 1e-14) mesh.push(vertices);
      }
    }
  }
  const verts = new Map();
  function vertexId(p) {
    const key = vertexKey(p);
    if (!verts.has(key)) verts.set(key, verts.size);
    return verts.get(key);
  }
  // The error of affine direct supply predicts the penumbra and finite-source
  // gradients needing additional volume elements. Positions remain material
  // coordinates when the camera moves.
  const direct = new Map(),
    paths = apertures(g).filter((path) => !path.mirror);
  function drive(p) {
    const key = p.join(',');
    if (!direct.has(key))
      direct.set(key, apertureValue(g, paths, p, null, -1, null, r).reduce((sum, v) => sum + v, 0) / 3);
    return direct.get(key);
  }
  const cellScores = new WeakMap();
  function choice(cell) {
    if (cellScores.has(cell)) return cellScores.get(cell);
    const center = scale(cell.reduce(add), 0.25),
      local = (p) => drive(at(p, sub(center, p), 0.00005));
    const light = cell.map(local),
      D = drive(center);
    const defect = Math.abs(D - light.reduce((a, b) => a + b, 0) * 0.25);
    const V = Math.abs(dot(sub(cell[1], cell[0]), cross(sub(cell[2], cell[0]), sub(cell[3], cell[0]))));
    let best;
    for (let i = 0; i < 3; i++)
      for (let j = i + 1; j < 4; j++) {
        const a = cell[i],
          b = cell[j],
          ia = vertexId(a),
          ib = vertexId(b),
          mid = scale(add(a, b), 0.5),
          delta = sub(a, b);
        const M = local(mid),
          avg = 0.5 * (light[i] + light[j]);
        // Include a finite measure of the affected volume, so tiny contact
        // slivers cannot consume the entire spatial basis.
        const error = defect + Math.abs(M - avg);
        const score =
          V ** 0.32 * dot(delta, delta) ** 0.45 * (0.006 + error / (0.08 + Math.sqrt(avg + M + D)));
        if (!best || score > best.score) best = { mid, score, ia, ib };
      }
    cellScores.set(cell, best);
    return best;
  }
  const target = Math.min(
    3000,
    Math.ceil((r.facets ? 550 : 1450) + 145 * Math.max(...r.sigma) * Math.hypot(...r.half)),
  );
  while (mesh.length < target) {
    let best;
    for (const cell of mesh) {
      const edge = choice(cell);
      if (!best || edge.score > best.score) best = edge;
    }
    mesh = mesh.flatMap((cell) => {
      const i = cell.findIndex((p) => vertexId(p) === best.ia),
        j = cell.findIndex((p) => vertexId(p) === best.ib);
      if (i < 0 || j < 0) return [cell];
      const a = cell.slice(),
        b = cell.slice();
      a[i] = b[j] = best.mid;
      return [a, b];
    });
  }
  for (const vertices of mesh) {
    const origin = vertices[0],
      [a, b, c] = vertices.slice(1).map((p) => sub(p, origin)),
      det = dot(a, cross(b, c));
    const slopes = [cross(b, c), cross(c, a), cross(a, b)].map((v) => scale(v, 1 / det));
    slopes.unshift(scale(slopes.reduce(add), -1));
    const low = [0, 1, 2].map((k) => Math.min(...vertices.map((p) => p[k]))),
      high = [0, 1, 2].map((k) => Math.max(...vertices.map((p) => p[k])));
    tetra.push({
      center: origin,
      slopes,
      slopeScale: slopes.map(v => Math.max(Math.abs(v[0]), Math.abs(v[1]), Math.abs(v[2]))),
      indices: vertices.map((p) => node(p, scale(vertices.reduce(add), 0.25))),
      low,
      high,
    });
  }
  const nodes = [];
  function hierarchy(elements) {
    const low = [0, 1, 2].map((k) => Math.min(...elements.map((t) => t.low[k]))),
      high = [0, 1, 2].map((k) => Math.max(...elements.map((t) => t.high[k])));
    const n = { low, high, tet: null };
    nodes.push(n);
    if (elements.length === 1) n.tet = elements[0];
    else {
      const ext = sub(high, low),
        axis = ext.indexOf(Math.max(...ext));
      elements.sort((a, b) => a.low[axis] + a.high[axis] - b.low[axis] - b.high[axis]);
      const mid = elements.length >> 1;
      hierarchy(elements.slice(0, mid));
      hierarchy(elements.slice(mid));
    }
    n.end = nodes.length;
  }
  hierarchy(tetra.slice());
  r.tree = nodes;
  r.tetra = tetra;
  if (!r.facets && !r.ball) {
    r.knownDirect = true;
    const incident = new Map();
    const layout = g.retainVolumeSupply ? {points: [], indices: new Uint32Array(10 * tetra.length)} : null;
    if (layout) r.supplyLayout = layout;
    let slot = 0;
    const evaluate = (point, inside) => {
      const p = at(point, sub(inside, point), 1e-5);
      const k = vertexKey(point) + '/' + sidesAt(point, inside, sheets);
      if (!incident.has(k)) {
        const value = apertureValue(g, paths, p, null, -1);
        incident.set(k, {value, index: incident.size});
        layout?.points.push(p);
      }
      const sample = incident.get(k);
      if (layout) layout.indices[slot++] = sample.index;
      return sample.value;
    };
    for (let i = 0; i < tetra.length; i++) {
      const tet = tetra[i],
        verts = mesh[i],
        inside = scale(verts.reduce(add), 0.25);
      tet.direct = verts.map((v) => evaluate(v, inside));
      tet.curve = [];
      for (let j = 0; j < 3; j++)
        for (let k = j + 1; k < 4; k++) {
          const mid = evaluate(scale(add(verts[j], verts[k]), 0.5), inside);
          // Limit the Bernstein edge coefficient to nonnegative radiance.
          const avg = scale(add(tet.direct[j], tet.direct[k]), 0.5);
          tet.curve.push(mid.map((v, c) => 2 * (Math.max(0, 2 * v - avg[c]) - avg[c])));
        }
    }
  }
}
export function buildBasis(g, tables, { splitContacts = false } = {}) {
  const rows = [],
    beams = clearGlossBeams(g);
  const mouths = splitContacts ? cavityMouths(g) : [];
  let legacyCount = 0;
  for (const s of g.shapes) {
    if (s.m.kind !== 'diffuse' && s.m.kind !== 'glossy') continue;
    s.rho = s.m.color ?? s.m.reflectance;
    if (!s.rho.some((x) => x > 0)) continue;
    if (s.fillet) {
      const start = rows.length;
      roundedRows(s, rows);
      for (let i = start; i < rows.length; i++) rows[i].seedIndex = legacyCount++;

      continue;
    }
    if (s.vertices.length !== 4) throw Error('Expected a convex quadrilateral scattering face');
    s.ku = [0, 1].map((side) => knots(s, 0, g, side, beams));
    s.kv = [0, 1].map((side) => knots(s, 1, g, side, beams));
    const legacyU = s.ku.slice(),
      legacyV = s.kv.slice();
    const traces = sheetOpening(s, g, mouths);
    s.base = [];
    s.bas = true;
    s.nd = s.m.kind === 'glossy' ? 5 : 1;
    if (s.nd > 1) s.profile = ltcProfile(s.m.roughness, tables);
    for (let side = 0; side < 2; side++) {
      s.base.push(rows.length);
      const n = scale(s.n, side ? -1 : 1);
      const directions = [n, ...[s.u, scale(s.u, -1), s.v, scale(s.v, -1)].map((t) => unit(at(t, n, 0.05)))];
      const ku = s.ku[side],
        kv = s.kv[side],
        cuts = traces[side],
        seedAt = new Map();
      const oldU = legacyU[side],
        oldV = legacyV[side];
      for (const [j, v] of kv.entries())
        for (const [i, u] of ku.entries()) {
          const p = cuts.length
            ? uvPoint(s, tracePosition(ku, i, v, cuts, 0), tracePosition(kv, j, u, cuts, 1))
            : uvPoint(s, 0.00005 + 0.9999 * u, 0.00005 + 0.9999 * v);
          const x = oldU.indexOf(u),
            y = oldV.indexOf(v);
          // Coincident traces outside a finite barrier share a registration.
          // Existing coordinates keep their sequence across a basis refinement.
          const key = p.join(',');
          const base = x >= 0 && y >= 0 ? legacyCount + (x + y * oldU.length) * s.nd : -rows.length - s.nd;
          if (!seedAt.has(key)) seedAt.set(key, base);
          for (let d = 0; d < s.nd; d++)
            rows.push({ s, n, wo: directions[d], p, side, seedIndex: seedAt.get(key) + d });
        }
      legacyCount += oldU.length * oldV.length * s.nd;
    }
  }
  const volumeStart = rows.length;
  for (const r of g.regions) if (r.scattering.some((x) => x > 0)) volumeBasis(r, rows, g);
  for (let i = volumeStart; i < rows.length; i++) rows[i].seedIndex = legacyCount++;
  return rows;
}
// λ along each chord is affine. Its exponential integral gives the exact source
// of that tetrahedron for the represented field, including arbitrarily short chords.
export function volumeChord(r, p, d, a, b, visit, source = true, supplyWeight) {
  const known = [0, 0, 0];
  if (!r.tetra) return known;
  const offset = [0, 0, 0, 0], gradient = [0, 0, 0, 0];
  for (let j = 0; j < r.tree.length; ) {
    const node = r.tree[j];
    let aabbLo = a,
      aabbHi = b;
    for (let k = 0; k < 3; k++) {
      if (Math.abs(d[k]) < 1e-13) {
        if (p[k] < node.low[k] - 1e-12 || p[k] > node.high[k] + 1e-12) {
          aabbHi = aabbLo;
          break;
        }
      } else {
        const t0 = (node.low[k] - p[k]) / d[k],
          t1 = (node.high[k] - p[k]) / d[k];
        aabbLo = Math.max(aabbLo, Math.min(t0, t1));
        aabbHi = Math.min(aabbHi, Math.max(t0, t1));
        if (aabbHi <= aabbLo) break;
      }
    }
    if (aabbHi <= aabbLo) {
      j = node.end;
      continue;
    }
    j++;
    const tet = node.tet;
    if (!tet) continue;
    let lo = a,
      hi = b;
    const q = sub(p, tet.center);
    for (let i = 0; i < 4; i++) {
      const normal = tet.slopes[i];
      const z = dot(q, normal) + (i === 0 ? 1 : 0), s = dot(normal, d);
      offset[i] = z;
      gradient[i] = s;
      const scale = tet.slopeScale?.[i] ?? Math.max(Math.abs(normal[0]), Math.abs(normal[1]), Math.abs(normal[2]));
      if (Math.abs(s) < 1e-13 * scale) {
        // Symbolic displacement toward positive x, then y, then z. Adjacent
        // tetrahedra have opposite normals, so a coplanar chord is counted once.
        const sign = normal.find((v) => Math.abs(v) > 1e-10 * scale);
        const tol = 2e-13 * scale;
        if (z < -tol || (Math.abs(z) <= tol && sign < 0)) {
          hi = lo;
          break;
        }
        continue;
      }
      if (s > 0) lo = Math.max(lo, -z / s);
      else hi = Math.min(hi, -z / s);
      if (hi <= lo) break;
    }
    if (hi <= lo) continue;
    const length = hi - lo;
    for (let channel = 0; channel < 3; channel++) {
      const k = r.sigma[channel];
      if (!k || !r.albedo[channel]) continue;
      const x = k * length,
        absorb = -Math.expm1(-x),
        t = Math.exp(-x);
      const first = x < 0.001 ? x * (0.5 + x * (-1 / 3 + x / 8)) : absorb / x - t;
      const weight = Math.exp(-k * (lo - a)) * r.albedo[channel];
      for (let i = 0; i < 4; i++) {
        const f = weight * (absorb * (offset[i] + gradient[i] * lo) + first * length * gradient[i]);
        if (f > 0) {
          if (visit) visit(tet.indices[i], channel, f);
          if (source && tet.direct) {
            known[channel] += f * tet.direct[i][channel];
            supplyWeight?.(tet, i, channel, f);
          }
        }
      }
      if (source && tet.curve) {
        const second = x < 0.02 ? x * (1 / 3 + x * (-0.25 + x * 0.1)) : (2 * first) / x - t;
        let index = 0;
        for (let i = 0; i < 3; i++)
          for (let j = i + 1; j < 4; j++) {
            const u = offset[i] + gradient[i] * lo,
              v = offset[j] + gradient[j] * lo;
            const m = gradient[i] * length,
              n = gradient[j] * length;
            const moment = absorb * u * v + first * (u * n + v * m) + second * m * n;
            known[channel] += weight * tet.curve[index][channel] * moment;
            supplyWeight?.(tet, 4 + index, channel, weight * moment);
            index++;
          }
      }
    }
  }
  return known;
}
export function volumeValue(field, r, p) {
  if (!r?.tetra) return null;
  for (const t of r.tetra) {
    const w = t.slopes.map((v, i) => dot(v, sub(p, t.center)) + (i === 0 ? 1 : 0));
    if (w.some((v) => v < -1e-8)) continue;
    const value = [0, 1, 2].map((k) =>
      w.reduce((v, f, i) => v + f * (field.values[t.indices[i] * 3 + k] + (t.direct?.[i][k] ?? 0)), 0),
    );
    if (t.curve) {
      let j = 0;
      for (let a = 0; a < 3; a++)
        for (let b = a + 1; b < 4; b++) {
          for (let c = 0; c < 3; c++) value[c] += w[a] * w[b] * t.curve[j][c];
          j++;
        }
    }
    return value;
  }
  throw Error('Volume probe missed the field');
}

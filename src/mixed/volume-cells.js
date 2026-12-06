// Subdivide a convex participating region at the actual opaque sheets. A
// shared volume node on a sheet has separate limiting equations on its sides.
import { add, at, cross, dot, frame, scale, sub, unit } from './geometry.js';
const distance = (q, o, n) => dot(sub(q, o), n);
const key = (p) => p.map((v) => Math.round(v * 1e10)).join(',');
function splitCell(faces, o, n) {
  const vertices = faces.flat(),
    heights = vertices.map((v) => distance(v, o, n));
  if (Math.min(...heights) > -1e-9 || Math.max(...heights) < 1e-9) return [faces];
  const cap = new Map(),
    above = [],
    below = [];
  for (const f of faces) {
    const pos = [],
      neg = [];
    for (let i = 0; i < f.length; i++) {
      const a = f[i],
        b = f[(i + 1) % f.length];
      const da = distance(a, o, n),
        db = distance(b, o, n);
      if (da >= -1e-9) pos.push(a);
      if (da <= 1e-9) neg.push(a);
      if (Math.abs(da) < 1e-9) cap.set(key(a), a);
      if ((da > 1e-9 && db < -1e-9) || (da < -1e-9 && db > 1e-9)) {
        const p = at(a, sub(b, a), da / (da - db));
        pos.push(p);
        neg.push(p);
        cap.set(key(p), p);
      }
    }
    if (pos.length >= 3) above.push(pos);
    if (neg.length >= 3) below.push(neg);
  }
  const points = [...cap.values()],
    c = scale(points.reduce(add), 1 / points.length),
    [u, v] = frame(n);
  const theta = (p) => Math.atan2(distance(p, c, v), distance(p, c, u));
  points.sort((a, b) => theta(a) - theta(b));
  above.push(points.slice().reverse());
  below.push(points);
  return [above, below];
}
function clipFace(poly, o, n) {
  const out = [];
  for (let j = 0; j < poly.length; j++) {
    const a = poly[j],
      b = poly[(j + 1) % poly.length],
      x = distance(a, o, n),
      y = distance(b, o, n);
    if (x >= 0) out.push(a);
    if (x * y < 0) out.push(at(a, sub(b, a), x / (x - y)));
  }
  return out;
}
function polygonNormal(poly) {
  const origin = poly[0];
  let sum = [0, 0, 0];
  for (let i = 1; i + 1 < poly.length; i++)
    sum = add(sum, cross(sub(poly[i], origin), sub(poly[i + 1], origin)));
  return sum;
}
function cellPlanes(cell) {
  const vertices = cell.flat(),
    center = scale(vertices.reduce(add), 1 / vertices.length);
  return cell.map((poly) => {
    let n = unit(polygonNormal(poly));
    if (distance(center, poly[0], n) < 0) n = scale(n, -1);
    return { poly, n };
  });
}
function clipPlanes(poly, planes) {
  for (const { poly: face, n } of planes) {
    poly = clipFace(poly, face[0], n);
    if (poly.length < 3) return [];
  }
  return Math.hypot(...polygonNormal(poly)) > 1e-12 ? poly : [];
}
// A furniture face splits only the cells it reaches. Intersect the two
// partitions of each shared plane so both sides have identical boundary fans.
function localCells(polygons, sheets) {
  let cells = [polygons];
  for (const s of sheets)
    cells = cells.flatMap((cell) => {
      const cut = splitCell(cell, s.center, s.n);
      return cut.length === 1 || !clipPlanes(s.vertices, cellPlanes(cell)).length ? [cell] : cut;
    });
  const planes = cells.map(cellPlanes),
    groups = new Map();
  for (const plane of planes.flat()) {
    const { poly, n } = plane;
    const sign = Math.sign(n.find((x) => Math.abs(x) > 1e-8));
    const key = [...n, dot(n, poly[0])].map((x) => Math.round(sign * x * 1e8)).join(',');
    if (!groups.has(key)) groups.set(key, [[], []]);
    const side = sign > 0 ? 1 : 0;
    groups.get(key)[side].push(plane);
    plane.others = groups.get(key)[1 - side];
    const c = scale(poly.reduce(add), 1 / poly.length);
    plane.edges = poly.flatMap((a, i) => {
      const edge = sub(poly[(i + 1) % poly.length], a);
      if (Math.hypot(...edge) < 1e-12) return [];
      let dir = unit(cross(n, edge));
      if (distance(c, a, dir) < 0) dir = scale(dir, -1);
      return [{ poly: [a], n: dir }];
    });
  }
  return planes.map((cell) =>
    cell.flatMap(({ poly, others }) => {
      if (!others.length) return [poly];
      const parts = others.map((f) => clipPlanes(poly, f.edges)).filter((p) => p.length);
      return parts.length ? parts : [poly];
    }),
  );
}
export function volumeCells(polygons, r, g) {
  const faces = g.shapes.filter((s) => s.vertices && !s.region);
  const box = polygons.map((poly) => {
    const n = unit(cross(sub(poly[1], poly[0]), sub(poly[2], poly[0])));
    return { n: dot(sub(r.center, poly[0]), n) > 0 ? n : scale(n, -1), p: poly[0] };
  });
  const sheets = faces.filter((s) => {
    let clip = s.vertices;
    for (const plane of box) clip = clipFace(clip, plane.p, plane.n);
    return clip.length >= 3;
  });
  let cells = [polygons];
  if (sheets.length > 12) cells = localCells(polygons, sheets);
  else for (const sheet of sheets) cells = cells.flatMap((cell) => splitCell(cell, sheet.center, sheet.n));
  // Imprint finite sheet edges only in their supporting plane. Both adjoining
  // volumes receive the same polygons. Propagate new edge vertices to incident
  // faces so their centroid fans also conform along the shared edges.
  cells = cells.map((cell) =>
    cell.flatMap((face) => {
      let parts = [face];
      for (const s of sheets) {
        if (!face.every((q) => Math.abs(distance(q, s.center, s.n)) < 1e-8)) continue;
        for (let i = 0; i < s.vertices.length; i++) {
          const p = s.vertices[i],
            n = s.sides[i];
          parts = parts.flatMap((poly) => {
            const z = poly.map((q) => distance(q, p, n));
            if (Math.min(...z) > -1e-9 || Math.max(...z) < 1e-9) return [poly];
            return [clipFace(poly, p, n), clipFace(poly, p, scale(n, -1))];
          });
        }
      }
      return parts;
    }),
  );
  const all = [...new Map(cells.flat(2).map((p) => [key(p), p])).values()];
  cells = cells.map((cell) =>
    cell.map((poly) =>
      poly.flatMap((p, i) => {
        const delta = sub(poly[(i + 1) % poly.length], p),
          len = dot(delta, delta);
        if (len < 1e-18) return [];
        const inside = [];
        for (const q of all) {
          const v = sub(q, p),
            t = dot(v, delta) / len;
          if (t > 1e-8 && t < 1 - 1e-8 && Math.hypot(...cross(v, delta)) < 1e-9 * Math.sqrt(len))
            inside.push([t, q]);
        }
        inside.sort((a, b) => a[0] - b[0]);
        return [p, ...inside.map((x) => x[1])];
      }),
    ),
  );
  return { cells, sheets };
}
export function sidesAt(p, inside, sheets) {
  const sides = [];
  for (const s of sheets) {
    if (Math.abs(distance(p, s.center, s.n)) > 1e-8) continue;
    if (s.sides.some((n, i) => distance(p, s.vertices[i], n) <= 1e-8)) continue;
    sides.push(s.index, Math.sign(distance(inside, s.center, s.n)));
  }
  return sides.join(',');
}

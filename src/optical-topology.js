// Exact incidence of finite planar barriers. Cells carry only connectivity.
// No optical value or quadrature point is attached to an arrangement cell.
import { supportForm, planeExtrema } from './shape-support.js';
import { sheetForms, sheetVertices } from './optical-incidence.js';
import { dot, cross, abs, primitive, point } from './projective-geometry.js';
const flip = (l) => l.map((x) => -x);
const unique = (q) => [...new Map(q.map((p) => [p.join('/'), p])).values()];
export function planeHull(vertices, l) {
  const normal = l.slice(0, 3),
    k = normal.findIndex((x) => x !== 0n),
    i = (k + 1) % 3,
    j = (k + 2) % 3;
  const cmp = (a, b) => (a < b ? -1 : a > b ? 1 : 0);
  const pts = unique(vertices).sort((a, b) => cmp(a[i] * b[3], b[i] * a[3]) || cmp(a[j] * b[3], b[j] * a[3]));
  const turn = (p, q, r) =>
    (q[i] * p[3] - p[i] * q[3]) * (r[j] * p[3] - p[j] * r[3]) -
    (q[j] * p[3] - p[j] * q[3]) * (r[i] * p[3] - p[i] * r[3]);
  function chain(seq) {
    const h = [];
    for (const p of seq) {
      while (h.length >= 2 && turn(h.at(-2), h.at(-1), p) <= 0n) h.pop();
      h.push(p);
    }
    return h.slice(0, -1);
  }
  if (pts.length < 3) return [];
  const h = [...chain(pts), ...chain(pts.reverse())];
  return h.length >= 3 ? h : [];
}
function cut(poly, l, base) {
  const heights = poly.map((p) => dot(l, p)),
    positive = heights.some((d) => d > 0n),
    negative = heights.some((d) => d < 0n);
  if (!negative) return [poly, []];
  if (!positive) return [[], poly];
  const a = [],
    b = [];
  for (let i = 0; i < poly.length; i++) {
    const p = poly[i],
      j = (i + 1) % poly.length,
      q = poly[j],
      u = heights[i],
      v = heights[j];
    if (u >= 0n) a.push(p);
    if (u <= 0n) b.push(p);
    if (u * v < 0n) {
      const r = p.map((x, k) => u * q[k] - v * x),
        z = primitive(r, r[3] < 0n ? -1n : 1n);
      a.push(z);
      b.push(z);
    }
  }
  return [planeHull(a, base), planeHull(b, base)];
}
function numeric(p) {
  return p.slice(0, 3).map((x) => Number(x) / Number(p[3]));
}
export function subtractFootprint(poly, sheet, l) {
  let inside = poly;
  const remainder = [];
  for (const edge of sheet.edges) {
    const [a, b] = cut(inside, edge, l);
    if (b.length) remainder.push(b);
    inside = a;
    if (!inside.length) break;
  }
  return { inside, remainder };
}
function sheetPolygon(shape) {
  const { support: l, sides: edges } = sheetForms(shape);
  return { l, edges, poly: sheetVertices(shape) };
}
function clipCell(cell, planeId, l, planes) {
  let pos = false,
    neg = false;
  for (const f of cell.faces) {
    for (const p of f.poly) {
      const h = dot(l, p);
      pos ||= h > 0n;
      neg ||= h < 0n;
    }
    if (pos && neg) break;
  }
  const bit = 1n << BigInt(planeId);
  if (!pos || !neg) {
    if (pos) cell.signs |= bit;
    return [cell];
  }
  const a = [],
    b = [],
    boundary = [];
  for (const face of cell.faces) {
    const [u, v] = cut(face.poly, l, planes[face.id]);
    if (u.length) a.push({ id: face.id, poly: u });
    if (v.length) b.push({ id: face.id, poly: v });
    for (const p of u) if (dot(l, p) === 0n) boundary.push(p);
  }
  const face = { id: planeId, poly: planeHull(boundary, l) };
  if (!face.poly.length) throw Error('Missing exact cell facet');
  a.push(face);
  b.push(face);
  return [
    { signs: cell.signs | bit, faces: a },
    { signs: cell.signs, faces: b },
  ];
}
export function opticalTopology(shapes, lamp) {
  const sheets = shapes.flatMap((s, owner) => (s.axes ? [] : [{ owner, ...sheetPolygon(s) }])),
    planes = [],
    groups = [],
    ids = new Map();
  const bounds = Math.max(
    1,
    ...shapes.flatMap((s) =>
      s.center.map(
        (v, k) =>
          Math.abs(v) +
          (s.axes ? s.halfSize.reduce((a, b) => a + b, 0) : Math.abs(s.axisU[k]) + Math.abs(s.axisV[k])),
      ),
    ),
    ...lamp.map(Math.abs),
  );
  const R = BigInt(Math.ceil(2 * bounds) + 1),
    corners = Array.from({ length: 8 }, (_, i) => [0, 1, 2].map((k) => (i & (1 << k) ? R : -R)).concat(1n)),
    faces = [];
  for (let k = 0; k < 3; k++)
    for (const side of [-1n, 1n]) {
      const l = [0n, 0n, 0n, -R];
      l[k] = side;
      faces.push({
        id: planes.length,
        poly: planeHull(
          corners.filter((p) => dot(l, p) === 0n),
          l,
        ),
      });
      planes.push(l);
      groups.push([]);
    }
  for (const s of sheets) {
    const l = s.l.find((x) => x !== 0n) < 0n ? flip(s.l) : s.l,
      key = l.join('/');
    if (!ids.has(key)) {
      ids.set(key, planes.length);
      planes.push(l);
      groups.push([]);
    }
    s.id = ids.get(key);
    groups[s.id].push(s);
  }
  let cells = [{ signs: 0n, faces }];
  for (let i = 6; i < planes.length; i++) cells = cells.flatMap((c) => clipCell(c, i, planes[i], planes));
  const bySign = new Map(cells.map((c, i) => [c.signs, i])),
    parent = cells.map((_, i) => i),
    outside = cells.length;
  parent.push(outside);
  function root(i) {
    while (i !== parent[i]) {
      parent[i] = parent[parent[i]];
      i = parent[i];
    }
    return i;
  }
  function join(a, b) {
    parent[root(a)] = root(b);
  }
  const pieces = [], openings = new Map();
  for (const [i, c] of cells.entries())
    for (const face of c.faces) {
      if (face.id < 6) {
        join(i, outside);
        continue;
      }
      const bit = 1n << BigInt(face.id);
      if (!(c.signs & bit)) continue;
      const j = bySign.get(c.signs ^ bit);
      if (j === undefined) throw Error('Missing opposite optical cell');
      let open = [face.poly];
      const l = planes[face.id];
      const previousPieces=pieces.length;
      for (const sheet of groups[face.id]) {
        const { inside } = subtractFootprint(face.poly, sheet, l);
        if (inside.length) {
          const positive = dot(sheet.l.slice(0, 3), l) > 0n;
          pieces.push({ owner: sheet.owner, front: positive ? i : j, back: positive ? j : i, poly: inside });
        }
        open = open.flatMap((poly) => subtractFootprint(poly, sheet, l).remainder);
      }
      if (open.length) {
        join(i,j);
        // Only a partially occupied facet supplies a material aperture.
        if(pieces.length>previousPieces)
          for(const poly of open) {
            const center=primitive(poly.reduce((r,v)=>r.map((x,k)=>x+v[k]),[0n,0n,0n,0n]));
            for(const cell of [i,j]) {
              if(!openings.has(cell)) openings.set(cell,[]);
              openings.get(cell).push(center);
            }
          }
      }
    }
  const numbers = new Map();
  function id(i) {
    const r = root(i);
    if (!numbers.has(r)) numbers.set(r, numbers.size);
    return numbers.get(r);
  }
  const exterior = id(outside),
    components = cells.map((_, i) => id(i)),
    traces = shapes.map(() => []);
  for (const p of pieces)
    traces[p.owner].push({
      front: components[p.front],
      back: components[p.back],
      frontCell:p.front, backCell:p.back,
      polygon: p.poly,
      vertices: p.poly.map(numeric),
    });
  const supporting = shapes.map((_, i) => sheets.find((s) => s.owner === i)?.l);
  const byOwner = shapes.map((_, i) => sheets.find((s) => s.owner === i));
  // The open hemisphere of any point on one plane is the same affine
  // half-space. Test the support of each whole authored body exactly once.
  const solidData = shapes.map((s) => (s.axes ? supportForm(s) : null));
  const sidedCache = new Map();
  function possibleSides(sheet) {
    if (!sheet) return null;
    const l = sheet.l,
      key = l.join('/');
    if (sidedCache.has(key)) return sidedCache.get(key);
    const sides = [[], []];
    for (let j = 0; j < shapes.length; j++) {
      const curved = solidData[j];
      if (!curved) {
        const h = byOwner[j].poly.map((q) => dot(l, q));
        if (h.some((v) => v > 0n)) sides[0].push(j);
        if (h.some((v) => v < 0n)) sides[1].push(j);
        continue;
      }
      const [lo, hi] = planeExtrema(curved, l);
      if (hi > 0) sides[0].push(j);
      if (lo < 0) sides[1].push(j);
    }
    sidedCache.set(key, sides);
    return sides;
  }
  const halfspaceOwners = byOwner.map(possibleSides);
  function surfacePoint(position, owner) {
    let p = point(position);
    const l = supporting[owner];
    if (l) {
      const n = l.slice(0, 3),
        den = dot(n, n),
        h = dot(l, p);
      p = [...p.slice(0, 3).map((x, k) => x * den - n[k] * h), p[3] * den];
    }
    return p;
  }
  // A closed convex tangent cone requires two active edges per facet,
  // a shared ray on both sides of each edge, and consistent supporting signs.
  function vertexCone(sheets, p) {
    if (sheets.length < 3 || new Set(sheets.map((s) => s.id)).size !== sheets.length) return null;
    const occurrences = new Map(),
      facets = [];
    for (const s of sheets) {
      const active = s.edges.filter((e) => dot(e, p) === 0n);
      if (active.length !== 2) return null;
      const rays = active.map((e, i) => {
        const r = primitive(cross(s.l, e));
        return dot(r, active[1 - i]) > 0n ? r : flip(r);
      });
      for (const r of rays) {
        const key = r.join('/');
        occurrences.set(key, (occurrences.get(key) ?? 0) + 1);
      }
      facets.push({ owner: s.owner, plane: s.l.slice(0, 3), rays });
    }
    if ([...occurrences.values()].some((x) => x !== 2)) return null;
    const directions = facets.flatMap((s) => s.rays);
    function normalized(v) {
      const den = v.reduce((a, b) => (abs(b) > a ? abs(b) : a), 0n);
      const x = v.map((a) => Number((a << 54n) / den) / 2 ** 54),
        len = Math.hypot(...x);
      return x.map((t) => t / len);
    }
    for (const f of facets) {
      const h = directions.map((r) => dot(r, f.plane)),
        positive = h.some((x) => x > 0n),
        negative = h.some((x) => x < 0n);
      if (positive === negative) return null;
      f.normal = normalized(positive ? f.plane : flip(f.plane));
      f.rays = f.rays.map(normalized);
      delete f.plane;
    }
    return facets;
  }
  function incidentSheets(position, owner, candidates) {
    const p = surfacePoint(position, owner),
      list = candidates
        .map((i) => byOwner[i])
        .filter((s) => s && dot(s.l, p) === 0n && s.edges.every((e) => dot(e, p) >= 0n));
    if (list.length < 2) return null;
    const a = byOwner[owner],
      b = list.find((s) => s.id !== a.id);
    const coincident = list.filter((s) => s.id === a.id);
    if (coincident.length > 1) return { corner: true, coincidentOwners: coincident.map((s) => s.owner) };
    if (!b) return { corner: true };
    const axis = cross(a.l, b.l);
    const data = [];
    for (const s of list) {
      const active = s.edges.filter((e) => dot(e, p) === 0n);
      if (dot(axis, s.l) !== 0n || active.some((e) => dot(axis, e) !== 0n))
        return { corner: true, cone: vertexCone(list, p) };
      data.push({
        owner: s.owner,
        admits: (v) => {
          const d = point(v).slice(0, 3);
          return active.every((e) => dot(d, e) >= 0n);
        },
      });
    }
    return { data, second: b.owner };
  }
  function locate(position, direction, owner) {
    const p = surfacePoint(position, owner),
      along = direction ? point(direction).slice(0, 3) : null;
    let bits = 0n;
    const boundary = [];
    for (let k = 6; k < planes.length; k++) {
      const h = dot(planes[k], p) || (along ? dot(planes[k].slice(0, 3), along) : 0n);
      if (h > 0n) bits |= 1n << BigInt(k);
      if (h === 0n) boundary.push(1n << BigInt(k));
    }
    const ambiguous = boundary.reduce((s, b) => s | b, 0n);
    return [...new Set(cells.flatMap((c, i) => ((c.signs & ~ambiguous) === bits ? [components[i]] : [])))];
  }
  function possibleDomains(vertices) {
    const points = vertices.map(point);
    let positive = 0n,
      negative = 0n;
    for (let k = 6; k < planes.length; k++) {
      const bit = 1n << BigInt(k),
        s = points.map((p) => dot(planes[k], p));
      if (s.every((v) => v > 0n)) positive |= bit;
      if (s.every((v) => v < 0n)) negative |= bit;
    }
    return [
      ...new Set(
        cells.flatMap((c, i) =>
          (c.signs & positive) === positive && !(c.signs & negative) ? [components[i]] : [],
        ),
      ),
    ];
  }
  function solidDomains(owner) {
    let positive = 0n,
      negative = 0n;
    for (let k = 6; k < planes.length; k++) {
      const [lo, hi] = planeExtrema(solidData[owner], planes[k]);
      // Include touching cells so an unresolved contact cannot remove a domain.
      const bit = 1n << BigInt(k);
      if (lo > 0) positive |= bit;
      if (hi < 0) negative |= bit;
    }
    return [
      ...new Set(
        cells.flatMap((c, i) =>
          (c.signs & positive) === positive && !(c.signs & negative) ? [components[i]] : [],
        ),
      ),
    ];
  }
  return {
    solidDomains,
    openings,
    traces,
    components: numbers.size,
    exterior,
    lampDomains: locate(lamp),
    locate,
    supportingPlanes: byOwner.map((s) => s?.id),
    halfspaceOwners,
    possibleDomains,
    incidentSheets,
    cellCount: cells.length,
    planeCount: planes.length - 6,
  };
}

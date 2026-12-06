import { opticalTopology, subtractFootprint } from './optical-topology.js';
import { convexEnclosure } from './optical-reachability.js';
import { boundSheet, overlappingSheets } from './optical-incidence.js';
import { dot, point } from './projective-geometry.js';

function domains(pose, g, existing) {
  if (
    g.some((v) => !v.sheet) ||
    pose.shapes.some((s) => s.emission?.length || s.color.some((c) => c >= 1)) ||
    g.some((a, i) => g.slice(i + 1).some((b) => overlappingSheets(a, b)))
  )
    return null;
  const topology = existing ?? opticalTopology(pose.shapes, pose.lightPosition);
  for (let k = 0; k < topology.components; k++) {
    const body = g.flatMap((_, i) =>
      topology.traces[i].some((t) => t.front === k || t.back === k) ? [i] : [],
    );
    if (topology.lampDomains.includes(k) || !convexEnclosure(topology, g, body, k)) continue;
    if (body.some((i) => !topology.traces[i].every((t) => t.front === k || t.back === k))) continue;
    const sheets = g.map((_, i) => i).filter((i) => !body.includes(i));
    if (!sheets.length) continue;
    const row = g[sheets[0]].sheet.support;
    if (sheets.some((i) => g[i].vertices.some((p) => dot(row, p)))) continue;
    const all = body.flatMap((i) => g[i].vertices);
    if (![1n, -1n].some((s) => all.every((p) => s * dot(row, p) > 0n))) continue;
    const side = new Map();
    for (const i of body) side.set(i, topology.traces[i].some((t) => t.front === k) ? 1 : 0);
    for (const i of sheets) side.set(i, dot(g[i].sheet.support, all[0]) > 0n ? 0 : 1);
    return { body, sheets, side };
  }
  return null;
}

function lampCells(g, owner, side, polygons, blockers, eye, illuminated) {
  if (!illuminated || (side ? -1n : 1n) * dot(g[owner].sheet.support, eye) <= 0n)
    return polygons.map((poly) => ({ poly, lit: false }));
  const dark = [];
  for (const j of blockers) {
    const bound = boundSheet(g[j].sheet, eye);
    if (bound.onPlane) {
      // Coplanar opacity at exceptional receiver points is evaluated in D.
      // It has zero area unless both endpoints share the blocking plane.
      if (polygons.some((poly) => poly.every((p) => !dot(g[j].sheet.support, p)))) return null;
      continue;
    }
    const next = [];
    for (const poly of polygons) {
      const { inside, remainder } = subtractFootprint(
        poly,
        { edges: [bound.behind, ...bound.sides] },
        g[owner].sheet.support,
      );
      if (inside.length) {
        dark.push({ poly: inside, lit: false });
        next.push(...remainder);
      } else next.push(poly); // A missed shadow does not subdivide the face.
    }
    polygons = next;
  }
  return [...dark, ...polygons.map((poly) => ({ poly, lit: true }))];
}

export function partitionConvexPanels(pose, geometry, topology) {
  const relation = domains(pose, geometry, topology);
  if (!relation) return null;
  const { body, sheets, side } = relation,
    eye = point(pose.lightPosition),
    cells = [];
  for (const owner of [...body, ...sheets]) {
    let polys = [geometry[owner].vertices];
    // A window cell has a fixed set of visible exterior body faces.
    if (sheets.includes(owner))
      for (const i of body) {
        const next = [];
        for (const poly of polys) {
          const { inside, remainder } = subtractFootprint(
            poly,
            { edges: [geometry[i].sheet.support] },
            geometry[owner].sheet.support,
          );
          if (inside.length) next.push(inside);
          next.push(...remainder);
        }
        polys = next;
      }
    const slices = lampCells(
      geometry,
      owner,
      side.get(owner),
      polys,
      body.includes(owner) ? sheets : body,
      eye,
      pose.lampRGB.some((v) => v > 0),
    );
    if (!slices) return null;
    for (const piece of slices)
      cells.push({ ...piece, owner, side: side.get(owner), body: body.includes(owner), edges: [] });
  }
  return { relation, cells };
}

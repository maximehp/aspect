// Limiting Lambertian equations use the same settled donors as the bulk field.
// Edge and vertex traces have zero area in the bulk transport integrals.
import { bind } from './field.mjs';
import { bernsteinTerms } from './positive-matte.mjs';
import { bindStrictEdges } from '../secret-validation/footprint-edge-trace.mjs';
import { compileContactIncident, modalContactBands } from './contact-incident.mjs';
export function settledContactFamily(packets) {
  const first = packets[0],
    edges = first.contactSupport?.edges ?? [];
  if (!edges.length) return packets;
  const signature = (p) =>
    JSON.stringify([
      p.room.lightPosition,
      p.room.lampRGB,
      ...[...p.room.rectangles, ...p.room.roundedBoxes].map(({ color, ...s }) => s),
      p.contactSupport.edges,
    ]);
  const signature0 = signature(first);
  if (packets.some((p) => p.incident || signature(p) !== signature0))
    throw Error('Different contact geometry or an already registered trace');
  const fields = packets.map(bind),
    groups = new Map();
  for (const e of edges) {
    const k = 2 * e.id + Number(e.sign < 0);
    if (!groups.has(k)) groups.set(k, []);
    groups.get(k).push(e);
  }
  const laws = packets.map(() => []);
  // The identical charts and direct ray serve every coating. Exceptional
  // edge reads keep their strict material evaluation.
  const slow = (...q) => fields.flatMap((f) => Array.from(f.value(...q)));
  const identicalBasis = packets.every(
    (p) =>
      p.kind === 'positive-bernstein-matte' &&
      p.charts === first.charts &&
      p.coeff.length === first.coeff.length,
  );
  const onEdge = bindStrictEdges(fields[0].w, edges);
  function outgoing(id, p, n) {
    if (fields.length === 1 || !identicalBasis || onEdge(id, p, n)) return slow(id, p, n);
    const hit = fields[0].locate(id, p, n);
    if (!hit) return Array(3 * fields.length).fill(0);
    const [chart, u, v] = hit,
      weights = bernsteinTerms(chart.degree, u, v);
    const baseRGB = fields[0].w.shapes[id].color;
    const total = fields[0].value(id, p, n),
      reflected = fields[0].reflected(hit);
    const result = [...total];
    for (const [i, target] of packets.entries()) {
      if (i === 0) continue;
      const rho = fields[i].w.shapes[id].color;
      if (
        rho.some(
          (v, k) => v !== baseRGB[k] && (baseRGB[k] === 0 || fields[i].w.shapes[id].emission?.length),
        )
      )
        return slow(id, p, n);
      const rgb = total.map(
        (v, k) => (v - reflected[k]) * (rho[k] === baseRGB[k] ? 1 : rho[k] / baseRGB[k]),
      );
      for (const [j, w] of weights.entries())
        for (let k = 0; k < 3; k++) rgb[k] += w * target.coeff[3 * (chart.off + j) + k];
      result.push(...rgb);
    }
    return result;
  }
  for (const list of groups.values()) {
    const { id: owner, sign } = list[0];
    const raw = compileContactIncident(fields[0].w, list, 3 * fields.length, outgoing);
    for (const [i, field] of fields.entries()) {
      const rgb = (v) => v.slice(3 * i, 3 * i + 3);
      const lines = raw.lines.map(({ e, coefficients, wall }) => ({
        e,
        coefficients: coefficients.map(rgb),
        wall: wall.map(rgb),
      }));
      const vertices = raw.vertices.map((v) => ({
        ...v,
        walls: v.walls.map(rgb),
        sectors: v.sectors.map((s) => s.map(rgb)),
      }));
      laws[i].push(
        modalContactBands(
          { owner, sign, lines, vertices, base: [1, 1, 1], stats: raw.stats },
          field.w.faces[owner],
        ),
      );
    }
  }
  return packets.map((p, i) => ({
    ...p,
    incident: laws[i],
    stats: { ...p.stats, contactIntegrations: laws[i].reduce((s, l) => s + l.stats.integrations, 0) },
  }));
}

export function settledContacts(packet) {
  return settledContactFamily([packet])[0];
}

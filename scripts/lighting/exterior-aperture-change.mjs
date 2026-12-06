// An exterior black sheet can change either its own drive or the sky it
// covers. Inside a closed glazed shell both effects require a sightline to
// that sheet through an opening. Bound the whole finite pencil on both poses.
import { dot, sub } from '../../src/mixed/geometry.js';
import { enclosedPoint } from '../../src/mixed/glazed-enclosures.js';

export function gatePencil(gate, lamp) {
  const heights = lamp.vertices.map((q) => dot(gate.n, sub(q, gate.center)));
  const sign = Math.sign(heights[0]);
  if (!sign || heights.some((h) => sign * h < 1e-6)) return;
  const normal = gate.n.map((v) => v * sign),
    h0 = dot(normal, gate.center);
  // At the gate intersection the sign at each edge is the sign of
  // h(q)b(p)-b(q)h(p), where b is signed inward edge distance and h is
  // signed gate height. For a fixed receiver this is affine in q.
  const edges = gate.sides.map((b, j) =>
    lamp.vertices.map((q, k) => {
      const h = sign * heights[k],
        bq = dot(b, sub(q, gate.vertices[j]));
      const coeff = b.map((v, a) => h * v - bq * normal[a]);
      return [...coeff, bq * h0 - h * dot(b, gate.vertices[j])];
    }),
  );
  const size = 1 + Math.max(...gate.vertices.flat().map(Math.abs), ...lamp.vertices.flat().map(Math.abs));
  const margin = 1e-10 * size * size;
  function misses(p) {
    if (dot(normal, p) - h0 >= -1e-8) return false;
    const tolerance = margin * (1 + Math.max(Math.abs(p[0]), Math.abs(p[1]), Math.abs(p[2])));
    return edges.some((corners) =>
      corners.every((v) => v[0] * p[0] + v[1] * p[1] + v[2] * p[2] + v[3] < -tolerance),
    );
  }
  misses.box = (lo, hi) => {
    function upper(v) {
      return (
        v[0] * (v[0] > 0 ? hi[0] : lo[0]) +
        v[1] * (v[1] > 0 ? hi[1] : lo[1]) +
        v[2] * (v[2] > 0 ? hi[2] : lo[2])
      );
    }
    if (upper(normal) - h0 >= -1e-8) return false;
    const tolerance = margin * (1 + Math.max(...lo.map(Math.abs), ...hi.map(Math.abs)));
    return edges.some((corners) => corners.every((v) => upper(v) + v[3] < -tolerance));
  };
  return misses;
}

export function apertureChange(nominal, field) {
  const id = field.certificate.moved;
  if (id === undefined || field.certificate.colors.length || !field.certificate.ids.includes(id)) return;
  const boxes = [],
    pencils = [];
  for (const f of [nominal, field]) {
    if (f.paths.some((p) => p.mirror && (!p.sealedReflection || p.sealedReflection !== p.back))) return;
    const bare = f.paths.filter((p) => !p.mirror && !p.pane);
    if (!bare.length || bare.some((p) => !p.enclosures?.length || p.enclosureBlockers !== p.blockers)) return;
    for (const p of bare) {
      const key = JSON.stringify(p.enclosures);
      if (!boxes.some((d) => d.key === key)) boxes.push({ key, options: p.enclosures });
    }
    for (const pane of f.g.panes) {
      const pencil = gatePencil(pane, f.g.shapes[id]);
      if (!pencil) return;
      pencils.push(pencil);
    }
  }
  const roster = new WeakMap();
  return (prior, body, side, positions, start, count, stride, work) => {
    if (!body.vertices || !body.n) return;
    if (!roster.has(prior))
      roster.set(
        prior,
        prior.lights.every(
          (l, i) =>
            JSON.stringify(l.vertices) === JSON.stringify(nominal.g.lamps[i].vertices) &&
            l.rgb.every((v, k) => v === nominal.g.lamps[i].le[k]),
        ),
      );
    if (!roster.get(prior)) return;
    const n = side ? body.n.map((v) => -v) : body.n,
      changed = [];
    for (let j = 0; j < count; j++) {
      const at = start + j * stride,
        p = positions.subarray(at, at + 3);
      const excluded =
        boxes.every(({ options }) => options.some((b) => enclosedPoint(b, p, n, body))) &&
        pencils.every((miss) => miss(p));
      work.apertureChangeTests = (work.apertureChangeTests ?? 0) + 1;
      if (!excluded) changed.push(at);
    }
    return changed;
  };
}

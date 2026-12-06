// Replace the direct-lamp integral over guaranteed visible flat donor polygons.
// The angular and area proposals still cover the curved and uncertain parts.
import { at, visibleAperture } from '../../../src/angular-aperture.js';
import { dot, sub } from '../../../src/cpu-geometry.js';
import { clip } from './wall-study/screened-donor.mjs';
import { poleLaw, fusedSupply } from './wall-study/fused-planar-source.mjs';
const corners = [
  [-1, -1],
  [1, -1],
  [1, 1],
  [-1, 1],
];
const scale = (v, s) => v.map((x) => x * s);
const squared = (v) => dot(v, v);
function contains(poly, u, v) {
  let positive = false,
    negative = false;
  for (let j = 0; j < poly.length; j++) {
    const a = poly[j],
      b = poly[(j + 1) % poly.length];
    const d = (b[0] - a[0]) * (v - a[1]) - (b[1] - a[1]) * (u - a[0]);
    positive ||= d > 0;
    negative ||= d < 0;
    if (positive && negative) return false;
  }
  return positive || negative;
}
export function flatPairDrive(w, objects, mode = true) {
  const lamp = w.room.lightPosition;
  const authoredSheets = mode === 'near-lamp' || mode === 'small-solid-angle';
  const candidates = w.shapes.map(() => []);
  const sheets = w.shapes.map((s, id) => {
    if (authoredSheets) {
      const f = w.faces[id];
      if (!f || s.emission?.some(t => t.rgb.some(Boolean)) || !s.color.some(Boolean)) return null;
      const delta = sub(lamp, f.center), distance = dot(f.normal, delta), b = Math.abs(distance);
      // A lamp this close can concentrate its drive on a small fraction of
      // the donor. Include projections up to one clearance outside its edge.
      if (!b) return null;
      const near = [f.dualU,f.dualV].every(axis => b * Math.hypot(...axis) < .25 &&
        Math.abs(dot(axis,delta)) <= 1 + b * Math.hypot(...axis));
      if (!near && mode !== 'small-solid-angle') return null;
      const face = { ...f, normal: scale(f.normal, Math.sign(distance)) };
      return { id, s, face, b, near, radius:Math.max(...corners.map(([u,v])=>Math.hypot(...sub(at(f,u,v),f.center)))), dualU: f.dualU, dualV: f.dualV, vertices: corners.map(([u,v]) => at(f,u,v)) };
    }
    if (!s.axes || s.emission?.some((t) => t.rgb.some(Boolean))) return null;
    const axes = [0, 1, 2].sort((a, b) => s.halfSize[a] - s.halfSize[b]);
    const [d, i, j] = axes;
    if (s.halfSize[d] >= s.halfSize[i] || s.halfSize[i] >= s.halfSize[j]) return null;
    const side = Math.sign(dot(s.axes[d], sub(lamp, s.center)));
    const normal = scale(s.axes[d], side);
    const center = s.center.map((x, k) => x + normal[k] * s.halfSize[d]);
    const b = dot(normal, sub(lamp, center)),
      h = (i) => s.halfSize[i] - s.radius;
    if (b <= 0 || h(i) <= 0 || h(j) <= 0) return null;
    const face = { center, normal, axisU: scale(s.axes[i], h(i)), axisV: scale(s.axes[j], h(j)) };
    return {
      id,
      s,
      face,
      b,
      width: s.halfSize[i],
      key: JSON.stringify([s.halfSize, s.radius, s.axes]),
      dualU: scale(s.axes[i], 1 / h(i)),
      dualV: scale(s.axes[j], 1 / h(j)),
      vertices: corners.map(([u, v]) => at(face, u, v)),
    };
  });
  for (const donor of sheets)
    if (donor) {
      const receivers = authoredSheets ? w.shapes.map((_,id) => ({id})).filter(r => r.id !== donor.id) : sheets.filter(
        (r) =>
          r &&
          r.id !== donor.id &&
          r.key === donor.key &&
          Math.hypot(...sub(r.s.center, donor.s.center)) <= 4 * donor.width,
      );
      if (!receivers.length) continue;
      const lit = visibleAperture(objects, lamp, donor.id, -1, donor.face, undefined, 'outer').map((uv) => ({
        uv,
        lit: true,
      }));
      if (!lit.length) continue;
      const farLamp = Math.max(...donor.vertices.map((v) => squared(sub(v, lamp))));
      for (const r of receivers) candidates[r.id].push({ ...donor, lit, farLamp });
    }
  return (receiver, p, n, count) => {
    const flat = new Map(),
      flux = [0, 0, 0];
    for (const d of candidates[receiver]) {
      const h = dot(d.face.normal, sub(p, d.face.center));
      if(mode==='small-solid-angle' && !d.near){
        const distance=Math.hypot(...sub(p,d.face.center))-d.radius;
        if(distance<d.radius || 4*d.face.jacobian*h*count>=64*Math.PI*distance**3)continue;
      }
      if (h <= 0 || d.vertices.every((q) => dot(n, sub(q, p)) <= 0)) continue;
      const polygons = visibleAperture(objects, p, d.id, receiver, d.face, d.lit, 'outer');
      if (!polygons.length) continue;
      const far = Math.max(...d.vertices.map((v) => squared(sub(v, p))));
      const law = poleLaw(
        Math.min(d.b ** 2 / far, (h * h) / d.farLamp),
        Math.max(d.farLamp / (h * h), far / d.b ** 2),
      );
      const accepted = [], donation = [0, 0, 0];
      for (const uv of polygons) {
        const vertices = clip(
          uv.map(([u, v]) => sub(at(d.face, u, v), p)),
          n,
        ).map((q) => q.map((x, k) => x + p[k]));
        if (vertices.length < 3) continue;
        const value = fusedSupply(vertices, d.face, p, n, lamp, law);
        if (!(value > 0 && Number.isFinite(value))) continue;
        for (let k = 0; k < 3; k++) {
          const term = w.room.lampRGB[k] * d.s.color[k] * value;
          flux[k] += term;
          donation[k] += term;
        }
        accepted.push(uv);
      }
      if (accepted.length) flat.set(d.id, { ...d, polygons: accepted, donation });
    }
    return {
      flux,
      donation: (id) => flat.get(id)?.donation,
      covered(id, q, m) {
        const d = flat.get(id);
        if (!d || m.some((v, k) => Math.abs(v - d.face.normal[k]) > 64 * Number.EPSILON)) return false;
        const rel = sub(q, d.face.center),
          u = dot(rel, d.dualU),
          v = dot(rel, d.dualV);
        return d.polygons.some((poly) => contains(poly, u, v));
      },
    };
  };
}

// Certify the absolute, current terminal light. The receiver hull encloses all
// recorded terminal positions; every edge inequality after intersection with
// a fixed plane is separately affine in its two endpoints.
import { dot, sub } from '../../src/mixed/geometry.js';
import { enclosedPoint } from '../../src/mixed/glazed-enclosures.js';
import { gatePencil } from './exterior-aperture-change.mjs';

function covers(from, to, s) {
  const sign = Math.sign(dot(s.n, sub(from[0], s.center)));
  if (!sign) return false;
  const after = to.map((q) => -sign * dot(s.n, sub(q, s.center)));
  if (after.some((v) => v < 1e-7)) return false;
  for (const p of from) {
    const before = sign * dot(s.n, sub(p, s.center));
    if (before < 1e-7) return false;
    for (let j = 0; j < to.length; j++) {
      const t = before / (before + after[j]),
        q = p.map((v, k) => v + t * (to[j][k] - v));
      if (s.sides.some((n, k) => dot(n, sub(q, s.vertices[k])) < 1e-7)) return false;
    }
  }
  return true;
}
export function terminalDarkness(f) {
  if (f.paths.some((p) => p.mirror && (!p.sealedReflection || p.sealedReflection !== p.back))) return;
  const bare = f.paths.filter((p) => !p.mirror && !p.pane);
  if (!bare.every((p) => p.enclosures && p.enclosureBlockers === p.blockers)) return;
  const obstacles = f.g.shapes.filter(
    (s) => s.vertices && s.sides && ['diffuse', 'glossy'].includes(s.m.kind) && !s.le,
  );
  const lights = f.g.lamps.map((l) => ({ l, gates: f.g.panes.map((g) => ({ g, miss: gatePencil(g, l) })) }));
  return (key, box) => {
    const owner = f.g.shapes[Math.abs(key) - 1],
      side = Number(key < 0),
      n = owner.n?.map((v) => (side ? -v : v));
    const { lo, hi } = box,
      p = Array.from({ length: 8 }, (_, j) => lo.map((v, k) => ((j >> k) & 1 ? hi[k] : v)));
    if (!bare.every((path) => path.enclosures.some((b) => p.every((q) => enclosedPoint(b, q, n, owner)))))
      return false;
    return lights.every(
      ({ l, gates }) =>
        (n && p.every((q) => l.vertices.every((v) => dot(n, sub(v, q)) < -1e-8))) ||
        gates.every(
          ({ g, miss }) =>
            (n && p.every((q) => g.vertices.every((v) => dot(n, sub(v, q)) < -1e-8))) ||
            miss?.box(lo, hi) ||
            obstacles.some((s) => s !== owner && (covers(p, g.vertices, s) || covers(p, l.vertices, s))),
        ),
    );
  };
}

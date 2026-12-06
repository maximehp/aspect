// Derive a floor domain from a finite shutter's shadow. Depth endpoints
// are tangent intercepts of the corner cylinders over the finite moving
// emitter. Axial endpoints come from the pane, actual flat/cap transition
// and possible intervening bodies. No floor positions are sampled.
import { at, sub, scale, cross, dot } from './geometry.js';
const bounds = (a) => [Math.min(...a), Math.max(...a)],
  pad = 2e-8;
function extent(s, n) {
  if (s.vertices) return bounds(s.vertices.map((v) => dot(v, n)));
  const h = s.axes ? s.axes.reduce((v, a, j) => v + Math.abs(dot(a, n)) * s.halfSize[j], 0) : s.radius;
  return [dot(s.center, n) - h, dot(s.center, n) + h];
}
export function roundedShadowDomain(g, { floor, gate, lamp, blocker, axis, travel }) {
  if (
    !floor?.vertices ||
    !gate?.vertices ||
    !lamp?.vertices ||
    !blocker?.fillet ||
    axis?.length !== 3 ||
    !axis.every(Number.isFinite) ||
    travel?.length !== 2 ||
    !travel.every(Number.isFinite) ||
    travel[1] < travel[0]
  )
    return;
  const A = scale(gate.n, Math.sign(dot(gate.n, sub(lamp.center, floor.center)))),
    B = scale(floor.n, Math.sign(dot(floor.n, sub(lamp.center, floor.center)))),
    Z = cross(A, B);
  if (![A, B, Z].every((n) => n.some((v) => Math.abs(v) === 1)) || !blocker?.fillet) return;
  const longitudinal = blocker.axes.findIndex((n) => Math.abs(dot(n, Z)) === 1);
  if (longitudinal < 0) return;
  const y = dot(B, floor.center),
    r = blocker.fillet,
    axes = blocker.axes
      .map((v, j) => ({ v, h: blocker.halfSize[j] - r }))
      .filter((_, i) => i !== longitudinal);
  const Q = lamp.vertices.flatMap((v) => travel.map((t) => at(v, axis, t))),
    intercepts = [];
  for (const i of [-1, 1])
    for (const j of [-1, 1]) {
      const center = at(at(blocker.center, axes[0].v, i * axes[0].h), axes[1].v, j * axes[1].h);
      for (const q of Q) {
        const x = dot(A, sub(q, center)),
          h = dot(B, sub(q, center));
        if (h <= r || dot(B, center) <= y + r) return;
        const cut = r * Math.sqrt(x * x + h * h - r * r);
        for (const sign of [-1, 1])
          intercepts.push(dot(A, q) - ((dot(B, q) - y) * (x * h + sign * cut)) / (h * h - r * r));
      }
    }
  const a = extent(floor, A),
    fx = [Math.max(a[0], Math.min(...intercepts) - pad), Math.min(a[1], Math.max(...intercepts) + pad)];
  if (fx[0] >= fx[1]) return;
  let allowed = [extent(floor, Z)];
  const fg = dot(A, gate.center);
  const cuts = [];
  function restrict(s, opening = false) {
    let sx = extent(s, A),
      sy = extent(s, B),
      sz = extent(s, Z);
    if (sx[1] <= fx[0] + pad || sx[0] >= Math.max(...Q.map((q) => dot(q, A))) - pad) return true;
    const depths = fx.flatMap((x) =>
      Q.flatMap((q) => sy.map((h) => x + ((h - y) * (dot(q, A) - x)) / (dot(q, B) - y))),
    );
    sx = [Math.max(sx[0], fx[0], Math.min(...depths) - pad), Math.min(sx[1], Math.max(...depths) + pad)];
    if (sx[1] < sx[0]) return true;
    if (s.fillet) {
      if (!s.axes.some((n) => Math.abs(dot(n, Z)) === 1)) return false;
      sz = [sz[0] + s.fillet, sz[1] - s.fillet];
      opening = true;
    }
    const sides = sz.map((z) =>
      fx.flatMap((x) =>
        sx.flatMap((h) =>
          Q.map((q) => {
            const w = Math.max(0, (h - x) / (dot(q, A) - x));
            return (z - w * dot(q, Z)) / (1 - w);
          }),
        ),
      ),
    );
    if (sides.flat().some((v) => !Number.isFinite(v))) return false;
    if (opening) {
      const l = Math.max(...sides[0]) + pad,
        h = Math.min(...sides[1]) - pad;
      allowed = allowed.map(([u, v]) => [Math.max(l, u), Math.min(h, v)]).filter(([a, b]) => b > a);
    } else {
      const l = Math.min(...sides[0]) - pad,
        h = Math.max(...sides[1]) + pad;
      allowed = allowed
        .flatMap(([u, v]) => [
          [u, Math.min(l, v)],
          [Math.max(h, u), v],
        ])
        .filter(([a, b]) => b > a);
    }
    cuts.push(s.index);
    return true;
  }
  if (!restrict(gate, true)) return;
  for (const s of g.shapes) {
    if (s === gate || s === floor || s === lamp) continue;
    if (
      s.vertices?.every((v) => Math.abs(dot(v, A) - fg) < 1e-12) &&
      gate.sides.some((n, i) => s.vertices.every((v) => dot(sub(v, gate.vertices[i]), n) <= 1e-12))
    )
      continue;
    if (!restrict(s)) return;
  }
  const boxes = allowed.map((z) =>
    A.map((_, k) => bounds([0, 1].flatMap((i) => [0, 1].map((j) => A[k] * fx[i] + B[k] * y + Z[k] * z[j])))),
  );
  return {
    boxes,
    depth: fx,
    axial: allowed,
    cuts,
    area: allowed.reduce((v, [l, h]) => v + (h - l) * (fx[1] - fx[0]), 0),
  };
}

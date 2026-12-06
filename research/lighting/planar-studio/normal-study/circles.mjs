// Intersect a native sphere with the plane of a finite parallelogram in normal coordinates.
import { dot, cross, unit, sub } from '../../../../src/cpu-geometry.js';
const tau = 2 * Math.PI;
export function contacts(w, id) {
  const s = w.shapes[id],
    r = s.radius;
  if (!s.axes || !r || !s.halfSize.every((h) => h === r)) return [];
  const list = [];
  for (const [face, f] of w.faces.entries()) {
    const d = sub(s.center, f.center),
      mu = -dot(d, f.normal) / r;
    if (Math.abs(mu) >= 1) continue;
    const frame = [unit(f.axisU), unit(cross(f.normal, f.axisU)), f.normal],
      rad = Math.sqrt(1 - mu * mu);
    const normal = (phi, z = mu) =>
      frame[2].map(
        (n, k) =>
          z * n +
          Math.sqrt(Math.max(0, 1 - z * z)) *
            (frame[0][k] * Math.cos(phi) + frame[1][k] * Math.sin(phi)),
      );
    const point = (phi, z = mu) => s.center.map((v, k) => v + r * normal(phi, z)[k]);
    const knots = [0, tau];
    for (const dual of [f.dualU, f.dualV]) {
      const a = r * rad * dot(frame[0], dual),
        b = r * rad * dot(frame[1], dual),
        c = dot(d, dual) + r * mu * dot(frame[2], dual),
        m = Math.hypot(a, b);
      for (const lim of [-1, 1])
        if (m && Math.abs(lim - c) < m) {
          const phase = Math.atan2(b, a),
            angle = Math.acos((lim - c) / m);
          for (const t of [phase - angle, phase + angle]) knots.push(((t % tau) + tau) % tau);
        }
    }
    knots.sort((a, b) => a - b);
    const arcs = [];
    for (let j = 1; j < knots.length; j++) {
      const a = knots[j - 1],
        b = knots[j],
        v = sub(point((a + b) / 2), f.center);
      if ([f.dualU, f.dualV].every((t) => Math.abs(dot(t, v)) < 1)) arcs.push([a, b]);
    }
    if (arcs.length)
      list.push({
        face,
        mu,
        arcs,
        frame,
        normal,
        point,
        span: arcs.reduce((v, [a, b]) => v + b - a, 0) * rad,
      });
  }
  return list.sort((a, b) => b.span - a.span);
}

// As contact opens, the poles of the potential stay on the plane normal.
// The apparent angular scale at the closest plane point is acos(r/(r+h)).
export function separatedSphere(w, id) {
  const s = w.shapes[id];
  if (!s.axes || !s.radius || !s.halfSize.every((h) => h === s.radius)) return null;
  const list = [];
  for (const [face, f] of w.faces.entries()) {
    const d = sub(s.center, f.center),
      signed = dot(d, f.normal),
      h = Math.abs(signed) - s.radius;
    if (h <= 0 || h > 0.3 * s.radius) continue;
    const project = d.map((v, k) => v - signed * f.normal[k]),
      uv = [dot(project, f.dualU), dot(project, f.dualV)];
    let nearest = Math.abs(signed);
    if (uv.some((v) => Math.abs(v) > 1)) {
      const corners = [
        [-1, -1],
        [1, -1],
        [1, 1],
        [-1, 1],
      ].map(([u, v]) => f.center.map((x, k) => x + u * f.axisU[k] + v * f.axisV[k]));
      nearest = Math.min(
        ...corners.map((a, j) => {
          const e = sub(corners[(j + 1) % 4], a),
            q = sub(s.center, a),
            t = Math.max(0, Math.min(1, dot(e, q) / dot(e, e)));
          return Math.hypot(...q.map((x, k) => x - t * e[k]));
        }),
      );
    }
    if (nearest - s.radius > 0.3 * s.radius) continue;
    list.push({
      face,
      mu: -Math.sign(signed),
      arcs: [],
      frame: [unit(f.axisU), unit(cross(f.normal, f.axisU)), f.normal],
      gap: h,
      nearest,
      theta: Math.acos(s.radius / Math.abs(signed)),
    });
  }
  return list.sort((a, b) => a.nearest - b.nearest)[0] ?? null;
}

// A boundary query can have several one-sided limiting measures. An ordinary
// sheet point has only its area kernel. At a regular junction the tangent
// sector adds an atom on the facing trace at the same physical position.
import { dot, cross, unit, sub } from './cpu-geometry.js';
export function contactInventory(shapes, pairs) {
  const records = shapes.map((s, owner) => ({
    owner,
    center: s.center,
    normal: s.axes ? null : unit(cross(s.axisU, s.axisV)),
    extent: s.center.map((_, k) =>
      s.axes
        ? s.axes.reduce((v, a, i) => v + Math.abs(a[k]) * s.halfSize[i], 0)
        : Math.abs(s.axisU[k]) + Math.abs(s.axisV[k]),
    ),
  }));
  return records.map((s) => records.filter((t) => s !== t && pairs[s.owner][t.owner].gap === 0));
}
export function boundarySectors(field, owner, p, n) {
  const candidates = [];
  for (const t of field.contacts[owner]) {
    const d = sub(p, t.center),
      err = 48 * Number.EPSILON * (1 + Math.hypot(...p) + Math.hypot(...t.center) + Math.hypot(...t.extent));
    if (!d.every((v, k) => Math.abs(v) <= t.extent[k] + err)) continue;
    if (!t.normal) {
      const q = field.pose.shapes[t.owner];
      const distance =
        Math.hypot(...q.axes.map((a, i) => Math.max(0, Math.abs(dot(a, d)) - q.halfSize[i] + q.radius))) -
        q.radius;
      if (distance <= err) return { unresolved: true };
    } else if (Math.abs(dot(t.normal, d)) <= err) {
      if (field.pose.shapes[owner].axes) {
        const sheet = field.pose.shapes[t.owner],
          du = cross(sheet.axisV, t.normal),
          dv = cross(t.normal, sheet.axisU);
        if (
          Math.abs(dot(du, d)) <= dot(du, sheet.axisU) + err * Math.hypot(...du) &&
          Math.abs(dot(dv, d)) <= dot(dv, sheet.axisV) + err * Math.hypot(...dv)
        )
          return { unresolved: true };
      } else candidates.push(t.owner);
    }
  }
  if (!candidates.length) return null;
  const incidence = field.topology.incidentSheets(p, owner, [owner, ...candidates]);
  if (!incidence) return null;
  if (incidence.coincidentOwners) return { unresolved: true, coincidentOwners: incidence.coincidentOwners };
  if (incidence.corner) {
    const cone = incidence.cone,
      face = cone?.find((f) => f.owner === owner);
    if (!face || dot(face.normal, n) <= 0) return { unresolved: true };
    const inside = [0, 0, 0],
      flux = [0, 0, 0];
    for (const f of cone) {
      const [a, b] = f.rays,
        arc = Math.atan2(Math.hypot(...cross(a, b)), dot(a, b));
      f.opening = arc;
      for (let k = 0; k < 3; k++) {
        inside[k] += a[k] + b[k];
        flux[k] += (arc * f.normal[k]) / (2 * Math.PI);
      }
    }
    for (const f of cone) f.remoteMass = dot(f.normal, flux);
    if (cone.some((f) => !(f.remoteMass > 0 && f.remoteMass <= 1))) return { unresolved: true };
    const domains = field.topology.locate(p, inside, owner);
    return domains.length === 1 ? { cone, domain: domains[0] } : { unresolved: true };
  }
  const normal = (i) => unit(cross(field.pose.shapes[i].axisU, field.pose.shapes[i].axisV));
  const e = unit(cross(normal(owner), normal(incidence.second))),
    x = unit(cross(e, normal(owner))),
    y = cross(e, x),
    rays = [];
  for (const s of incidence.data) {
    const base = unit(cross(e, normal(s.owner)));
    for (const sign of [-1, 1]) {
      const v = base.map((a) => sign * a);
      if (!s.admits(v)) continue;
      rays.push({ owner: s.owner, v, angle: Math.atan2(dot(v, y), dot(v, x)) });
    }
  }
  rays.sort((a, b) => a.angle - b.angle);
  const tau = 2 * Math.PI,
    wrap = (a) => ((a % tau) + tau) % tau,
    measures = [];
  for (let i = 0; i < rays.length; i++) {
    const ray = rays[i];
    if (ray.owner !== owner) continue;
    const transverse = cross(e, ray.v),
      sign = Math.sign(dot(n, transverse)),
      next = rays[(i + sign + rays.length) % rays.length];
    const theta = wrap(sign * (next.angle - ray.angle));
    if (!theta || !sign) return { unresolved: true };
    const toward = ray.v.map((v, k) => v * Math.cos(theta / 2) + sign * transverse[k] * Math.sin(theta / 2));
    const ids = field.topology.locate(p, toward, owner);
    if (theta >= Math.PI) {
      for (const domain of ids) measures.push({ domain, tangent: ray.v });
      continue;
    }
    const neighbor = cross(e, next.v).map((v) => -sign * v),
      mass = (1 + dot(ray.v, next.v)) / 2;
    for (const domain of ids)
      measures.push({
        domain,
        tangent: ray.v,
        atom: { owner: next.owner, normal: neighbor, tangent: next.v, mass },
      });
  }
  return measures.length ? { measures } : { unresolved: true };
}

// At a jump of the external lamp forcing both one-sided values can enter
// the edge limit. Test strictly interior/exterior cones. Retain an interval
// for tangency or an unresolved curved silhouette.
export function remoteLampVisibility(field, owner, p, atom) {
  const d = sub(field.pose.lightPosition, p),
    scale = 1 + Math.hypot(...p) + Math.hypot(...field.pose.lightPosition);
  const eps = 64 * Number.EPSILON * scale,
    sides = atom.planes.map((m) => dot(m, d));
  if (sides.some((v) => v < -eps)) return [false, false];
  let certain = sides.every((v) => v > eps);
  function classify(cones) {
    let boundary = false;
    for (const planes of cones) {
      const ds = planes.map((pl) => dot(pl.normal, sub(p, pl.origin)));
      if (ds.every((x) => x > eps)) return 1;
      if (ds.every((x) => x >= -eps)) boundary = true;
    }
    return boundary ? 0 : -1;
  }
  for (const [i, object] of field.lampCones.entries()) {
    if (i === owner || atom.owners.includes(i)) continue;
    if (classify(object.inner) === 1) return [false, false];
    if (classify(object.outer) !== -1) certain = false;
  }
  return [certain, true];
}

// A tangent-cone destination is a measure on approach direction at the same
// vertex. The radial source coordinate has already been integrated to infinity.
// Stereographic coordinates along facets factor out exactly the Mellin
// singularity of their common edge. Both returned terms are densities in dy.
function angularEdge(receiver, destination, u) {
  const e = receiver.rays.find((a) => destination.rays.some((b) => a.every((v, i) => v === b[i])));
  if (!e) return null;
  const half = (v) => Math.hypot(...cross(e, v)) / (Math.hypot(...v) + dot(e, v));
  const x = half(u),
    cos = -dot(receiver.normal, destination.normal);
  const sin2 = Math.hypot(...cross(receiver.normal, destination.normal)) ** 2;
  return (v) => {
    const y = half(v),
      D = (x - y) ** 2 + 2 * (1 - cos) * x * y;
    if (!(D > 0)) return null;
    const xy = x * y,
      shift = 2 * cos * xy + xy * xy;
    const angle = 2 * Math.atan2(Math.sqrt(D), Math.sqrt(1 + shift));
    const defect =
      angle < 0.01
        ? (angle ** 3 * (-2 / 3 + angle ** 2 * (2 / 15 - (4 * angle ** 2) / 315))) / Math.PI
        : (Math.sin(angle) * Math.cos(angle) - angle) / Math.PI;
    const logScale = 2 * Math.log1p(x * x) + Math.log1p(y * y) - 1.5 * Math.log1p(shift);
    const singular = (sin2 * xy) / (2 * D ** 1.5);
    return { x, y, singular, regular: singular * (Math.expm1(logScale) + Math.exp(logScale) * defect) };
  };
}
export function vertexDirections(cone, owner, approach) {
  if (!approach || !Math.hypot(...approach)) return null;
  const u = unit(approach),
    receiver = cone.find((f) => f.owner === owner);
  if (
    Math.abs(dot(receiver.normal, u)) > 1e-12 ||
    cone.some((f) => f !== receiver && dot(f.normal, u) <= 1e-12)
  )
    return null;
  return cone
    .filter((f) => f !== receiver)
    .map((f) => {
      const triangle = [u.map((x) => -x), ...f.rays];
      let mass = 0;
      for (let i = 0; i < 3; i++) {
        const a = triangle[i],
          b = triangle[(i + 1) % 3],
          ax = cross(a, b),
          s = Math.hypot(...ax);
        if (s) mass += (dot(receiver.normal, ax) * Math.atan2(s, dot(a, b))) / s;
      }
      return {
        owner: f.owner,
        normal: f.normal,
        rays: f.rays,
        mass: Math.abs(mass) / (2 * Math.PI),
        edgeFactor: angularEdge(receiver, f, u),
        density(v) {
          const dir = unit(v);
          if (Math.abs(dot(f.normal, dir)) > 1e-12 || cone.some((side) => dot(side.normal, dir) < -1e-12))
            return 0;
          const a = dot(receiver.normal, dir) * dot(f.normal, u);
          if (a <= 0) return 0;
          const s = Math.hypot(...cross(u, dir)),
            c = dot(u, dir);
          // For nearly opposite rays the expression has a finite limit 1/3.
          const radial =
            c < 0 && s < 1e-3
              ? 1 / 3 + (s * s) / 10 + (3 * s ** 4) / 56
              : (Math.atan2(s, -c) / s + c) / (2 * s * s);
          return (a * radial) / Math.PI;
        },
      };
    });
}

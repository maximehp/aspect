// A vertical Lambertian receiver very near a horizontal lit carrier has a
// regular angular measure even when its inverse-square area kernel is large.
// Integrate the projected solid angle of its forward half disk in closed form.
import { dot, sub, cross, at } from '../../src/mixed/geometry.js';
import { returnMomentBound } from './aperture-return-moments.mjs';
import { affineEmitter } from './aperture-floor-return.mjs';
import { paneTransmission } from '../../src/optical-operations.js';
function vertices(box) {
  return Array.from({ length: 8 }, (_, j) => box.map((v, k) => v[(j >> k) & 1]));
}
function separates(points, shape, n, work) {
  const l = Math.hypot(...n);
  if (l < 1e-12) return false;
  work.axes++;
  const axis = n.map((v) => v / l),
    height = dot(shape.center, axis);
  let low, high;
  if (shape.vertices) {
    const z = shape.vertices.map((p) => dot(p, axis));
    low = Math.min(...z);
    high = Math.max(...z);
  } else {
    const r = shape.fillet ?? shape.radius;
    if (!r) return false;
    const h =
      r + (shape.axes ?? []).reduce((s, a, k) => s + (shape.halfSize[k] - r) * Math.abs(dot(a, axis)), 0);
    low = height - h;
    high = height + h;
  }
  const z = points.map((p) => dot(p, axis));
  return Math.max(...z) < low - 1e-8 || Math.min(...z) > high + 1e-8;
}
function outside(points, s, work) {
  const axes =
    s.axes ??
    (s.vertices
      ? [s.n, s.u, s.v]
      : [
          [1, 0, 0],
          [0, 1, 0],
          [0, 0, 1],
        ]);
  for (const a of axes) if (separates(points, s, a, work)) return true;
  for (let i = 0; i < points.length; i++)
    for (let j = 0; j < i; j++) {
      const u = sub(points[i], points[j]);
      for (const a of axes) if (separates(points, s, cross(u, a), work)) return true;
      for (let k = 0; k < j; k++)
        if (separates(points, s, cross(u, sub(points[k], points[j])), work)) return true;
    }
  return false;
}
export function prepareNearFloorReturn({
  g,
  lamp,
  gate,
  floor,
  receiver,
  floorSide,
  receiverSide,
  receiverBox,
  axis,
  travel,
  radius,
}) {
  const start = performance.now(),
    stats = { axes: 0, possible: [], ms: 0 };
  const decline = (reason) => ({ reason, stats: { ...stats, ms: performance.now() - start } });
  if (
    !affineEmitter(lamp) ||
    ![gate, floor, receiver].every((s) => s?.sides) ||
    !travel.every(Number.isFinite) ||
    travel[0] > travel[1] ||
    !receiverBox.every(([lo, hi]) => Number.isFinite(lo) && Number.isFinite(hi) && lo <= hi)
  )
    return;
  const n = floor.n.map((x) => x * (floorSide ? -1 : 1)),
    nr = receiver.n.map((x) => x * (receiverSide ? -1 : 1)),
    ac = n.findIndex((x) => Math.abs(x) === 1),
    front = nr.findIndex((x) => Math.abs(x) === 1);
  if (
    ac < 0 ||
    front < 0 ||
    n.some((v, k) => k !== ac && v !== 0) ||
    nr.some((v, k) => k !== front && v !== 0) ||
    ac === front ||
    !(radius > 0) ||
    gate.m.kind !== 'thinGlass' ||
    [floor, receiver].some((s) => s.m.kind !== 'diffuse' || s.profile)
  )
    return;
  const box = receiverBox.map(([l, h], k) =>
    k === ac
      ? [floor.center[k], floor.center[k]]
      : k === front
        ? [l + Math.min(0, nr[k] * radius), h + Math.max(0, nr[k] * radius)]
        : [l - radius, h + radius],
  );
  const floorPoints = vertices(box),
    positions = vertices(receiverBox);
  if (
    receiverBox[front].some((v) => v !== receiver.center[front]) ||
    positions.some((p) => receiver.sides.some((a, k) => dot(sub(p, receiver.vertices[k]), a) < 0))
  )
    return;
  if (floorPoints.some((p) => floor.sides.some((a, k) => dot(sub(p, floor.vertices[k]), a) < 0))) return;
  const sun = lamp.vertices.flatMap((p) => travel.map((t) => at(p, axis, t))),
    height = positions.map((p) => dot(n, sub(p, floor.center)));
  if (Math.min(...height) <= 0 || radius < Math.max(...height)) return;
  const exterior = sun.map((p) => dot(sub(p, gate.center), gate.n));
  const interior = [...floorPoints, ...positions].map((p) => dot(sub(p, gate.center), gate.n));
  if (
    !(
      (Math.min(...exterior) > 1e-8 && Math.max(...interior) < -1e-8) ||
      (Math.max(...exterior) < -1e-8 && Math.min(...interior) > 1e-8)
    )
  )
    return;

  for (const p of floorPoints)
    for (const q of sun) {
      const d = sub(q, p),
        t = dot(sub(gate.center, p), gate.n) / dot(d, gate.n);
      if (!(t > 0 && t < 1)) return;
      const x = at(p, d, t);
      if (gate.sides.some((a, k) => dot(a, sub(x, gate.vertices[k])) < 1e-8))
        return decline('pencil crosses the finite gate');
    }
  const behind = (s) => s.vertices && s.vertices.every((p) => dot(nr, sub(p, receiver.center)) <= 0);
  const inFront =
    sun.every((q) => dot(nr, sub(q, receiver.center)) > 1e-8) &&
    floorPoints.every((p) => dot(nr, sub(p, receiver.center)) >= 0);
  const lightHull = [...floorPoints, ...sun],
    outHull = [...floorPoints, ...positions];
  for (const s of g.shapes) {
    if (s === floor) continue;
    if (s !== gate && s !== lamp && !(inFront && behind(s)) && !outside(lightHull, s, stats))
      stats.possible.push(s.index);
    if (s !== receiver && !behind(s) && !outside(outHull, s, stats)) stats.possible.push(s.index);
  }
  if (stats.possible.length) return decline('the swept pencil may meet another boundary');
  // The clear incident and outgoing hulls exclude the solids. Bound the
  // homogeneous attenuation along the inside gate-floor and floor-eye legs.
  const air = [0, 0, 0];
  for (const r of g.regions) {
    if (r.ball || r.facets) {
      const v = r.facets ? r.facets.flatMap((f) => f.vertices) : null;
      const proxy = v
        ? { vertices: v, center: r.center, n: [1, 0, 0], u: [0, 1, 0], v: [0, 0, 1] }
        : { radius: Math.max(...r.half), center: r.center };
      if (!outside(lightHull, proxy, stats) || !outside(outHull, proxy, stats))
        return decline('possible solid volume');
    } else {
      const low = r.center.map((v, k) => v - r.half[k]),
        high = r.center.map((v, k) => v + r.half[k]);
      if (
        ![...floorPoints, ...positions].every((p) => p.every((v, k) => v >= low[k] && v <= high[k])) ||
        !gate.vertices.every((p) => p.every((v, k) => v >= low[k] - 1e-13 && v <= high[k] + 1e-13)) ||
        !gate.n.some(
          (v, k) =>
            Math.abs(v) === 1 &&
            ((gate.center[k] === low[k] && sun.every((p) => p[k] < low[k])) ||
              (gate.center[k] === high[k] && sun.every((p) => p[k] > high[k]))),
        )
      )
        return;
      r.sigma.forEach((s, k) => (air[k] += s));
    }
  }
  const ds = sun.flatMap((q) => floorPoints.map((p) => sub(q, p))),
    range = (n) => {
      const z = ds.map((d) => dot(d, n));
      return [Math.min(...z) - 1e-9, Math.max(...z) + 1e-9];
    };
  const lengths = ds[0].map((_, k) => range([0, 1, 2].map((i) => Number(i === k))));
  const L = [
    Math.hypot(...lengths.map(([a, b]) => (a * b <= 0 ? 0 : Math.min(Math.abs(a), Math.abs(b))))) - 1e-9,
    Math.hypot(...lengths.map(([a, b]) => Math.max(Math.abs(a), Math.abs(b)))) + 1e-9,
  ];
  const emit = range(lamp.n.map((v) => -v)),
    floorCos = range(n),
    gn = range(gate.n);
  if (emit[0] <= 0 || floorCos[0] <= 0 || gn[0] * gn[1] <= 0) return;
  const cos = [Math.min(...gn.map(Math.abs)) / L[1], Math.min(1, Math.max(...gn.map(Math.abs)) / L[0])];
  // Conservative interval Fresnel bound. Neither polarization alone is
  // monotone through Brewster incidence.
  const ior = gate.m.ior;
  if (!(ior >= 1)) return;
  const ct = cos.map((c) => Math.sqrt(Math.max(0, 1 - (1 - c * c) / (ior * ior))));
  const reflect = (a, b) => {
    const ratios = [(a[0] - b[1]) / (a[0] + b[1]), (a[1] - b[0]) / (a[1] + b[0])];
    return [
      ratios[0] * ratios[1] <= 0 ? 0 : Math.min(...ratios.map((v) => v * v)),
      Math.max(...ratios.map((v) => v * v)),
    ];
  };
  const rs = reflect(
      cos,
      ct.map((v) => v * ior),
    ),
    rp = reflect(
      cos.map((v) => v * ior),
      ct,
    );
  const T = [1, 0].map((i) => {
    const R = (rs[i] + rp[i]) / 2;
    return (1 - R) / (1 + R);
  });
  const offsets = floorPoints.map((p) => Math.abs(dot(sub(p, gate.center), gate.n)));
  const length = [Math.min(...offsets) / cos[1], Math.max(...offsets) / cos[0]];
  const area =
    Math.hypot(...cross(sub(lamp.vertices[1], lamp.vertices[0]), sub(lamp.vertices[3], lamp.vertices[0]))) /
    Math.PI;
  const scale = floor.m.color.map((v, k) => v * receiver.m.color[k] * gate.m.transmittance[k] * area);
  // The distance from the finite source to every point of the carrier is
  // at least this plane separation. Both projected cosines and all passive
  // losses are at most one. This includes the rest of the straight sun-floor
  // contribution when it misses the certified gate pencil.
  const lampHeight = Math.min(...sun.map((q) => dot(sub(q, floor.center), n))) - 1e-8;
  if (!(lampHeight > 0)) return;
  const outsideUnit = floor.m.color.map(
    (v, k) => ((v * receiver.m.color[k] * area) / lampHeight ** 2) * (1 + 1e-10),
  );
  const floorBounds = scale.map((z, k) => [
    ((z * emit[0] * floorCos[0]) / L[1] ** 4) * T[0] * Math.exp(-air[k] * length[1]) * (1 - 1e-8),
    ((z * emit[1] * floorCos[1]) / L[0] ** 4) * T[1] * Math.exp(-air[k] * length[0]) * (1 + 1e-8),
  ]);
  const error = returnMomentBound({
    lamp,
    gate,
    axis,
    travel,
    normal: n,
    air,
    area,
    unit: scale.map((v) => v / area),
    near: { box, radius, length: Math.hypot(Math.max(...height), radius) + 1e-9 },
  });
  stats.ms = performance.now() - start;
  return {
    stats,
    floorBounds,
    box,
    read(r, t) {
      if (
        !Number.isFinite(t) ||
        t < travel[0] ||
        t > travel[1] ||
        r.some((v, k) => !Number.isFinite(v) || v < receiverBox[k][0] || v > receiverBox[k][1])
      )
        return;
      const h = dot(sub(r, floor.center), n),
        angle = Math.atan(h / radius);
      const outside = (angle + (h * radius) / (h * h + radius * radius)) / Math.PI,
        disk = 0.5 - outside;
      const meanX =
        (h * (Math.log1p((radius / h) ** 2) + (h * h) / (h * h + radius * radius) - 1)) / (4 * disk);
      const meanLength =
        (2 * h * (Math.asinh(radius / h) - radius / Math.hypot(radius, h))) / (Math.PI * disk);
      const p = at(at(r, n, -h), nr, meanX),
        d = sub(at(lamp.center, axis, t), p),
        l = Math.hypot(...d),
        c = Math.abs(dot(gate.n, d)) / l;
      const attenuation = Math.abs(dot(sub(gate.center, p), gate.n)) / c;
      const interval = floorBounds.map(([a, b], k) => [
        a * disk * Math.exp(-air[k] * Math.hypot(radius, h)) * lamp.le[k],
        b * disk * lamp.le[k],
      ]);
      const estimate = scale.map((v, k) =>
        Math.min(
          interval[k][1],
          Math.max(
            interval[k][0],
            disk *
              (((v * dot(n, d) * -dot(lamp.n, d)) / l ** 4) *
                paneTransmission(c, ior) *
                Math.exp(-air[k] * (attenuation + meanLength)) +
                (error?.[k].center ?? 0)) *
              lamp.le[k],
          ),
        ),
      );
      if (error)
        for (let k = 0; k < 3; k++) {
          const e = error[k].radius * disk * lamp.le[k];
          interval[k][0] = Math.max(interval[k][0], estimate[k] - e);
          interval[k][1] = Math.min(interval[k][1], estimate[k] + e);
        }
      return {
        disk,
        outside,
        outsideUpper: outsideUnit.map((v, k) => v * lamp.le[k] * outside),
        meanX,
        meanLength,
        interval,
        estimate,
      };
    },
  };
}

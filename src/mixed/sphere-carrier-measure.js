// Integrate the physical azimuth analytically. Each half-plane condition on
// the line is constant plus a first angular harmonic. An impact band and a
// finite receiver box widen its threshold, not the number of viewing paths.
import { at, cross, dot, frame, sub, unit, scale } from './geometry.js';
const tau = 2 * Math.PI,
  pad = 2e-10,
  mag = (v) => Math.hypot(...v),
  full = [[0, tau]];
export function intersect(a, b) {
  const out = [];
  for (const [lo, hi] of a)
    for (const [l, h] of b)
      if (Math.min(hi, h) > Math.max(lo, l)) out.push([Math.max(lo, l), Math.min(hi, h)]);
  return out;
}
export function remove(a, b) {
  for (const [l, h] of b)
    a = a.flatMap(([lo, hi]) =>
      h <= lo || l >= hi
        ? [[lo, hi]]
        : [
            [lo, Math.min(hi, l)],
            [Math.max(lo, h), hi],
          ].filter(([x, y]) => x < y),
    );
  return a;
}
// Accepted arcs of k + x cos(phi) + y sin(phi) >= 0.
export function arcs(k, x, y, upper) {
  const r = Math.hypot(x, y),
    tol = 2e-12 * (1 + r + Math.abs(k));
  k += upper ? tol : -tol;
  if (k >= r) return full;
  if (k <= -r) return [];
  const mid = (Math.atan2(y, x) + tau) % tau,
    half = Math.acos(-k / r) + (upper ? 1 : -1) * 2e-12;
  if (half <= 0) return [];
  const l = mid - half,
    h = mid + half;
  return l < 0
    ? [
        [0, h],
        [l + tau, tau],
      ]
    : h > tau
      ? [
          [0, h - tau],
          [l, tau],
        ]
      : [[l, h]];
}
const bracket = (v, z) => [Math.min(v, z), Math.max(v, z)];
export function fresnelBand(lo, hi, ior) {
  const cos = [Math.max(0, Math.cos(hi) - pad), Math.min(1, Math.cos(lo) + pad)];
  const t = [lo, hi].map((a) => Math.sqrt(1 - (Math.sin(a) / ior) ** 2)).reverse();
  function square(a, b) {
    const low = (a[0] - b[1]) / (a[0] + b[1]),
      high = (a[1] - b[0]) / (a[1] + b[0]);
    return [low <= 0 && high >= 0 ? 0 : Math.min(low * low, high * high), Math.max(low * low, high * high)];
  }
  const s = square(
      cos,
      t.map((v) => v * ior),
    ),
    p = square(
      cos.map((v) => v * ior),
      t,
    );
  return { R: [Math.max(0, (s[0] + p[0]) / 2 - pad), Math.min(1, (s[1] + p[1]) / 2 + pad)], ct: t };
}
export function approach(data, receiver, points) {
  let clear = true;
  const { C, R, g, ball } = data,
    box = C.map((v, k) => [
      Math.min(v - R, ...points.map((p) => p[k])),
      Math.max(v + R, ...points.map((p) => p[k])),
    ]);
  const eyes = Array.from({ length: 8 }, (_, i) => C.map((v, k) => v + ((i >> k) & 1 ? R : -R)));
  for (const s of g.shapes) {
    if (s === receiver || s === ball) continue;
    const e = s.vertices
      ? s.center.map((_, k) =>
          bracket(Math.min(...s.vertices.map((p) => p[k])), Math.max(...s.vertices.map((p) => p[k]))),
        )
      : s.center.map((v, k) => [s.bounds?.min[k] ?? v - s.radius, s.bounds?.max[k] ?? v + s.radius]);
    if (e.some(([l, h], k) => l > box[k][1] + pad || h < box[k][0] - pad)) continue;
    if (s.vertices) {
      const hs = points.map((p) => dot(sub(p, s.center), s.n)),
        H = dot(sub(C, s.center), s.n);
      if ((Math.min(...hs) > pad && H - R > pad) || (Math.max(...hs) < -pad && H + R < -pad)) continue;
      if ((Math.min(...hs) > pad && H + R < -pad) || (Math.max(...hs) < -pad && H - R > pad)) {
        if (
          points.every((p) =>
            eyes.every((q) => {
              const ray = sub(q, p),
                v = at(p, ray, -dot(s.n, sub(p, s.center)) / dot(s.n, ray));
              return s.sides.every((n, j) => dot(n, sub(v, s.vertices[j])) > pad);
            }),
          )
        )
          return 'blocked';
      }
    }
    clear = false;
  }
  return clear ? 'clear' : 'partial';
}
export function bindSphereCap(
  data,
  receiver,
  side,
  box,
  { impactBands = 32, tailTolerance = 1e-8, maxPredicates = 4e6, passiveBound = false } = {},
) {
  const start = performance.now(),
    { C, R, ball, N, contacts, blockers, pieces, sigma, incident, floor } = data;
  if (
    !receiver?.vertices ||
    receiver.m.kind !== 'diffuse' ||
    ![0, 1].includes(side) ||
    !box ||
    box.length !== 3 ||
    !box.every((v) => v.length === 2 && v.every(Number.isFinite) && v[1] >= v[0]) ||
    !Number.isInteger(impactBands) ||
    impactBands < 1 ||
    impactBands > 512 ||
    !(tailTolerance > 0) ||
    !(maxPredicates > 0)
  )
    return;
  const n = scale(receiver.n, side ? -1 : 1),
    pts = Array.from({ length: 8 }, (_, i) => box.map((v, k) => v[(i >> k) & 1]));
  if (
    !pts.every(
      (p) =>
        Math.abs(dot(n, sub(p, receiver.center))) < 1e-12 &&
        receiver.sides.every((e, j) => dot(e, sub(p, receiver.vertices[j])) >= -1e-12),
    )
  )
    return;
  if (
    !incident.air.every((a) =>
      pts.every((p) => p.every((x, k) => Math.abs(x - a.center[k]) <= a.half[k] + 1e-13)),
    )
  )
    return;
  const middle = box.map(([l, h]) => (l + h) / 2),
    D = mag(sub(C, middle)),
    span = mag(sub(middle, pts[0])) + pad,
    Dlo = D - span,
    Dhi = D + span;
  const stats = {
    impactBands: passiveBound ? 0 : impactBands,
    orbitBands: 0,
    predicates: 0,
    arcs: 0,
    remainderBands: 0,
    workLimited: 0,
  };
  const higher = [
      [0, 0, 0],
      [0, 0, 0],
    ],
    byOrder = [];
  const total = [
      [0, 0, 0],
      [0, 0, 0],
    ],
    tail = [0, 0, 0];
  const status =
    Math.max(...pts.map((p) => dot(n, sub(C, p)))) + R < -pad ? 'blocked' : approach(data, receiver, pts);
  function result() {
    stats.ms = performance.now() - start;
    const domain = box.map((b) => b.slice());
    return {
      status,
      stats,
      unit: total,
      higher,
      byOrder,
      tail,
      read(p, t, rgb) {
        if (
          p?.length !== 3 ||
          !p.every((v, k) => v >= domain[k][0] && v <= domain[k][1]) ||
          !Number.isFinite(t) ||
          t < incident.travel[0] ||
          t > incident.travel[1] ||
          rgb?.length !== 3 ||
          !rgb.every((x) => Number.isFinite(x) && x >= 0)
        )
          return;
        return total.map((c) => c.map((x, k) => x * rgb[k]));
      },
    };
  }
  if (status === 'blocked') return result();
  if (Dlo <= R) return;
  if (passiveBound) {
    if (!incident.direct) return;
    // All optical orders combined carry at most unit incident radiance
    // through a passive sphere. Its projected apparent area bounds the
    // entire cap. Reciprocal finite-exit and tail measures tighten this
    // bound downstream without entering the incidence-band verifier.
    const s2 = (R / Dlo) ** 2,
      area = Math.min(1, (2 * s2) / (1 + Math.sqrt(1 - s2)));
    for (let k = 0; k < 3; k++)
      total[1][k] = area * receiver.m.color[k] * incident.direct.unitRange[1][k] * (1 + pad);
    return result();
  }
  const v = unit(sub(C, middle)),
    [u, z] = frame(v),
    mu = cross(v, u),
    mz = cross(v, z),
    axisError = (2 * span) / Dlo + pad;
  const floorMax = Math.max(...floor.vertices.map((p) => mag(sub(p, C)))) + R;
  const far = pieces
    .map((b) => b[1].reduce((a, s) => a.map((x, k) => Math.max(x, s.value[k])), [0, 0, 0]))
    .reduce((a, b) => a.map((v, k) => v + b[k]), [0, 0, 0]);
  const attenuation = [Dhi + R + floorMax, Math.max(0, Dlo - R + data.H - R)].map((L) =>
    sigma.map((s) => Math.exp(-s * L)),
  );
  function project(e) {
    return {
      dv: dot(e.d, v),
      du: dot(e.d, u),
      dz: dot(e.d, z),
      mu: dot(e.m, mu),
      mz: dot(e.m, mz),
      nd: mag(e.d),
      nm: mag(e.m),
    };
  }
  const support = pieces.map((b) => b.map((ps) => ps.map((p) => ({ ...p, edges: p.edges.map(project) }))));
  const sheets = blockers.map((b) => ({ ...b, edges: b.edges.map(project) }));
  const horizon = project(data.upperPlane);
  const aG = [dot(n, v), dot(n, u), dot(n, z)];
  for (let j = 0; j < impactBands; j++) {
    const lo = (Math.PI * 0.5 * j) / impactBands,
      hi = (Math.PI * 0.5 * (j + 1)) / impactBands,
      a = (lo + hi) * 0.5,
      b = Math.sin(a),
      bLo = Math.sin(lo),
      bHi = Math.sin(hi);
    const dt = bHi * bHi - bLo * bLo,
      theta = Math.asin((R * b) / D),
      th = [Math.asin((R * bLo) / Dhi), Math.asin((R * bHi) / Dlo)];
    const angleErr = Math.max(theta - th[0], th[1] - theta) + pad,
      bErr = Math.max(b - bLo, bHi - b) + pad;
    const tan = Math.tan(theta),
      tg = Math.tan(th[1]),
      cosErr = axisError * (1 + tg) + Math.max(tg - tan, tan - Math.tan(th[0])) + pad;
    const rot = Math.PI - 2 * Math.asin(b / ball.m.ior),
      rotErr =
        2 *
          Math.max(
            Math.asin(bHi / ball.m.ior) - Math.asin(b / ball.m.ior),
            Math.asin(b / ball.m.ior) - Math.asin(bLo / ball.m.ior),
          ) +
        pad;
    const { R: fr, ct } = fresnelBand(lo, hi, ball.m.ior),
      loss = ct.map((c) => ball.region.sigma.map((s) => Math.exp(-2 * R * c * s))).reverse();
    const factor = [dt * (R / Dhi) ** 2, dt * (R / Dlo) ** 2],
      peak = Math.min(1 / Math.cos(th[1]), Math.max(0, aG[0] + axisError) + tg);
    let clear = full;
    for (const c of contacts) {
      const w = sub(c.point, C),
        r = c.collar + mag(w) * axisError;
      const x = dot(w, mu),
        y = dot(w, mz);
      clear = remove(clear, intersect(arcs(r, x, y, true), arcs(r, -x, -y, true)));
    }
    for (let k = 0; ; k++) {
      const rest = far.map(
        (f, i) =>
          factor[1] *
          peak *
          f *
          receiver.m.color[i] *
          attenuation[1][i] *
          (k === 0 ? 1 : (1 - fr[0]) * Math.min(1, (fr[1] * loss[1][i]) ** (k - 1))),
      );
      if (stats.predicates >= maxPredicates || (k > 0 && Math.max(...rest) <= tailTolerance * dt)) {
        for (let i = 0; i < 3; i++) {
          tail[i] += rest[i];
          total[1][i] += rest[i];
          higher[1][i] += rest[i];
        }
        stats.remainderBands++;
        if (stats.predicates >= maxPredicates) stats.workLimited++;
        break;
      }
      stats.orbitBands++;
      const normal = theta + Math.PI - a - k * rot,
        dir = normal - a,
        dx = Math.cos(dir),
        du = Math.sin(dir);
      const error = angleErr + (hi - lo) + k * rotErr + axisError + pad,
        ne = error;
      function event(e, upper) {
        stats.predicates++;
        const margin = e.nd * error + R * e.nm * (bErr + b * axisError) + pad * (1 + e.nd + e.nm * R);
        return arcs(
          dx * e.dv + (upper ? margin : -margin),
          du * e.du - R * b * e.mu,
          du * e.dz - R * b * e.mz,
          upper,
        );
      }
      const gains = [0, 1].map((side) =>
        far.map((_, i) =>
          k === 0 ? fr[side] : (1 - fr[1 - side]) ** 2 * loss[side][i] ** k * fr[side] ** (k - 1),
        ),
      );
      for (const upper of [false, true]) {
        if (!upper && status !== 'clear') continue;
        const idx = Number(upper);
        let allowed = intersect(upper ? full : clear, event(horizon, upper));
        for (const sheet of sheets) {
          if (!allowed.length) break;
          const normalError = R * ne + pad,
            s = !upper;
          let covered = intersect(
            allowed,
            arcs(
              sheet.height + R * Math.cos(normal) * dot(sheet.n, v) + (s ? normalError : -normalError),
              R * Math.sin(normal) * dot(sheet.n, u),
              R * Math.sin(normal) * dot(sheet.n, z),
              s,
            ),
          );
          for (const e of sheet.edges) {
            if (!covered.length) break;
            covered = intersect(covered, event(e, s));
          }
          allowed = remove(allowed, covered);
        }
        if (!allowed.length) continue;
        allowed = intersect(
          allowed,
          arcs(aG[0] + (upper ? cosErr : -cosErr), tan * aG[1], tan * aG[2], upper),
        );
        for (const band of support) {
          const sum = [0, 0, 0],
            ceiling = [0, 0, 0];
          for (const poly of band[idx]) {
            if (!upper && poly.thin) continue;
            for (let i = 0; i < 3; i++) ceiling[i] = Math.max(ceiling[i], poly.value[i]);
            let lit = allowed;
            for (const e of poly.edges) {
              lit = intersect(lit, event(e, upper));
              if (!lit.length) break;
            }
            let weight = 0;
            stats.arcs += lit.length;
            for (const [l, h] of lit)
              weight += Math.max(
                0,
                ((aG[0] + (upper ? cosErr : -cosErr)) * (h - l) +
                  tan * (aG[1] * (Math.sin(h) - Math.sin(l)) + aG[2] * (Math.cos(l) - Math.cos(h)))) /
                  tau +
                  (upper ? pad : -pad),
              );
            for (let i = 0; i < 3; i++) sum[i] += poly.value[i] * weight;
          }
          for (let i = 0; i < 3; i++) {
            const energy =
              factor[idx] *
              gains[idx][i] *
              attenuation[idx][i] *
              receiver.m.color[i] *
              Math.min(sum[i], peak * ceiling[i]);
            total[idx][i] += energy;
            if (k) higher[idx][i] += energy;
            if (idx) {
              const order = (byOrder[k] ??= [0, 0, 0]);
              order[i] += energy;
            }
          }
        }
      }
    }
  }
  higher.forEach((s, j) => s.forEach((v, i) => (s[i] = Math.max(0, v * (j ? 1 + 1e-8 : 1 - 1e-8)))));
  total.forEach((s, j) => s.forEach((v, i) => (s[i] = Math.max(0, v * (j ? 1 + 1e-8 : 1 - 1e-8)))));
  return result();
}

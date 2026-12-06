// Upper measure of the single-scattered finite source along a chord or a
// whole pencil. A projected core of a convex rounded solid blocks the
// entire emitter if it blocks all four source vertices. Charge the rest
// of the support, including every ambiguous cap and partially lit interval.
import { at, add, sub, scale, dot, cross, unit } from './geometry.js';
import { movingApertureSupport } from './moving-aperture-support.js';
const mag = (v) => Math.hypot(...v),
  eps = 2e-8;
function rectSupport(box, n) {
  return n.reduce((s, x, k) => s + x * box[k][x >= 0 ? 1 : 0], 0);
}
function interval(planes, a, b, stats) {
  let l = 0,
    h = 1;
  for (const plane of planes) {
    stats.planeTests++;
    const start = a(plane.n) + plane.c,
      end = b(plane.n) + plane.c;
    if (start < 0 && end < 0) return;
    if (start < 0) l = Math.max(l, start / (start - end));
    else if (end < 0) h = Math.min(h, start / (start - end));
    if (l >= h) return;
  }
  return [l, h];
}
export function finiteSunAir(g, floor, gate, lamp, axis, travel) {
  const aperture = movingApertureSupport(floor, gate, lamp, axis, travel);
  if (!aperture || gate.m.kind !== 'thinGlass' || !lamp.le) return;
  const A = scale(gate.n, Math.sign(dot(gate.n, sub(lamp.center, floor.center)))),
    B = scale(floor.n, Math.sign(dot(floor.n, sub(lamp.center, floor.center)))),
    Z = cross(A, B);
  if (Math.abs(dot(A, B)) > 1e-12) return;
  const region = g.regions.filter((a) => !a.ball && !a.facets);
  const slats = [];
  for (const s of g.shapes) {
    if (s.m.kind !== 'diffuse' || !s.fillet) continue;
    const i = s.axes.findIndex((n) => Math.abs(dot(n, Z)) >= 1 - 1e-15);
    if (i < 0) continue;
    const rr = s.fillet,
      ax = s.axes.map((v, k) => scale(v, s.halfSize[k] - rr)).filter((_, k) => i !== k);
    const corners = [-1, 1].flatMap((j) => [-1, 1].map((k) => at(at(s.center, ax[0], j), ax[1], k)));
    const depth = corners.map((p) => dot(p, A)),
      width = s.halfSize[i] - rr;
    slats.push({
      corners,
      rr,
      lo: Math.min(...depth) - rr,
      hi: Math.max(...depth) + rr,
      z: [dot(s.center, Z) - width, dot(s.center, Z) + width],
    });
  }
  const area = mag(cross(sub(lamp.vertices[1], lamp.vertices[0]), sub(lamp.vertices[3], lamp.vertices[0])));
  const scatter = [0, 1, 2].map((k) => region.reduce((s, a) => s + a.scattering[k], 0));
  const sigma = [0, 1, 2].map((k) => region.reduce((s, a) => s + a.sigma[k], 0));
  // If every q--b chord cuts the open ball, b lies in its opaque
  // geometric shadow from q. That shadow, {(1+s)v-s*q | v in ball,
  // s>=0}, is convex and contains the ball. Thus the entire air segment
  // to any visible point on the ball is dark in *straight* sunlight.
  // The plane section of endpoint pencils is contained in the convex
  // hull of the vertex intersections (positive perspective weights).
  function eclipse(box, ball, sourcePoints) {
    const r = ball?.radius;
    if (
      !(r > eps && ball.m.kind === 'dielectric' && ball.m.ior > 1) ||
      box?.length !== 3 ||
      !box.every((v) => v?.length === 2 && v.every(Number.isFinite) && v[0] <= v[1])
    )
      return;
    if (mag(box.map(([l, h], k) => Math.max(0, l - ball.center[k], ball.center[k] - h))) <= r + eps) return;
    const axis = unit(sub(sourcePoints[0], ball.center));
    const pts = Array.from({ length: 8 }, (_, i) => box.map((b, k) => b[(i >> k) & 1]));
    let radiusSquared = 0,
      tests = 0;
    for (const p of pts) {
      const d = sub(p, ball.center),
        b = dot(d, axis);
      if (b >= -eps || dot(d, d) <= r * r) return;
      for (const q of sourcePoints) {
        const a = dot(sub(q, ball.center), axis);
        if (a <= eps) return;
        const crossing = at(d, sub(q, p), -b / (a - b));
        radiusSquared = Math.max(radiusSquared, dot(crossing, crossing));
        tests++;
      }
    }
    if (radiusSquared < (r - eps) ** 2)
      return { vertexPairs: tests, maximumRadius: Math.sqrt(radiusSquared), ballRadius: r };
  }
  const black = (certificate) => ({
    upper: [0, 0, 0],
    open: [],
    stats: { planeTests: 0, sphereConeTests: 0, umbraFraction: 1 },
    certificate,
  });
  function bind(t, power = lamp.le) {
    if (
      !(t >= travel[0] && t <= travel[1]) ||
      power?.length !== 3 ||
      !power.every((x) => Number.isFinite(x) && x >= 0)
    )
      return;
    const start = performance.now(),
      support = aperture.bind(t),
      Q = lamp.vertices.map((q) => at(q, axis, t));
    const solids = [];
    let roots = 0;
    for (const s of slats) {
      if (Q.some((q) => dot(A, q) <= s.hi + eps)) continue;
      const rules = [{ n: scale(A, -1), c: s.lo }];
      for (const q of Q) {
        const x = dot(q, A),
          y = dot(q, B),
          z = dot(q, Z);
        let lo = Infinity,
          hi = -Infinity;
        for (const v of s.corners) {
          const a = x - dot(v, A),
            b = y - dot(v, B),
            den = a * a - s.rr * s.rr,
            r = s.rr * Math.sqrt(den + b * b);
          roots++;
          lo = Math.min(lo, (a * b - r) / den);
          hi = Math.max(hi, (a * b + r) / den);
        }
        rules.push({ n: sub(scale(A, lo), B), c: y - lo * x }, { n: sub(B, scale(A, hi)), c: hi * x - y });
        for (const cut of [s.lo, s.hi])
          for (const [i, end] of s.z.entries()) {
            const sign = i ? -1 : 1;
            rules.push({
              n: scale(add(scale(Z, x - cut), scale(A, end - z)), sign),
              c: sign * (cut * z - end * x),
            });
          }
      }
      // Only a strict interior of the certified umbra can subtract mass.
      solids.push(rules.map(({ n, c }) => ({ n, c: c - eps * (1 + mag(n) + Math.abs(c)) })));
    }
    const balls = g.shapes
      .filter((s) => s.radius && s.m.kind === 'dielectric' && s.m.ior > 1)
      .map((s) => ({
        solid: s,
        cones: Q.map((q) => {
          const qc = sub(s.center, q),
            d = mag(qc);
          if (!(d > s.radius + eps)) return;
          return {
            axis: scale(qc, 1 / d),
            span: d,
            tan: s.radius / Math.sqrt((d - s.radius) * (d + s.radius)),
          };
        }),
      }))
      .filter((s) => s.cones.every(Boolean));
    function pencil(aHi, bHi, length, peak, rhoA, rhoB, atDonor = false) {
      const stats = { planeTests: 0, darkIntervals: 0, umbraFraction: 0 };
      // Inputs must be in the room medium on its receiver side of the pane
      // and on or above the floor used for the aperture's slack estimate.
      if (
        Math.max(aHi(A), bHi(A)) > dot(A, gate.center) + eps ||
        Math.max(aHi(scale(B, -1)), bHi(scale(B, -1))) > -dot(B, floor.center) + eps
      )
        return;
      for (const m of region)
        for (let k = 0; k < 3; k++)
          for (const sign of [-1, 1]) {
            const e = [0, 0, 0];
            e[k] = sign;
            if (Math.max(aHi(e), bHi(e)) > sign * m.center[k] + m.half[k] + eps) return;
          }
      const possible = interval(support.halfspaces, aHi, bHi, stats);
      let open = possible ? [possible] : [];
      for (const solid of solids) {
        if (!open.length) break;
        const dark = interval(
          solid,
          (n) => -aHi(scale(n, -1)),
          (n) => -bHi(scale(n, -1)),
          stats,
        );
        if (!dark) continue;
        stats.darkIntervals++;
        open = open.flatMap(([l, h]) =>
          [
            [l, Math.min(h, dark[0])],
            [Math.max(l, dark[1]), h],
          ].filter(([u, v]) => u < v),
        );
      }
      // True sphere self-shadow. Norm of perpendicular displacement is
      // convex on the chord, so the interpolation of the endpoint upper
      // radii bounds it everywhere. All four lamp vertices in the umbra
      // imply the whole emitter is hidden by this strictly convex interface.
      // Transmitted sunlight becomes a distinct, still required input.
      for (const { solid, cones } of balls) {
        let lo = 0,
          hi = 1;
        for (const { axis, span, tan } of cones) {
          const depth = dot(axis, solid.center),
            backA = -aHi(scale(axis, -1)) - depth,
            backB = -bHi(scale(axis, -1)) - depth;
          const crossA = (span + backA) * tan - rhoA(solid, axis),
            crossB = (span + backB) * tan - rhoB(solid, axis);
          for (const [u, v] of [
            [backA - eps, backB - eps],
            [crossA - eps, crossB - eps],
          ]) {
            stats.sphereConeTests = (stats.sphereConeTests ?? 0) + 1;
            if (u < 0 && v < 0) {
              hi = -1;
              break;
            }
            if (u < 0) lo = Math.max(lo, u / (u - v));
            else if (v < 0) hi = Math.min(hi, u / (u - v));
          }
          if (lo >= hi) break;
        }
        if (hi > lo) {
          stats.sphereUmbra = [lo, hi];
          open = open.flatMap(([l, h]) =>
            [
              [l, Math.min(h, lo)],
              [Math.max(l, hi), h],
            ].filter(([u, v]) => u < v),
          );
        }
      }
      const sourceNormal = lamp.n,
        plane = dot(sourceNormal, Q[0]);
      const separation = Math.min(-aHi(scale(sourceNormal, -1)), -bHi(scale(sourceNormal, -1))) - plane - eps;
      if (!(separation > eps)) return;
      const mass = open.reduce((a, [l, h]) => a + h - l, 0);
      stats.umbraFraction = (possible ? possible[1] - possible[0] : 0) - mass;
      const upper = sigma.map((v, k) => {
        const decay = v * (atDonor ? length[1] : length[0]),
          weighted = open.reduce(
            (s, [l, h]) =>
              s +
              Math.exp(decay * (atDonor ? 1 - l : -l)) *
                (decay ? -Math.expm1(-decay * (h - l)) / decay : h - l),
            0,
          );
        return (
          (power[k] *
            area *
            scatter[k] *
            gate.m.transmittance[k] *
            weighted *
            length[1] *
            peak[k] *
            (1 + eps)) /
          (4 * Math.PI * separation ** 2)
        );
      });
      return { upper, possible, open, stats };
    }
    function chord(a, b) {
      const d = mag(sub(b, a)),
        rad = (p) => (s, n) => mag(cross(sub(p, s.center), n));
      return pencil(
        (n) => dot(n, a),
        (n) => dot(n, b),
        [d, d],
        [1, 1, 1],
        rad(a),
        rad(b),
      );
    }
    // Equivalent donor radiance for direct single scattering on exits
    // terminating in a specified planar domain. Multiplication by the
    // ordinary glass gain includes exp(-sigma*L) on the donor leg, so
    // the pencil charges exp(+sigma*(1-u)*L) inside its analytic mass.
    function floorExit(box, ball) {
      if (
        !g.shapes.includes(ball) ||
        !ball?.radius ||
        !Array.isArray(box) ||
        box.length !== 3 ||
        !box.every((v) => v.length === 2 && v.every(Number.isFinite) && v[1] >= v[0])
      )
        return;
      const C = ball.center,
        R = ball.radius;
      const near = mag(box.map(([l, h], k) => Math.max(0, l - C[k], C[k] - h))) - R - eps;
      if (near <= 0) return;
      const far = mag(box.map(([l, h], k) => Math.max(Math.abs(l - C[k]), Math.abs(h - C[k])))) + R + eps;
      const pts = Array.from({ length: 8 }, (_, i) => box.map((v, k) => v[(i >> k) & 1]));
      return pencil(
        (n) => dot(C, n) + R * mag(n),
        (n) => rectSupport(box, n),
        [near, far],
        [1, 1, 1],
        (s, n) => R + mag(cross(sub(C, s.center), n)),
        (s, n) => Math.max(...pts.map((p) => mag(cross(sub(p, s.center), n)))),
        true,
      );
    }
    function toBall(box, ball, albedo, normal) {
      const shadow = eclipse(box, ball, Q);
      if (shadow) return black(shadow);
      const p = box.map(([l, h]) => (l + h) / 2),
        r = ball.radius,
        w = mag(box.map(([l, h]) => (h - l) / 2));
      const to = sub(p, ball.center),
        D = mag(to),
        n = unit(to);
      if (!(D - w > r)) return;
      const rim = Math.max(-1, Math.min(1, (r - w) / D - eps));
      function sphereSupport(v) {
        const length = mag(v),
          cos = dot(v, n) / length;
        return (
          dot(v, ball.center) +
          r *
            length *
            (cos >= rim ? 1 : rim * cos + Math.sqrt(Math.max(0, (1 - rim * rim) * (1 - cos * cos)))) +
          eps * length
        );
      }
      const ratio = r / (D - w),
        angle = Math.asin(ratio) + Math.asin(w / D),
        cos = Math.min(1, Math.max(0, -dot(n, normal) + angle));
      const gain = albedo.map((v) => (v * cos * 2 * ratio * ratio) / (1 + Math.sqrt(1 - ratio * ratio)));
      const points = Array.from({ length: 8 }, (_, i) => box.map((v, k) => v[(i >> k) & 1]));
      const radA = (s, n) => Math.max(...points.map((p) => mag(cross(sub(p, s.center), n))));
      const radB = (s, n) => r + mag(cross(sub(ball.center, s.center), n));
      return pencil((v) => rectSupport(box, v), sphereSupport, [D - w - r, D + w + r], gain, radA, radB);
    }
    return {
      chord,
      floorExit,
      belongsTo: (scene) => scene === g,
      toBall,
      stats: {
        ms: performance.now() - start,
        solids: solids.length,
        sphereCones: balls.length * Q.length,
        roots: roots + balls.length * Q.length,
        planes: solids.reduce((s, r) => s + r.length, 0),
      },
    };
  }
  function spherePencil(box, ball, albedo, normal) {
    const physicalBox = box.map((v) => v.slice());
    const shadow = eclipse(
      physicalBox,
      ball,
      lamp.vertices.flatMap((q) => travel.map((t) => at(q, axis, t))),
    );
    return {
      certificate: shadow,
      at(t, power = lamp.le) {
        if (
          !(t >= travel[0] && t <= travel[1]) ||
          power?.length !== 3 ||
          !power.every((x) => Number.isFinite(x) && x >= 0)
        )
          return;
        return shadow ? black(shadow) : bind(t, power)?.toBall(physicalBox, ball, albedo, normal);
      },
    };
  }
  return { bind, spherePencil, stats: aperture.stats };
}

// One height-dependent response for the entire straight finite-source,
// aperture, diffuse carrier and isotropic (or Lambertian) receiver family.
import { cross, dot, sub, at } from '../../src/mixed/geometry.js';
import { affineEmitter, paneBounds } from './aperture-floor-return.mjs';
import { floorFootprints, unobstructedEmitterBehind } from './floor-footprint.mjs';

const corners = (box) =>
  Array.from(
    new Map(
      Array.from({ length: 8 }, (_, i) => {
        const p = box.map((u, k) => u[(i >> k) & 1]);
        return [p.join(','), p];
      }),
    ).values(),
  );
const range = (z) => [Math.min(...z) - 1e-11, Math.max(...z) + 1e-11];
function distanceBox(ds) {
  const c = ds[0].map((_, k) => range(ds.map((d) => d[k])));
  return [
    Math.hypot(...c.map(([l, h]) => Math.max(0, l, -h))) - 1e-11,
    Math.hypot(...c.map(([l, h]) => Math.max(-l, h))) + 1e-11,
  ];
}
function edgeDistance(p, v, w) {
  const d = sub(w, v),
    q = sub(p, v),
    n = dot(d, d);
  return Math.hypot(
    ...sub(
      q,
      d.map((x) => x * (n ? Math.min(1, Math.max(0, dot(q, d) / n)) : 0)),
    ),
  );
}
// Determinant form of a planar triangle's solid angle. The sign of the
// denominator matters when bounding atan2 close to a half hemisphere.
function solidFraction(vs, p, up, h, upper) {
  const a = (up + 1) % 3,
    b = (up + 2) % 3,
    u = sub(vs[1], vs[0]),
    v = sub(vs[2], vs[0]);
  const area = u[a] * v[b] - u[b] * v[a],
    ray = vs.map((z) => sub(z, p)),
    len = ray.map((z) => Math.hypot(...z));
  const size = 1 + Math.max(...vs.flat().map(Math.abs), ...p.map(Math.abs), ...len);
  const areaError = 128 * Number.EPSILON * size ** 2,
    denomError = 512 * Number.EPSILON * size ** 3;
  const D =
    len[0] * len[1] * len[2] + ray.reduce((z, v, j) => z + dot(v, ray[(j + 1) % 3]) * len[(j + 2) % 3], 0);
  if (Math.abs(D) <= denomError && area <= areaError) return upper ? 0.5 : 0;
  const denominator = D + (upper ? -denomError : denomError);
  // For a negative denominator, atan2 decreases as its numerator grows.
  const enlargeNumerator = denominator >= 0 ? upper : !upper;
  const numerator = h * Math.max(0, area + (enlargeNumerator ? areaError : -areaError));
  return Math.max(0, Math.atan2(numerator, denominator) / (2 * Math.PI) + (upper ? 1 : -1) * 1e-15);
}
export function prepareFloorSource({ g, lamp, gate, floor, axis, travel, sourceBands = 1 }) {
  const start = performance.now();
  if (
    !affineEmitter(lamp) ||
    gate?.m.kind !== 'thinGlass' ||
    floor?.m.kind !== 'diffuse' ||
    floor.profile ||
    !axis?.every(Number.isFinite) ||
    axis.length !== 3 ||
    !travel?.every(Number.isFinite) ||
    travel.length !== 2 ||
    travel[0] > travel[1]
  )
    return;
  if (!Number.isSafeInteger(sourceBands) || sourceBands < 1) return;
  travel = travel.slice();
  const up = floor.n.findIndex((v) => Math.abs(v) === 1);
  if (up < 0 || !floor.vertices.every((p) => p[up] === floor.vertices[0][up])) return;
  const y = floor.vertices[0][up],
    source = lamp.vertices.flatMap((v) => travel.map((t) => at(v, axis, t)));
  if (source.some((v) => v[up] <= y)) return;
  const air = g.regions.filter((r) => !r.ball && !r.facets);
  // Only the interior legs occupy this homogeneous box. Clear straight paths
  // cannot traverse a scattering solid without a boundary interaction.
  const atGate = gate.n.findIndex((v) => Math.abs(v) === 1);
  if (atGate < 0 || !gate.vertices.every((v) => v[atGate] === gate.center[atGate])) return;
  const face = gate.center[atGate],
    sign = Math.sign(source[0][atGate] - face);
  if (
    !sign ||
    !source.every((v) => sign * (v[atGate] - face) > 0) ||
    floor.vertices.some((v) => sign * (v[atGate] - face) > 1e-12)
  )
    return;
  const inside = (r, v) => v.every((z, k) => Math.abs(z - r.center[k]) <= r.half[k] + 1e-13);
  if (
    !air.every(
      (r) =>
        r.center[atGate] + sign * r.half[atGate] === face &&
        [...floor.vertices, ...gate.vertices].every((v) => inside(r, v)),
    )
  )
    return;
  if (
    g.regions.some((r) =>
      r.ball ? !g.shapes.includes(r.ball) : r.facets && !r.facets.every((s) => g.shapes.includes(s)),
    )
  )
    return;
  const sigma = [0, 1, 2].map((k) => air.reduce((n, r) => n + r.sigma[k], 0));
  const background = unobstructedEmitterBehind(g, floor, lamp, source);
  const fp = floorFootprints(g, floor, up),
    footprints = [];
  const [v0, v1, , v3] = lamp.vertices,
    du = sub(v1, v0),
    dv = sub(v3, v0);
  for (let i = 0; i < sourceBands; i++)
    for (let j = 0; j < sourceBands; j++) {
      const patch =
        sourceBands === 1
          ? source
          : [0, 1].flatMap((u) =>
              [0, 1].flatMap((v) =>
                travel.map((t) =>
                  at(at(at(v0, du, (i + u) / sourceBands), dv, (j + v) / sourceBands), axis, t),
                ),
              ),
            );
      const lit = fp.opening(patch, gate);
      fp.restrict(lit, patch, new Set([lamp, gate, floor]));
      footprints.push({ ...lit, patch });
    }
  const vertices = footprints.flatMap((lit) => [...lit.inner, ...lit.outer].flat());
  const sourceStats = {
    ...fp.stats,
    sourceBands,
    polygons: ['inner', 'outer'].map((k) => footprints.reduce((s, l) => s + l[k].length, 0)),
    vertices: vertices.length,
    integerMagnitudeBytes: vertices.reduce(
      (s, p) => s + p.reduce((n, v) => n + Math.ceil((v < 0n ? -v : v).toString(2).length / 8), 0),
      0,
    ),
    ms: performance.now() - start,
  };
  const emitterArea = Math.hypot(
      ...cross(sub(lamp.vertices[1], lamp.vertices[0]), sub(lamp.vertices[3], lamp.vertices[0])),
    );
  function incidentBound(vs,patch,side,nearLength=0,farLength=0) {
    const upper = side === 1;
    const ds = vs.flatMap((v) => patch.map((q) => sub(q, v))),
      D = distanceBox(ds);
    if (!(D[0] > 0)) return;
    const cFloor = range(ds.map((v) => v[up])),
      cLamp = range(ds.map((v) => -dot(v, lamp.n)));
    const cGate = range(ds.map((v) => Math.abs(v[atGate])));
    const cos = [Math.max(0, cGate[0] / D[1] - 1e-12), Math.min(1, cGate[1] / D[0] + 1e-12)];
    if (cos[0] <= 0) return;
    const thin = paneBounds(cos, gate.m.ior);
    const rad =
      (emitterArea * Math.max(0, cFloor[side]) * Math.max(0, cLamp[side])) /
      (Math.PI * D[1 - side] ** 4 * sourceBands ** 2);
    const offset = range(vs.map((v) => Math.abs(v[atGate] - face)));
    const chord = upper ? Math.max(0, offset[0]) / cos[1] + nearLength : offset[1] / cos[0] + farLength;
    return sigma.map((v,k)=>rad*thin[side]*Math.exp(-v*chord)*gate.m.transmittance[k]*floor.m.color[k]);
  }
  // Preserve each finite sub-emitter separately. Its lower and upper support
  // pieces are disjoint at a fixed source point. Bands add in radiance.
  function incidentRegions() {
    const bands = [];
    for (const part of footprints) {
      const band = [];
      for (const [side,key] of ['inner','outer'].entries()) {
        const pieces=[];
        for (const poly of part[key]) {
          const vertices=poly.map(fp.numeric);
          if (vertices.flat().some(v=>!Number.isFinite(v) || Math.abs(v)>1e6))return;
          const value=incidentBound(vertices,part.patch,side);
          if (!value)return;
          pieces.push({vertices,value:value.map(v=>v*(side?1+1e-9:1-1e-9))});
        }
        band.push(pieces);
      }
      bands.push(band);
    }
    return {bands,sigma,up,air,floor,travel:travel.slice()};
  }
  function bind({ receiver, receiverSide = 0, receiverBox }) {
    const start = performance.now();
    if (
      (receiver && (receiver.m.kind !== 'diffuse' || receiver.profile)) ||
      !Array.isArray(receiverBox) ||
      receiverBox.length !== 3 ||
      !receiverBox.every((q) => q.length === 2 && q.every(Number.isFinite) && q[0] <= q[1])
    )
      return;
    receiverBox = receiverBox.map((q) => q.slice());
    const ps = corners(receiverBox),
      p = receiverBox.map(([l, h]) => (l + h) / 2),
      h0 = p[up] - y;
    if (
      receiverBox[up][0] <= y ||
      ps.some((v) => sign * (v[atGate] - face) > 1e-12 || !air.every((r) => inside(r, v)))
    )
      return;
    if (
      receiver &&
      (!receiver.n ||
        ![0, 1].includes(receiverSide) ||
        !ps.every(
          (v) =>
            Math.abs(dot(sub(v, receiver.center), receiver.n)) < 1e-10 &&
            receiver.sides.every((n, k) => dot(sub(v, receiver.vertices[k]), n) >= -1e-10),
        ))
    )
      return;
    const before = { ...fp.stats };
    const parts = footprints.map((p) => ({ ...p }));
    fp.restrictAll(parts, ps, new Set([receiver, gate, lamp, floor]));
    const a = (up + 1) % 3,
      b = (up + 2) % 3;
    const variation =
      Math.hypot(
        ...p.map((v, k) => Math.max(Math.abs(v - receiverBox[k][0]), Math.abs(v - receiverBox[k][1]))),
      ) + 1e-11;
    const rho = receiver?.m.color ?? [1, 1, 1],
      nr = receiver?.n.map((v) => (receiverSide ? -1 : 1) * v);
    const near = [
      [0, 0, 0],
      [0, 0, 0],
    ];
    const coefficient = [
        [0, 0, 0],
        [0, 0, 0],
      ],
      stats = {
        ...Object.fromEntries(Object.entries(before).map(([k, v]) => [k, fp.stats[k] - v])),
        polygons: [],
        triangles: [],
        nearest: Infinity,
        nearTriangles: 0,
        angularCorners: 0,
      };
    for (const [side, key] of ['inner', 'outer'].entries()) {
      const upper = side === 1;
      stats.polygons.push(parts.reduce((n, p) => n + p[key].length, 0));
      let count = 0;
      for (const part of parts)
        for (const poly of part[key]) {
          const vertices = poly.map(fp.numeric);
          if (vertices.flat().some((v) => !Number.isFinite(v) || Math.abs(v) > 1e6)) return;
          for (let j = 2; j < vertices.length; j++) {
            const vs = [vertices[0], vertices[j - 1], vertices[j]];
            const ra = vs.map((v) => sub(v, p));
            const oriented = (u, v) => u[a] * v[b] - u[b] * v[a];
            const turn = oriented(sub(vs[1], vs[0]), sub(vs[2], vs[0]));
            if (turn < -1e-11) return;
            const lengthScale = 1 + Math.max(...vs.flat().map(Math.abs), ...p.map(Math.abs));
            const geometricRound = 128 * Number.EPSILON * lengthScale,
              turnRound = geometricRound * lengthScale;
            const sides = ra.map((u, k) => oriented(u, ra[(k + 1) % 3]));
            const dc = sides.every((v) => v >= -turnRound)
              ? h0
              : Math.min(...vs.map((v, k) => edgeDistance(p, v, vs[(k + 1) % 3])));
            const gap = dc - geometricRound - 1e-10 - variation;
            const dmin = Math.max(receiverBox[up][0] - y - 1e-12, gap, Number.MIN_VALUE);
            const dmax = Math.max(...ra.map((v) => Math.hypot(...v))) + variation + 1e-10;
            if (upper) stats.nearest = Math.min(stats.nearest, dmin);
            let angular, target;
            if (gap > 0 && variation / (dc - 1e-10) < 0.5) {
              angular =
                (solidFraction(vs, p, up, h0, upper) / h0) *
                (1 + ((upper ? -1 : 1) * variation) / (dc - 1e-10)) ** -3;
              target = coefficient;
            } else {
              const image = fp.angularImage([poly[0], poly[j - 1], poly[j]], ps, p, upper);
              if (image.flat().some((v) => !Number.isFinite(v))) return;
              angular = 0;
              for (let i = 2; i < image.length; i++)
                angular += solidFraction([image[0], image[i - 1], image[i]], p, up, h0, upper);
              target = near;
              stats.nearTriangles++;
              stats.angularCorners += ps.length * 3;
            }
            const supply = incidentBound(vs, part.patch, side, dmin, dmax);
            if (!supply) return;
            const outgoing = nr
              ? 4 *
                Math.max(
                  0,
                  Math.min(
                    1,
                    range(vs.flatMap((v) => ps.map((q) => dot(sub(v, q), nr))))[side] / (upper ? dmin : dmax),
                  ),
                )
              : 1;
            for (let k = 0; k < 3; k++)
              target[side][k] +=
                angular * supply[k] *
                rho[k] *
                outgoing;
            count++;
          }
        }
      stats.triangles.push(count);
      for (const v of [near, coefficient])
        for (let k = 0; k < 3; k++) v[side][k] = Math.max(0, v[side][k] * (upper ? 1 + 1e-9 : 1 - 1e-9));
    }
    stats.ms = performance.now() - start;
    function read(position, t, spectrum) {
      if (
        !Number.isFinite(t) ||
        t < travel[0] ||
        t > travel[1] ||
        position?.length !== 3 ||
        position.some((v, k) => !Number.isFinite(v) || v < receiverBox[k][0] || v > receiverBox[k][1]) ||
        !spectrum?.every((v) => v >= 0 && Number.isFinite(v)) ||
        spectrum.length !== 3
      )
        return;
      return coefficient.map((c, side) =>
        c.map((v, k) => (near[side][k] + v * (position[up] - y)) * spectrum[k]),
      );
    }
    function contrast(position, t, emission, backgroundEmission) {
      if (!background) return;
      const unit = read(position, t, [1, 1, 1]);
      if (
        !unit ||
        ![emission, backgroundEmission].every(
          (c) => c?.length === 3 && c.every((v) => Number.isFinite(v) && v >= 0),
        )
      )
        return;
      return [0, 1].map((side) =>
        emission.map((v, k) => {
          const gain = v - backgroundEmission[k];
          return unit[gain >= 0 ? side : 1 - side][k] * gain;
        }),
      );
    }
    return { coefficient, near, stats, read, background, contrast };
  }
  return { bind, background, incidentRegions, stats: sourceStats };
}

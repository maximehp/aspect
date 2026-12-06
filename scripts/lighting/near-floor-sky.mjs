// Absolute stationary background return, prior to occultation by a nearer
// emitter. Each annulus has exact isotropic angular mass for every height.
import { sub, dot, cross } from '../../src/mixed/geometry.js';
import { floorFootprints, shapeExtent } from './floor-footprint.mjs';
import { paneBounds } from './aperture-floor-return.mjs';
export function nearFloorSky({ g, lamp, gate, floor, background, receiverBox, radii }) {
  const start = performance.now(),
    up = floor.n.findIndex((v) => Math.abs(v) === 1),
    sky = background;
  const a = sky?.n.findIndex((v) => v === 1);
  if (
    a == null ||
    a < 0 ||
    up < 0 ||
    up === a ||
    !sky.vertices.every((v) => v[a] === sky.center[a]) ||
    !gate.vertices.every((v) => v[a] === gate.center[a]) ||
    !floor.vertices.every((v) => v[up] === floor.center[up]) ||
    gate.m.kind !== 'thinGlass' ||
    floor.m.kind !== 'diffuse' ||
    floor.profile ||
    !radii?.length ||
    radii.some((x, i) => !Number.isFinite(x) || x <= (radii[i - 1] ?? 0)) ||
    receiverBox?.length !== 3 ||
    !receiverBox.every(([l, h]) => Number.isFinite(l) && Number.isFinite(h) && l <= h) ||
    receiverBox[up][0] <= floor.center[up]
  )
    return;
  radii = radii.slice();
  receiverBox = receiverBox.map((q) => q.slice());
  const air = g.regions.filter((r) => !r.ball && !r.facets),
    sigma = [0, 1, 2].map((k) => air.reduce((n, r) => n + r.sigma[k], 0));
  if (
    g.regions.some((r) =>
      r.ball ? !g.shapes.includes(r.ball) : r.facets && !r.facets.every((s) => g.shapes.includes(s)),
    )
  )
    return;
  if (
    !air.every(
      (r) =>
        r.center[a] - r.half[a] === gate.center[a] &&
        [...floor.vertices, ...gate.vertices].every((v) =>
          v.every((z, k) => Math.abs(z - r.center[k]) <= r.half[k] + 1e-13),
        ),
    )
  )
    return;
  const fp = floorFootprints(g, sky, a),
    stats = { triangles: 0, regions: 0, ms: 0 },
    coefficients = [];
  for (const radius of radii) {
    const box = receiverBox.map(([l, h], k) =>
      k === up ? [floor.center[k], floor.center[k]] : [l - radius, h + radius],
    );
    const eyes = Array.from({ length: 4 }, (_, j) =>
      box.map(([l, h], k) => (k === up ? l : (j >> (k === (up + 1) % 3 ? 0 : 1)) & 1 ? h : l)),
    );
    if (
      eyes.some(
        (p) =>
          p[a] <= gate.center[a] || floor.sides.some((n, k) => dot(sub(p, floor.vertices[k]), n) <= 1e-10),
      )
    )
      return;
    // Every point in these return chords is in this hull's bounding box.
    const clear = g.shapes.every((s) => {
      if (s === floor) return true;
      const e = shapeExtent(s);
      return (
        e &&
        e.some(
          ([lo, hi], k) =>
            lo > Math.max(box[k][1], receiverBox[k][1]) + 1e-10 ||
            hi < Math.min(box[k][0], receiverBox[k][0]) - 1e-10,
        )
      );
    });
    if (
      !clear ||
      !air.every((r) =>
        receiverBox.every(([l, h], k) => l >= r.center[k] - r.half[k] && h <= r.center[k] + r.half[k]),
      )
    )
      return;
    const parts = fp.opening(eyes, gate);
    fp.restrict(parts, eyes, new Set([sky, lamp, floor, gate]));
    const bracket = [
      [0, 0, 0],
      [0, 0, 0],
    ];
    for (const [s, key] of ['inner', 'outer'].entries())
      for (const poly of parts[key]) {
        const v = poly.map(fp.numeric);
        // Integrate the slowly varying finite-emitter kernel in these physical
        // polygons. Splitting a triangle only tightens its interval in setup.
        function addTriangle(vs, level) {
          const ds = vs.flatMap((q) => eyes.map((p) => sub(q, p)));
          const range = (k) => [
            Math.min(...ds.map((d) => d[k])) - 1e-10,
            Math.max(...ds.map((d) => d[k])) + 1e-10,
          ];
          const diff = [0, 1, 2].map(range),
            D = [
              Math.hypot(...diff.map(([l, h]) => Math.max(0, l, -h))) - 1e-10,
              Math.hypot(...diff.map(([l, h]) => Math.max(-l, h))) + 1e-10,
            ];
          if (!(D[0] > 0)) throw Error('Singular sky support');
          const lengths = vs.map((p, j) => Math.hypot(...sub(p, vs[(j + 1) % 3]))),
            i = lengths.indexOf(Math.max(...lengths));
          if (level < 12 && lengths[i] > 0.035 * D[0]) {
            const j = (i + 1) % 3,
              k = (i + 2) % 3,
              m = vs[i].map((z, k) => (z + vs[j][k]) / 2);
            addTriangle([vs[k], vs[i], m], level + 1);
            addTriangle([vs[k], m, vs[j]], level + 1);
            return;
          }
          stats.triangles++;
          const area = Math.hypot(...cross(sub(vs[1], vs[0]), sub(vs[2], vs[0]))) / 2;
          const c = [Math.max(0, -diff[a][1] / D[1] - 1e-12), Math.min(1, -diff[a][0] / D[0] + 1e-12)];
          if (c[0] <= 0) throw Error('Sky crosses the gate horizon');
          const weight =
            (Math.max(0, area + (s ? 1 : -1) * 1e-8) *
              Math.max(0, diff[up][s]) *
              c[s] *
              paneBounds(c, gate.m.ior)[s]) /
            (Math.PI * D[1 - s] ** 3);
          const offset = box[a][1 - s] - gate.center[a],
            length = offset / c[1 - s];
          for (let k = 0; k < 3; k++)
            bracket[s][k] +=
              weight * gate.m.transmittance[k] * floor.m.color[k] * Math.exp(-length * sigma[k]);
        }
        for (let j = 2; j < v.length; j++) addTriangle([v[0], v[j - 1], v[j]], 0);
      }
    const maxChord = Math.hypot(radius, receiverBox[up][1] - floor.center[up]);
    bracket[0] = bracket[0].map((v, k) => v * Math.exp(-maxChord * sigma[k]) * (1 - 1e-9));
    bracket[1] = bracket[1].map((v) => v * (1 + 1e-9));
    coefficients.push(bracket);
    stats.regions += parts.inner.length + parts.outer.length;
  }
  Object.assign(stats, fp.stats, { ms: performance.now() - start });
  const plane = floor.center[up],
    albedo = floor.m.color;
  function read(p, rgb) {
    if (
      p?.length !== 3 ||
      !p.every((v, k) => Number.isFinite(v) && v >= receiverBox[k][0] && v <= receiverBox[k][1]) ||
      !rgb?.every((v) => Number.isFinite(v) && v >= 0) ||
      rgb.length !== 3
    )
      return;
    const h = p[up] - plane,
      result = [
        [0, 0, 0],
        [0, 0, 0],
      ];
    let mass = 0.5;
    for (const [i, R] of radii.entries()) {
      const rest = (0.5 * h) / Math.hypot(h, R);
      for (const s of [0, 1])
        for (let k = 0; k < 3; k++) result[s][k] += (mass - rest) * coefficients[i][s][k] * rgb[k];
      mass = rest;
    }
    // Complement of the largest disk may contain blockers, penumbrae and
    // empty floor. Energy conservation bounds all direct background there.
    for (let k = 0; k < 3; k++) result[1][k] += mass * albedo[k] * rgb[k];
    return result;
  }
  return { stats, coefficients, read };
}

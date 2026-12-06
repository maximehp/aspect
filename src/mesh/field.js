import { buildTriangleTree } from './triangle-tree.js';
import { reflectance } from './material.js';

const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
const unit = (a) => {
  const l = Math.hypot(...a);
  return a.map((v) => v / l);
};
const offset = (p, n, r) => p.map((v, k) => v + r * n[k]);
export const illumination = {
  sun: unit([-1, 0.9, 1.24]),
  sunRGB: [2.25, 1.92, 1.53],
  horizon: [0.49, 0.68, 0.76],
  zenith: [0.075, 0.17, 0.27],
};
export const sky = (d, light = illumination) =>
  light.horizon.map((v, k) => v + (light.zenith[k] - v) * Math.sqrt(Math.max(0, d[1])));

// Settle incident diffuse light collectively on both sides of the triangle mesh.
// Direct sunlight and donor albedo are evaluated at the actual point of transfer.
export function prepareMesh(asset, directions = 48) {
  if (asset.triangles.length >= 2 ** 21)
    throw Error('This model exceeds the triangle address range of the projector.');
  const start = performance.now(),
    { triangles, tree, trace: intersect } = buildTriangleTree([asset.triangles]);
  const trace = (o, d) => intersect(o, d, 0, 1e-7);
  if (!triangles.length) throw Error('The model contains no nondegenerate triangles.');
  const light = asset.illumination ?? illumination;
  for (const name of ['sun', 'sunRGB', 'horizon', 'zenith']) {
    const value = light[name];
    if (value?.length !== 3 || !value.every((x) => Number.isFinite(x) && (name === 'sun' || x >= 0)))
      throw Error('Invalid mesh lighting ' + name);
  }
  if (!Math.hypot(...light.sun)) throw Error('Missing sun direction.');
  const lighting = { ...light, sun: unit(light.sun) },
    points = [],
    keys = new Map(),
    { sun, sunRGB } = lighting;
  for (const t of triangles) {
    t.ids = [0, 1].map((side) => {
      const n = t.normal.map((v) => (side ? -v : v));
      return [t.a, t.b, t.c].map((p) => {
        const key = [...p, ...n].map((v) => Math.round(v * 1e7)).join('/');
        if (!keys.has(key)) {
          keys.set(key, points.length);
          points.push({ p, n, move: [0, 0, 0], faces: 0 });
        }
        const id = keys.get(key),
          point = points[id];
        const delta = t.center.map((x, k) => x - p[k]),
          length = Math.hypot(...delta);
        point.move = offset(point.move, delta, Math.min(0.12, 0.008 / length));
        point.faces++;
        return id;
      });
    });
  }
  const supply = new Float64Array(3 * points.length),
    ids = [],
    weights = [],
    ends = [0];
  function direct(p, n) {
    const mu = Math.max(0, dot(n, sun));
    return mu && trace(offset(p, n, 2e-6), sun).owner < 0 ? mu : 0;
  }
  for (const [i, { p, n, move, faces }] of points.entries()) {
    const o = offset(offset(p, move, 1 / faces), n, 2e-6),
      row = new Map();
    const u = unit(cross(n, Math.abs(n[1]) < 0.9 ? [0, 1, 0] : [1, 0, 0])),
      v = cross(n, u);
    for (let j = 0; j < directions; j++) {
      const r = Math.sqrt((j + 0.5) / directions),
        angle = j * 2.399963229728653;
      const d = n.map(
        (s, k) => s * Math.sqrt(1 - r * r) + r * (Math.cos(angle) * u[k] + Math.sin(angle) * v[k]),
      );
      const h = trace(o, d);
      if (h.owner < 0) {
        sky(d, lighting).forEach((x, k) => (supply[3 * i + k] += x / directions));
        continue;
      }
      const t = triangles[h.owner],
        rho = reflectance(asset, t, h.bary);
      const dl = direct(offset(o, d, h.distance), h.side ? t.normal.map((x) => -x) : t.normal);
      for (let k = 0; k < 3; k++) supply[3 * i + k] += (rho[k] * dl * sunRGB[k]) / directions;
      for (let corner = 0; corner < 3; corner++) {
        const id = t.ids[h.side][corner],
          w = row.get(id) ?? [0, 0, 0];
        for (let k = 0; k < 3; k++) w[k] += (h.bary[corner] * rho[k]) / directions;
        row.set(id, w);
      }
    }
    for (const [id, w] of row) {
      ids.push(id);
      weights.push(...w);
    }
    ends.push(ids.length);
  }
  let field = supply.slice(),
    next = new Float64Array(field.length),
    iterations = 0,
    residual = Infinity;
  while (iterations < 160 && residual > 2e-5) {
    next.set(supply);
    residual = 0;
    iterations++;
    for (let i = 0; i < points.length; i++)
      for (let j = ends[i]; j < ends[i + 1]; j++)
        for (let k = 0; k < 3; k++) next[3 * i + k] += weights[3 * j + k] * field[3 * ids[j] + k];
    for (let i = 0; i < field.length; i++) residual = Math.max(residual, Math.abs(next[i] - field[i]));
    [field, next] = [next, field];
  }
  if (!(residual <= 2e-5)) throw Error('Diffuse feedback did not converge for this model.');
  function radiance(id, side, bary) {
    const t = triangles[id],
      p = t.a.map((v, k) => v + bary[1] * t.e[k] + bary[2] * t.f[k]);
    const dl = direct(p, side ? t.normal.map((x) => -x) : t.normal);
    return reflectance(asset, t, bary).map(
      (rho, k) => rho * (dl * sunRGB[k] + bary.reduce((a, w, i) => a + w * field[3 * t.ids[side][i] + k], 0)),
    );
  }
  const vertices = new Float32Array(triangles.length * 3 * 18),
    geometry = new Float32Array(triangles.length * 12);
  triangles.forEach((t, i) => {
    geometry.set([...t.a, 0, ...t.e, 0, ...t.f, 0], i * 12);
    [t.a, t.b, t.c].forEach((p, j) => {
      const f = t.ids[0][j] * 3,
        b = t.ids[1][j] * 3;
      vertices.set(
        [
          ...p,
          ...t.normal,
          ...(t.uv?.[j] ?? [0, 0]),
          ...(t.colors?.[j] ?? [1, 1, 1]),
          ...field.subarray(f, f + 3),
          ...field.subarray(b, b + 3),
          t.mat,
        ],
        18 * (3 * i + j),
      );
    });
  });
  return {
    vertices,
    geometry,
    tree,
    lighting,
    radiance,
    trace,
    triangles,
    stats: {
      triangles: triangles.length,
      coordinates: points.length,
      iterations,
      residual,
      transferIntegrations: points.length * directions,
      equilibriumSolves: 1,
      compileMs: performance.now() - start,
    },
  };
}

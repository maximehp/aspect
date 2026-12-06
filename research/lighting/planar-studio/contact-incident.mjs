// Geometry-only limiting original equation at finite orthogonal footprints.
// Integrate during preparation, then evaluate legendre polynomials and angular
// primitives at arbitrary coordinates on the supported one-sided traces.
import assert from 'node:assert/strict';
import { gauss } from '../secret-validation/region-gauss.mjs';
import { prepareStrictHits } from '../secret-validation/strict-first-hit.mjs';
import { dot } from '../../../scripts/reference-geometry.mjs';
const tau = 2 * Math.PI,
  half = Math.PI;
const legendre = (x, d) => {
  const basis = [1, x];
  for (let k = 2; k <= d; k++) basis[k] = ((2 * k - 1) * x * basis[k - 1] - (k - 1) * basis[k - 2]) / k;
  return basis;
};
function evaluate(coeff, x) {
  const a = legendre(x, coeff.length);
  return coeff[0].map((_, k) => coeff.reduce((v, c, i) => v + c[k] * a[i], 0));
}
function primitive(coeff, x) {
  const a = legendre(x, coeff.length);
  return coeff[0].map((_, k) =>
    coeff.reduce((v, c, i) => v + c[k] * (i ? (a[i + 1] - a[i - 1]) / (2 * i + 1) : x + 1), 0),
  );
}
function atVertex(v, q) {
  const d = v.edges.map((e) => e.exterior * (q[e.lateral] - e.cut)),
    sectors = v.sectors;
  const mixed = (Math.atan2(-d[1], -d[0]) + tau) % tau;
  const cuts = [
    ...Array.from({ length: sectors.length + 1 }, (_, i) => (tau * i) / sectors.length),
    mixed,
  ].sort((a, b) => a - b);
  const sum = new Float64Array(v.walls[0].length);
  for (let i = 1; i < cuts.length; i++) {
    const a = cuts[i - 1],
      b = cuts[i];
    if (a === b) continue;
    const phi = (a + b) / 2,
      ray = [Math.cos(phi), Math.sin(phi)];
    const hit = d.findIndex((x, j) => x > 0 && ray[j] < 0 && d[1 - j] - (x * ray[1 - j]) / ray[j] <= 0);
    if (hit >= 0) {
      for (let k = 0; k < sum.length; k++) sum[k] += (v.walls[hit][k] * (b - a)) / tau;
      continue;
    }
    const j = Math.min(sectors.length - 1, Math.floor((phi * sectors.length) / tau)),
      span = tau / sectors.length;
    const lo = primitive(sectors[j], 2 * (a / span - j) - 1),
      hi = primitive(sectors[j], 2 * (b / span - j) - 1);
    for (let k = 0; k < sum.length; k++) sum[k] += (hi[k] - lo[k]) / (2 * sectors.length);
  }
  return sum;
}

export function compileContactIncident(w, edges, components, outgoing, order = 96) {
  const xyz = (e, t) => {
    const q = [0, 0, 0];
    q[e.vertical] = e.level;
    q[e.lateral] = e.cut;
    q[e.axis] = t;
    return q;
  };
  const normal = (id, sign) => w.faces[id].normal.map((v) => v * sign);
  const zeros = () => new Float64Array(components);

  const strict = prepareStrictHits(w.room);
  let integrations = 0,
    rays = 0;
  const orientation = (e) => [e.lateral, e.axis];
  function direction(e, phi, z, axes, signs) {
    const r = Math.sqrt(z),
      ray = [0, 0, 0];
    ray[e.vertical] = e.up * Math.sqrt(1 - z);
    ray[axes[0]] = r * signs[0] * Math.cos(phi);
    ray[axes[1]] = r * signs[1] * Math.sin(phi);
    return ray;
  }
  function remote(next, ray) {
    const [id, q, n] = next(ray);
    rays++;
    if (id < 0) return null;
    return outgoing(id, q, dot(n, ray) > 0 ? n.map((v) => -v) : n);
  }
  // Legendre projection in one variable, including its analytical antiderivative.
  function project(fn, degree, n) {
    const coeff = Array.from({ length: degree + 1 }, zeros);
    for (const [x, mass] of gauss(n)) {
      const values = fn(x),
        v = legendre(x, degree);
      for (let i = 0; i <= degree; i++)
        for (let k = 0; k < values.length; k++) coeff[i][k] += (2 * i + 1) * v[i] * mass * values[k];
    }
    return coeff.map((a) => Array.from(a));
  }
  const start = performance.now();
  const lines = edges.map((e) => {
    const axes = orientation(e),
      signs = [e.exterior, 1];
    const coefficients = project(
      (x) => {
        const q = xyz(e, e.start + ((e.end - e.start) * (1 + x)) / 2),
          next = strict(q, e.id),
          sum = zeros();
        integrations++;
        for (let i = 0; i < order; i++)
          for (let j = 0; j < order; j++) {
            const phi = half * ((i + ((j * 0.61803398875 + 0.5) % 1)) / order - 0.5),
              z = (j + ((i * 0.38196601125 + 0.5) % 1)) / order;
            const rgb = remote(next, direction(e, phi, z, axes, signs));
            if (rgb) for (let k = 0; k < sum.length; k++) sum[k] += (0.5 * rgb[k]) / order ** 2;
          }
        return sum;
      },
      4,
      10,
    );
    const wall = project((x) => wallValue(e, xyz(e, e.start + ((e.end - e.start) * (1 + x)) / 2)), 4, 10);
    return { e, coefficients, wall };
  });
  const vertices = new Map();
  for (const e of edges)
    for (const t of [e.start, e.end]) {
      const q = xyz(e, t),
        key = JSON.stringify(q);
      if (!vertices.has(key)) vertices.set(key, { q, edges: [] });
      vertices.get(key).edges.push(e);
    }
  function wallValue(e, q) {
    // Approach the regular wall surface from its live side of the tangential
    // endpoints. Keep clear of binary64 equality at its orthogonal neighbours.
    const a = [...q],
      eps = Math.abs(e.end - e.start) * 2 ** -30;
    a[e.lateral] = e.cut;
    a[e.axis] = Math.max(Math.min(e.start, e.end) + eps, Math.min(Math.max(e.start, e.end) - eps, q[e.axis]));
    a[e.vertical] += e.up * eps;
    return outgoing(e.donor, a, normal(e.donor, e.orientation));
  }
  for (const vertex of vertices.values()) {
    const {
      edges: [e, f],
      q,
    } = vertex;
    assert.equal(vertex.edges.length, 2);
    const axes = [e.lateral, f.lateral],
      signs = [e.exterior, f.exterior],
      next = strict(q, e.id);
    vertex.walls = vertex.edges.map((g) => wallValue(g, q));
    vertex.sectors = Array.from({ length: 16 }, (_, i) =>
      project(
        (x) => {
          const phi = (tau * (i + (x + 1) / 2)) / 16,
            sum = zeros();
          integrations++;
          for (let j = 0; j < order * 2; j++) {
            const rgb = remote(next, direction(e, phi, (j + 0.5) / (order * 2), axes, signs));
            if (rgb) for (let k = 0; k < sum.length; k++) sum[k] += rgb[k] / (2 * order);
          }
          return sum;
        },
        3,
        8,
      ),
    );
  }
  return {
    vertices: [...vertices.values()],
    lines,
    order,
    stats: { preparationMs: performance.now() - start, rays, integrations },
  };
}

export function readContactIncident(law, q, n) {
  const near = (e) =>
    q[e.vertical] === e.level &&
    (!n || n[e.vertical] * e.up > 0) &&
    Math.abs(q[e.lateral] - e.cut) <= contactBandWidth(e);
  const vertex = law.vertices.find((v) => v.edges.every(near));
  if (vertex) {
    const sealed = vertex.edges.every((e) => e.exterior * (q[e.lateral] - e.cut) < 0);
    return { kind: 'vertex', value: sealed ? vertex.walls[0].map(() => 0) : Array.from(atVertex(vertex, q)) };
  }
  for (const { e, coefficients, wall } of law.lines) {
    if (!near(e) || (q[e.axis] - e.start) * (q[e.axis] - e.end) >= 0) continue;
    const t = (2 * (q[e.axis] - e.start)) / (e.end - e.start) - 1,
      dx = e.exterior * (q[e.lateral] - e.cut);
    const remote = evaluate(coefficients, t),
      local = evaluate(wall, t);
    return {
      kind: 'edge',
      value: remote.map((x, k) => (dx < 0 ? 0 : Math.max(0, x + (dx > 0 ? 0.5 * local[k] : 0)))),
    };
  }
  return null;
}

// The bulk reader expands each material half-plane by its determinant
// tolerance and its chart bounds by a material-coordinate tolerance. Project
// both expansions back onto the actual sheet before attaching a limiting law.
export function modalContactBands(law, face) {
  const dual = [face.dualU, face.dualV];
  function edge(e) {
    const tangent = Math.max(...dual.map((a) => Math.abs(a[e.axis])));
    const transverse = Math.max(...dual.map((a) => Math.abs(a[e.lateral])));
    assert(tangent > 0 && transverse > 0);
    const materialLength = Math.abs(e.end - e.start) * tangent;
    const guard =
      64 * Number.EPSILON * Math.max(1, Math.abs(e.cut), Math.abs(e.start), Math.abs(e.end), 1 / transverse);
    const width = (1e-12 + 1e-13 / materialLength) / transverse + guard;
    return { ...e, width };
  }
  return {
    ...law,
    lines: law.lines.map((x) => ({ ...x, e: edge(x.e) })),
    vertices: law.vertices.map((v) => ({ ...v, edges: v.edges.map(edge) })),
  };
}
export function contactBandWidth(e) {
  return e.width ?? 32 * Number.EPSILON * Math.max(Math.abs(e.cut), Math.abs(e.end - e.start));
}

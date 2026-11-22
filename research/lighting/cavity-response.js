// Couple the finite-aperture Dirichlet response to the unknown exterior
// coefficient. The independent rank-one room comparison supplies physical
// lower tests on each receiving aperture, including returns from both faces.
import { dot, sub } from '../../src/cpu-geometry.js';
import { at } from '../../src/angular-aperture.js';
import { emissionMoments } from './source-moments.js';
import { distance2 } from './radial-moment.js';
const corners = (e) => e.poly.map(([u, v]) => at(e.face, u, v));
function area(e) {
  const c = e.face.axisU,
    b = e.face.axisV;
  const jac = Math.hypot(c[1] * b[2] - c[2] * b[1], c[2] * b[0] - c[0] * b[2], c[0] * b[1] - c[1] * b[0]);
  return (
    (jac *
      Math.abs(
        e.poly.reduce((s, [x, y], i) => {
          const [u, v] = e.poly[(i + 1) % e.poly.length];
          return s + x * v - y * u;
        }, 0),
      )) /
    2
  );
}
// The four nonnegative weights sum to one on the physical paper. Their
// integrals against its entire unknown radiance carry position through the
// elimination. No illumination is assigned to the corners.
const chartCorners = [
  [-1, -1],
  [1, -1],
  [1, 1],
  [-1, 1],
];
function affineFloor(e) {
  const far = Math.max(...corners(e).map((p) => distance2(p, e.anchor)));
  if (e.ratioHeight)
    return {
      factor: ((2 * e.ratioHeight) / (Math.sqrt(4 * e.scale + far) + Math.sqrt(far))) ** 4,
      constant: true,
    };
  return {
    factor: ((e.factor ?? 1) * e.scale) / (Math.sqrt(Math.PI) * (e.scale + far) ** 2),
    constant: false,
  };
}
export function cavityInterface(ports) {
  const pair = ports.findIndex(
    (e) => e.target.face.id === 'print-paper' && e.source.face.id === 'north-wall' && e.target.ratioHeight,
  );
  if (pair < 0) throw Error('The finite-cavity study requires the clear paper and wall');
  const { source: wall, target: paper } = ports[pair],
    vertices = chartCorners.map((q) => at(paper.face, ...q));
  if (Math.abs(area(paper) - 4 * Math.hypot(...paper.face.axisU) * Math.hypot(...paper.face.axisV)) > 1e-12)
    throw Error('Incomplete paper chart');
  const tests = ports.map(({ source: e }, i) => {
    const zero = vertices.map(() => 0);
    if (i === pair || i === (pair ^ 1) || (e.node !== paper.node && e.node !== wall.node)) return zero;
    const { factor, constant } = affineFloor(e);
    if (e.node === paper.node) {
      if (!chartCorners.every(([x, y]) => e.poly.some(([u, v]) => x === u && y === v))) return zero;
      return vertices.map((p) => factor * (constant ? 1 : Math.max(0, dot(e.law.n, sub(p, e.law.origin)))));
    }
    const v = corners(e),
      far = Math.max(...v.flatMap((w) => vertices.map((p) => distance2(w, p))));
    // Integrate the affine numerator and its first two spatial moments over
    // the full clear source aperture. For a constant numerator use unit
    // normal displacement as the affine law.
    const law = constant ? { n: e.n, origin: e.face.center.map((x, k) => x - e.n[k]) } : e.law;
    const [m] = emissionMoments(v, { ...e.face, emission: [{ powers: [0, 0, 0], rgb: [1, 0, 0] }] }, law);
    if (!m) return zero;
    const scale = (factor * m.mass * paper.scale) / (Math.PI * far ** 2);
    return vertices.map((p) => scale * (3 - (2 * (distance2(m.anchor, p) + m.scale)) / far));
  });
  return {
    pair,
    paperNode: paper.node,
    wallNode: wall.node,
    gap: paper.ratioHeight,
    vertices,
    chartCorners,
    tests,
  };
}
// One inscribed rectangle per physical forcing support. The lower affine law
// preserves its grazing cosine. The rectangle introduces no spatial unknown.
export function wallForcing(c, ports, supplied, x0, response) {
  const terms = [];
  function add(e, base, returned) {
    const v = corners(e),
      n = v.length,
      center = v[0].map((_, k) => v.reduce((z, p) => z + p[k], 0) / n);
    const half = [0, 1].map((k) => Math.max(...v.map((p) => Math.abs(p[k] - center[k]))));
    if (!half.every((x) => x > 0)) return;
    let shrink = 1;
    for (let j = 0; j < n; j++) {
      const a = v[j],
        b = v[(j + 1) % n],
        dx = b[0] - a[0],
        dy = b[1] - a[1];
      const den = Math.abs(dx) * half[1] + Math.abs(dy) * half[0];
      if (den) shrink = Math.min(shrink, (dx * (center[1] - a[1]) - dy * (center[0] - a[0])) / den);
    }
    if (!(shrink > 0)) return;
    const extent = half.map((x) => x * shrink),
      h = dot(e.law.n, sub(center, e.law.origin));
    const far = Math.max(
      ...[-1, 1].flatMap((a) =>
        [-1, 1].map((b) =>
          distance2(e.anchor, [center[0] + a * extent[0], center[1] + b * extent[1], center[2]]),
        ),
      ),
    );
    const scalar = e.ratioHeight
      ? ((2 * e.ratioHeight) / (Math.sqrt(4 * e.scale + far) + Math.sqrt(far))) ** 4
      : ((e.factor ?? 1) * e.scale) / (Math.sqrt(Math.PI) * (e.scale + far) ** 2);
    const affine = e.ratioHeight ? [1, 0, 0] : [h, e.law.n[0] * extent[0], e.law.n[1] * extent[1]];
    terms.push({
      center: center.slice(0, 2),
      half: extent,
      affine,
      base: base.map((x) => scalar * x),
      returned: returned.map((rgb) => rgb.map((x) => scalar * x)),
    });
  }
  ports.forEach(({ target }, j) => {
    if (target.node !== c.wallNode || j === (c.pair ^ 1)) return;
    add(
      target,
      x0.map((x) => x[j]),
      response.map((column) => column.map((x) => x[j])),
    );
    for (const e of supplied[j])
      add(
        e,
        e.rgb.map((v, k) => (target.face.color[k] ? v / target.face.color[k] : 0)),
        response.map(() => [0, 0, 0]),
      );
  });
  return terms;
}
function chebyshev(row, x) {
  let a = 0,
    b = 0;
  for (let j = row.length - 1; j >= 1; j--) {
    const next = 2 * x * a - b + row[j];
    b = a;
    a = next;
  }
  return row[0] + x * a - b;
}
function series(f, u, v) {
  let sum = 0;
  for (let i = 0; i < f.x.length; i++) sum += chebyshev(f.x[i], u) * chebyshev(f.y[i], v);
  return sum;
}
export function cavityLight(c, node, p, u, v) {
  if (node === c.paperNode) {
    const rgb = [0, 0, 0];
    for (const [i, f] of c.responses.entries()) {
      for (let k = 0; k < 3; k++)
        rgb[k] +=
          (i ? c.drive[i - 1][k] : 1) *
          Math.max(
            0,
            f.scale[k] * series(f.source[k], u, v) + series(f.returned[k], u, v) - f.allowance[k],
          );
    }
    return rgb;
  }
  if (node === c.wallNode) {
    const squared = c.vertices.map((q) => distance2(p, q)),
      far = Math.max(...squared);
    return c.wallPower.map((rhoMoments, k) =>
      Math.max(
        (c.gap ** 2 / (Math.PI * far ** 2)) *
          rhoMoments.reduce((sum, m, j) => sum + m * (3 - (2 * squared[j]) / far), 0),
        series(c.wallReturn[k].polynomial, u, v) - c.wallReturn[k].allowance,
      ),
    );
  }
  return [0, 0, 0];
}

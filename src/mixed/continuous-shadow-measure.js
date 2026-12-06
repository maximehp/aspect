// Exchange the order of integration between a planar floor strip and
// a finite emitter. In the common extrusion's axial core, a rounded
// shutter projects to an interval on the floor for each source point.
// The projected width is a difference of two clamped tangent intercepts.
import { dot, sub, at } from './geometry.js';
import { sourceMoments, clippedMoments } from './source-moment-field.js';
export function floorSourceMeasure({
  slats,
  gateActive,
  box,
  axis,
  travel,
  A,
  B,
  U,
  V,
  lamp,
  kernels,
  order,
}) {
  if (gateActive || !A.some((v) => Math.abs(v) === 1) || !B.some((v) => Math.abs(v) === 1)) return;
  const J = sourceMoments(Math.min(order, 4)),
    C = J.constant,
    add = J.add,
    neg = (a) => J.scale(a, -1),
    diff = (a, b) => add(a, neg(b)),
    mul = J.mul,
    sq = (a) => mul(a, a);
  const q0 = at(lamp.vertices[0], axis, (travel[0] + travel[1]) / 2),
    dt = (travel[1] - travel[0]) / 2;
  const coordinate = (n) =>
    add(
      C(dot(q0, n)),
      add(
        J.scale(J.variable(0), dot(U, n)),
        add(J.scale(J.variable(1), dot(V, n)), J.scale(J.variable(4), dt * dot(axis, n))),
      ),
    );
  const qx = coordinate(A),
    qy = coordinate(B),
    Y = dot(
      box.map((b) => b[0]),
      B,
    ),
    H = diff(qy, C(Y)),
    xAxis = A.findIndex((v) => v !== 0);
  const [L, R] = box[xAxis].map((x) => x * A[xAxis]).sort((a, b) => a - b);
  const extent = R - L,
    width = box.find((b, k) => !A[k] && !B[k])[1] - box.find((b, k) => !A[k] && !B[k])[0];
  if (!(extent > 0 && width > 0)) return;
  function range(p) {
    const r = p.norm - Math.abs(p.c[0]) + p.error + 1e-11;
    return [p.c[0] - r, p.c[0] + r];
  }
  function visibleExtreme(candidates, which) {
    return candidates.find((c) =>
      candidates.every((s) => s === c || range(J.scale(diff(s, c), which))[0] > 0),
    );
  }
  const bands = [];
  try {
    for (const slat of slats) {
      const left = [],
        right = [];
      for (const v of slat.core) {
        const x = diff(qx, C(dot(v, A))),
          y = diff(qy, C(dot(v, B))),
          den = diff(sq(y), C(slat.r ** 2));
        if (range(y)[0] <= slat.r) return;
        const root = J.scale(J.series(add(den, sq(x)), 0.5), slat.r),
          inv = J.series(den, -1),
          num = mul(x, y);
        left.push(diff(qx, mul(H, mul(add(num, root), inv))));
        right.push(diff(qx, mul(H, mul(diff(num, root), inv))));
      }
      const l = visibleExtreme(left, 1),
        h = visibleExtreme(right, -1);
      if (!l || !h) return;
      bands.push([l, h]);
    }
  } catch (e) {
    if (e instanceof RangeError) return;
    throw e;
  }
  bands.sort((a, b) => a[0].c[0] - b[0].c[0]);
  const union = [];
  for (const b of bands) {
    const prev = union.at(-1);
    if (!prev || range(diff(b[0], prev[1]))[0] > 0) {
      union.push(b);
      continue;
    }
    if (range(diff(b[0], prev[1]))[1] >= 0 || range(diff(b[0], prev[0]))[0] < 0) return;
    const gap = range(diff(b[1], prev[1]));
    if (gap[0] > 0) prev[1] = b[1];
    else if (gap[1] > 0) return;
  }
  const edges = union.map((pair) =>
    pair.map((p) => ({
      error: p.error,
      terms: J.powers.flatMap(([u, v, , , t], i) => (p.c[i] ? [{ u, v, t, c: p.c[i] }] : [])),
    })),
  );
  function clamped(edge, t) {
    const affine = [0, 0, 0];
    let err = edge.error + 2e-10;
    for (const q of edge.terms) {
      const value = q.c * t ** q.t;
      if (q.u + q.v > 1) err += Math.abs(value);
      else affine[q.u ? 1 : q.v ? 2 : 0] += value;
    }
    function positive(s) {
      const [a, b, c] = affine,
        M = clippedMoments(a - s, b, c, 1);
      return (a - s) * M[0][0] + b * M[1][0] + c * M[0][1];
    }
    return [L + positive(L) - positive(R), err];
  }
  return {
    stats: {
      edges: 2 * edges.length,
      terms: edges.flat().reduce((n, e) => n + e.terms.length, 0),
      ...J.stats,
    },
    at(t) {
      if (!(t >= travel[0] && t <= travel[1])) return;
      let clear = extent,
        error = 1e-10;
      const normalized = dt ? (t - (travel[0] + travel[1]) / 2) / dt : 0;
      let sideWidths;
      for (const [l, r] of edges) {
        const a = clamped(l, normalized),
          b = clamped(r, normalized);
        if (edges.length === 1)
          sideWidths = [
            [a[0] - L, a[1]],
            [R - b[0], b[1]],
          ].map(([w, e]) => [Math.max(0, w - e - 1e-10), Math.min(extent, w + e + 1e-10)]);
        clear -= b[0] - a[0];
        error += a[1] + b[1];
      }
      const area = [Math.max(0, clear - error), Math.min(extent, clear + error)].map((x) => width * x);
      const supply = [0, 1].map((side) =>
        kernels.map((f) => {
          const spread = f.norm - Math.abs(f.c[0]) + f.error + 1e-12 * f.norm;
          return area[side] * Math.max(0, f.c[0] + (side ? spread : -spread));
        }),
      );
      return { area, supply, sideWidths };
    },
  };
}

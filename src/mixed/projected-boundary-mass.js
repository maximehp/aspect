// Stokes on the unit direction sphere. Only the authored perimeter is
// needed. Reuse the same vector measure for every collecting normal
// whose positive hemisphere contains this aperture.
import { interval as I, add, mul, div, pi, sqrt, angle } from '../elementary-interval.js';
const axes = [0, 1, 2],
  one = I(1);
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const minus = (a, b) => a.map((v, j) => sub(v, b[j]));
const dot = (a, b) => axes.reduce((s, j) => add(s, mul(a[j], b[j])), I(0));
const cross = (a, b) =>
  axes.map((i) => {
    const j = (i + 1) % 3,
      k = (i + 2) % 3;
    return sub(mul(a[j], b[k]), mul(a[k], b[j]));
  });
const abs = (v) => [Math.max(0, v[0], -v[1]), Math.max(-v[0], v[1])];
const square = (v) => mul(abs(v), abs(v));
const norm2 = (v) => v.reduce((s, x) => add(s, square(x)), I(0));
// For x=tan²(theta), theta/tan(theta) = integral_0^1 1/(1+x t²) dt.
// Jensen at E[t²]=1/3 and the endpoint chord bound it simultaneously.
// Both hold for the entire acute cone. No angular samples or root solve.
export function boundaryCoefficient(p, q, edge) {
  const d = dot(p, q);
  if (!(d[0] > 0)) return;
  const w = cross(p, edge),
    x = div(norm2(w), square(d));
  if (!(x[1] >= 0 && Number.isFinite(x[1]))) return;
  const third = div(one, I(3));
  const lo = div(one, add(one, mul(third, x)))[0];
  const hi = sub(one, mul(third, sub(one, div(one, add(one, x)))))[1];
  const scale = div([lo, hi], d);
  return w.map((v) => mul(v, scale));
}
export function projectedBoundaryMass(points) {
  const edges = points.map((p, i) => minus(points[(i + 1) % points.length], p));
  return (cell) => {
    const v = points.map((p) => minus(p, cell));
    let sum = axes.map(() => I(0));
    for (let i = 0; i < v.length; i++) {
      const a = boundaryCoefficient(v[i], v[(i + 1) % v.length], edges[i]);
      if (!a) return;
      sum = sum.map((q, j) => add(q, a[j]));
    }
    const moment = sum.map((q) => div(q, mul(I(2), pi)));
    return (n) => {
      if (v.some((p) => dot(n, p)[0] < 0)) return;
      const range = abs(dot(moment, n));
      return Number.isFinite(range[1]) ? range : undefined;
    };
  };
}
export function sheetBoundaryMass(chart) {
  const [u, v] = [chart.axisU, chart.axisV].map((a) => a.map(I));
  const points = [
    [-1, -1],
    [1, -1],
    [1, 1],
    [-1, 1],
  ].map(([a, b]) => chart.center.map((x, j) => add(I(x), add(mul(I(a), u[j]), mul(I(b), v[j])))));
  return projectedBoundaryMass(points);
}

// Retain only numerical proofs used by the latest construction. Clearance,
// ownership, material and source strength are decided again by the caller.
// A contact queried after construction never adds a resident entry.
export function apertureMeasures(previous) {
  let current = { parts: new Map(), values: new Map(), next: previous?.next ?? 0 };
  const work = { built: 0, reused: 0, shared: 0, keyCharacters: 0 };
  // Many proofs have identical physical endpoints. Intern each entire
  // numeric operand by equality. Reuse IDs only for identical operands.
  function measure(inputs, evaluate) {
    if (!current) return evaluate();
    const ids = [];
    for (const input of inputs) {
      const part = JSON.stringify(input);
      if (!part || part.includes('null')) return evaluate();
      let id = current.parts.get(part);
      if (id === undefined) {
        id = previous?.parts.get(part) ?? current.next++;
        current.parts.set(part, id);
        work.keyCharacters += part.length;
      }
      ids.push(id);
    }
    const key = ids.join(',');
    if (current.values.has(key)) {
      work.shared++;
      return current.values.get(key);
    }
    const prior = previous?.values.get(key);
    const value = prior ?? evaluate();
    if (prior === undefined) work.built++;
    else work.reused++;
    current.values.set(key, value);
    work.keyCharacters += key.length;
    return value;
  }
  function finish(owner) {
    if (owner) owner.apertureMeasures = current;
    current = previous = undefined;
  }
  return { measure, finish, work };
}

export function projectedArc(a, b, n, edge = minus(b, a)) {
  const w = cross(a, edge),
    length = sqrt(norm2(w));
  if (!(length[0] > 0)) return;
  const arc = sub(mul(I(0.5), pi), angle(div(dot(a, b), length)));
  return mul(dot(w, n), div(arc, length));
}

// For a clear convex planar source of constant radiance and fixed
// receiving normal n the minimum over a convex receiver occurs at a
// vertex. Lift the sender y by 0 < z < n.(y-x). The inverse fourth
// power of distance is (-1/4)-concave jointly in (x,y,z). Integrating
// three coordinates gives a reciprocal-convex marginal. Multiplication
// by the positive affine sender height preserves convex superlevels.
// Signed projected area is a lower even if the receiving horizon cuts
// the source. Require the emitting side at every extreme position.
export function convexPupilFloor(points, normal, retained) {
  const edges = points.map((p, j) => minus(points[(j + 1) % points.length], p));
  const orientation = dot(cross(edges[0], edges[1]), normal);
  const sign = orientation[0] > 0 ? -1 : orientation[1] < 0 ? 1 : 0;
  function measure(cell, n) {
    const v = points.map((p) => minus(p, cell));
    const h = dot(normal, v[0]);
    if (h[0] >= 0) return [0, 0];
    if (!sign || h[1] >= 0) return [0, 1];
    const side = v.map((r) => dot(n, r));
    if (side.every((x) => x[1] <= 0)) return [0, 0];
    const complete = side.every((x) => x[0] >= 0);
    const clip = !complete && side.every((x) => x[0] > 0 || x[1] < 0);
    let total = I(0),
      entry,
      exit;
    function include(a, b, edge) {
      const arc = projectedArc(a, b, n, edge);
      if (!arc) return false;
      total = add(total, arc);
      return true;
    }
    for (let j = 0; j < v.length; j++) {
      const k = (j + 1) % v.length;
      let a = v[j],
        b = v[k],
        edge = edges[j];
      if (clip) {
        const from = side[j][0] > 0,
          to = side[k][0] > 0;
        if (!from && !to) continue;
        if (from !== to) {
          const inside = from ? a : b,
            outside = from ? b : a;
          const positive = from ? side[j] : side[k],
            negative = from ? side[k] : side[j];
          const t = div(positive, sub(positive, negative));
          const cut = inside.map((x, i) => add(x, mul(t, sub(outside[i], x))));
          if (from) exit = b = cut;
          else entry = a = cut;
          edge = minus(b, a);
        }
      }
      if (!include(a, b, edge)) return [0, 1];
    }
    // The positive hemisphere contributes its own great-circle arc.
    // Convexity leaves at most one entry and one exit.
    if (clip && (!entry || !exit || !include(exit, entry, minus(entry, exit)))) return [0, 1];
    const value = div(mul(I(sign), total), mul(I(2), pi));
    if (!Number.isFinite(value[0] + value[1])) return [0, 1];
    const lower = Math.max(0, value[0]);
    const upper = complete || clip ? Math.min(1, value[1]) : 1;
    return lower <= upper ? [lower, upper] : [0, 1];
  }
  const at = (cell, n) => measure(cell, n)[0];
  function minimum(vertices, n) {
    let floor = 1;
    for (const p of vertices) {
      floor = Math.min(floor, at(p, n));
      if (!floor) break;
    }
    return floor;
  }
  const across = retained
    ? (vertices, n) => retained.measure([points, normal, vertices, n], () => minimum(vertices, n))
    : minimum;
  return { at, measure, across };
}

// Endpoint incidence for the open segment between two surface positions.
// The compiled inequalities contain only authored geometry. Point lighting
// binds one endpoint once. Mutual transfer uses the same two-point relation.
import { sheetChart } from './sheet-geometry.js';
import { exact, subQ, mulQ } from './authored-scalar.js';
import { exactBoxGeometry } from './rounded-box.js';
import { supportForm, planeExtrema } from './shape-support.js';
import { point, plane, cross, dot, primitive, abs } from './projective-geometry.js';

export function sheetVertices(shape) {
  const s = sheetChart(shape),
    c = point(s.center),
    u = point(s.axisU),
    v = point(s.axisV);
  return [
    [-1n, -1n],
    [1n, -1n],
    [1n, 1n],
    [-1n, 1n],
  ].map(([a, b]) =>
    primitive([
      ...c.slice(0, 3).map((x, k) => x * u[3] * v[3] + a * u[k] * c[3] * v[3] + b * v[k] * c[3] * u[3]),
      c[3] * u[3] * v[3],
    ]),
  );
}
export function sheetForms(s) {
  const chart = sheetChart(s);
  const c = point(chart.center),
    u = point(chart.axisU),
    v = point(chart.axisV);
  const n = cross(u, v);
  if (n.every((x) => !x)) throw RangeError('Degenerate sheet');
  const sides = [];
  for (const [axis, inward] of [
    [u, cross(v, n)],
    [v, cross(n, u)],
  ]) {
    const width = dot(inward, axis);
    for (const sign of [-1n, 1n]) {
      const row = inward.map((x) => sign * x * c[3] * axis[3]);
      sides.push(primitive([...row, width * c[3] - sign * dot(inward, c) * axis[3]]));
    }
  }
  return { support: plane(n, c), sides };
}

// Nonnegative affine inequalities on 0<t<1. Compare the exact crossing
// order of every entering and leaving constraint without computing a hit.
const integers = {
  from: (x) => x,
  add: (a, b) => a + b,
  sub: (a, b) => a - b,
  mul: (a, b) => a * b,
  sign: (x) => (x < 0n ? -1 : x > 0n ? 1 : 0),
};
function admitsInterior(pairs, R = integers) {
  const entering = [],
    leaving = [];
  for (const [a, b] of pairs) {
    const x = R.sign(a),
      y = R.sign(b);
    if (x < 0 || y < 0) {
      if (x <= 0 && y <= 0) return false;
      (x < 0 ? entering : leaving).push([a, b]);
    }
  }
  return entering.every(([a, b]) => leaving.every(([c, d]) => R.sign(R.sub(R.mul(b, c), R.mul(a, d))) >= 0));
}

export function boundSheet(sheet, eye) {
  const h = dot(sheet.support, eye);
  if (!h) return { onPlane: true, sides: sheet.sides.map((g) => dot(g, eye)) };
  const sign = h < 0n ? -1n : 1n;
  return {
    behind: sheet.support.map((x) => -sign * x),
    sides: sheet.sides.map((g) => {
      const e = dot(g, eye);
      return primitive(g.map((v, k) => sign * (h * v - e * sheet.support[k])));
    }),
  };
}

function solidForms(shape) {
  const { axes, center, halfSize, radius } = exactBoxGeometry(shape);
  const core = halfSize.map((v) => subQ(v, radius));
  const rows = axes.flatMap((axis) => [
    ...axis,
    axis.reduce((c, x, k) => subQ(c, mulQ(x, center[k])), exact(0)),
  ]);
  const coefficients = point([...rows, ...core, radius]);
  const features = [[]];
  for (const h of core) {
    const prev = features.splice(0);
    for (const f of prev) for (const s of h.n ? [null, -1n, 1n] : [0n]) features.push([...f, s]);
  }
  return {
    rows: [0, 1, 2].map((k) => coefficients.slice(4 * k, 4 * k + 4)),
    core: coefficients.slice(12, 15),
    radius: coefficients[15],
    features,
  };
}
function solidBetween(s, start, end, R = integers) {
  const { add, sub, mul, from, sign } = R,
    zero = from(0n);
  const cmp = (a, b) => sign(sub(a, b)),
    absValue = (a) => (sign(a) < 0 ? sub(zero, a) : a);
  const w = mul(start.w, end.w),
    o = start.x.map((x) => mul(x, end.w)),
    p = end.x.map((x) => mul(x, start.w));
  const core = s.core.map((x) => mul(from(x), w)),
    radius = mul(from(s.radius), w),
    rs = mul(radius, radius),
    d = p.map((x, k) => sub(x, o[k]));
  for (let k = 0; k < 3; k++) {
    const h = add(core[k], radius),
      lo = sub(zero, h);
    if ((cmp(o[k], h) > 0 && cmp(p[k], h) > 0) || (cmp(o[k], lo) < 0 && cmp(p[k], lo) < 0)) return false;
  }
  const distance = (x) =>
    x.reduce((sum, v, k) => {
      const e = sub(absValue(v), core[k]);
      return sign(e) > 0 ? add(sum, mul(e, e)) : sum;
    }, zero);
  if (cmp(distance(o), rs) < 0 || cmp(distance(p), rs) < 0) return true;
  // An interior minimum is stationary on a nearest native core feature.
  for (const feature of s.features) {
    let A = zero,
      B = zero,
      C = zero;
    const free = [];
    feature.forEach((orientation, k) => {
      if (orientation === null) {
        free.push(k);
        return;
      }
      const e = sub(o[k], mul(from(orientation), core[k]));
      A = add(A, mul(d[k], d[k]));
      B = add(B, mul(e, d[k]));
      C = add(C, mul(e, e));
    });
    if (!sign(A)) {
      if (
        cmp(C, rs) <= 0 &&
        admitsInterior(
          free.flatMap((k) => [
            [sub(core[k], o[k]), sub(core[k], p[k])],
            [add(core[k], o[k]), add(core[k], p[k])],
          ]),
          R,
        )
      )
        return true;
    } else if (
      sign(B) < 0 &&
      sign(add(A, B)) > 0 &&
      cmp(mul(A, sub(C, rs)), mul(B, B)) <= 0 &&
      free.every((k) => cmp(absValue(sub(mul(A, o[k]), mul(B, d[k]))), mul(A, core[k])) <= 0)
    )
      return true;
  }
  return false;
}
const local = (s, p) => ({ w: p[3], x: s.rows.map((row) => dot(row, p)) });
// Sign is negative inside a solid, zero on material and positive in open space.
export function materialSide(g, position) {
  const p = point(position);
  if (g.sheet) return !dot(g.sheet.support, p) && g.sheet.sides.every((l) => dot(l, p) >= 0n) ? 0 : 1;
  const { w, x } = local(g.solid, p);
  const d =
    x.reduce((sum, v, k) => {
      const e = abs(v) - w * g.solid.core[k];
      return e > 0n ? sum + e * e : sum;
    }, 0n) -
    (w * g.solid.radius) ** 2n;
  return d < 0n ? -1 : d > 0n ? 1 : 0;
}
const pairs = [
  [0, 1],
  [0, 2],
  [0, 3],
  [1, 2],
  [1, 3],
  [2, 3],
];
function wedge(a, b, R = integers) {
  return pairs.map(([i, j]) => R.sub(R.mul(a[i], b[j]), R.mul(a[j], b[i])));
}
export function compileIncidence(shapes) {
  return shapes.map((s, owner) => {
    if (s.axes) return { owner, solid: solidForms(s), support: supportForm(s) };
    const sheet = sheetForms(s);
    return {
      owner,
      sheet,
      vertices: sheetVertices(s),
      edgeForms: sheet.sides.map((g) => primitive(wedge(sheet.support, g))),
    };
  });
}
function bind(g, e) {
  return g.sheet ? boundSheet(g.sheet, e) : local(g.solid, e);
}
export function bindIncidence(geometry, eye) {
  const e = point(eye);
  return { groups: geometry.map((g) => ({ ...g, bound: bind(g, e) })) };
}
function occludes(g, b, p, R = integers) {
  const form =
    R === integers
      ? (l) => dot(l, p)
      : (l) => l.reduce((z, v, k) => R.add(z, R.mul(R.from(v), p[k])), R.from(0n));
  if (g.solid) {
    const start = R === integers ? b : { w: R.from(b.w), x: b.x.map(R.from) };
    return solidBetween(g.solid, start, { w: p[3], x: g.solid.rows.map(form) }, R);
  }
  if (b.onPlane)
    return (
      !R.sign(form(g.sheet.support)) &&
      admitsInterior(
        g.sheet.sides.map((l, k) => [R.from(b.sides[k]), form(l)]),
        R,
      )
    );
  return R.sign(form(b.behind)) > 0 && b.sides.every((l) => R.sign(form(l)) >= 0);
}
export function obstructed(domain, position, owner, field) {
  const R = field ?? integers,
    p = field ? [...position.map(field.from), field.from(1n)] : point(position);
  return domain.groups.some((g) => g.owner !== owner && occludes(g, g.bound, p, R));
}
// For a fixed eye the shadow behind a convex opaque body is convex.
// One and the same blocker must exclude all corners of the footprint.
export function excludesPolygon(domain, polygon, owner) {
  return domain.groups.some((g) => g.owner !== owner && polygon.every((p) => occludes(g, g.bound, p)));
}
export function mutuallyObstructed(geometry, a, positionA, b, positionB, extension) {
  const R = extension ?? integers;
  const coords = (x) => (extension ? [...x.map(R.from), R.from(1n)] : point(x));
  const e = coords(positionA),
    p = coords(positionB),
    line = wedge(e, p, R);
  const form = extension
    ? (l, x) => l.reduce((z, v, k) => R.add(z, R.mul(R.from(v), x[k])), R.from(0n))
    : dot;
  const local = (s) => (x) => ({ w: x[3], x: s.rows.map((l) => form(l, x)) });
  return geometry.some((g) => {
    if (g.owner === a || g.owner === b) return false;
    if (g.solid) {
      const values = local(g.solid);
      return solidBetween(g.solid, values(e), values(p), R);
    }
    const h = R.sign(form(g.sheet.support, e)),
      k = R.sign(form(g.sheet.support, p));
    if (!h && !k)
      return admitsInterior(
        g.sheet.sides.map((l) => [form(l, e), form(l, p)]),
        R,
      );
    if (h * k >= 0) return false;
    return g.edgeForms.every((l) => h * R.sign(form(l, line)) >= 0);
  });
}

// A convex blocker's shadow is convex with either endpoint fixed. Hence
// one blocker covering every corner pair covers the full product of sheets.
// For a curved target, minimize each bound sheet inequality on the true solid.
export function zeroExchange(geometry, i, j) {
  if (i === j) return true;
  let a = geometry[i],
    b = geometry[j];
  if (!a.sheet) [a, b] = [b, a];
  if (!a.sheet) return false;
  if (b.sheet && b.vertices.every((v) => !dot(a.sheet.support, v))) return true;
  return geometry.some((g) => {
    if (g.owner === i || g.owner === j) return false;
    if (b.sheet)
      return a.vertices.every((e) => {
        const h = bind(g, e);
        return b.vertices.every((p) => occludes(g, h, p));
      });
    if (!g.sheet) return false;
    return a.vertices.every((e) => {
      const h = boundSheet(g.sheet, e);
      return (
        !h.onPlane &&
        planeExtrema(b.support, h.behind)[0] > 0 &&
        h.sides.every((l) => planeExtrema(b.support, l)[0] >= 0)
      );
    });
  });
}
export function overlappingSheets(a, b) {
  if (!a.sheet || !b.sheet || b.vertices.some((v) => dot(a.sheet.support, v))) return false;
  const separates = (s, t) => s.sheet.sides.some((l) => t.vertices.every((v) => dot(l, v) <= 0n));
  return !separates(a, b) && !separates(b, a);
}

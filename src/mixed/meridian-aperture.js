// Projected measure of all entrance directions whose conserved orbit plane
// meets a finite union of planar donor rectangles. The true occupied exits
// are a subset. A zero applies jointly to front reflection and every return.
import { exact, addQ, subQ, mulQ, dotQ, crossQ } from '../authored-scalar.js';
import { interval as I, add, div, mul, sqrt } from '../elementary-interval.js';
import { affineApertureMeasure } from './affine-aperture-measure.js';

const vec = (v) => v.map(exact);
const minus = (a, b) => a.map((x, i) => subQ(x, b[i]));
const sum = (a, b) => a.map((x, i) => addQ(x, b[i]));
const neg = (a) => a.map((q) => ({ n: -q.n, d: q.d }));
const finite = (v) => v?.length === 3 && v.every(Number.isFinite);
const sign = (q) => (q.n > 0n ? 1 : q.n < 0n ? -1 : 0);

// Both constraints describe convex circular cones: all entrance directions
// lie in the forward cone about C-B, and their unnormalized moments in a
// common cone about +/-up. It suffices to bound their four generators.
export function apertureOrbitBounds(ball, position, aperture, up, work = {}) {
  if (![position, aperture?.center, aperture?.axisU, aperture?.axisV].every(finite)) return;
  const negative = ([l, h]) => [-h, -l];
  const subtract = (a, b) => add(a, negative(b));
  const dot = (a, b) => a.reduce((s, x, k) => add(s, mul(x, b[k])), I(0));
  const cross = (a, b) =>
    a.map((_, i) => subtract(mul(a[(i + 1) % 3], b[(i + 2) % 3]), mul(a[(i + 2) % 3], b[(i + 1) % 3])));
  const v = position.map((x, k) => subtract(I(x), I(ball.center[k])));
  const offset = aperture.center.map((x, k) => subtract(I(x), I(position[k])));
  const corners = [],
    moments = [];
  let impact = 0,
    axial = 1,
    previousSign;
  for (const [u, w] of [
    [1, 1],
    [-1, 1],
    [-1, -1],
    [1, -1],
  ]) {
    work.apertureCornerTests = (work.apertureCornerTests ?? 0) + 1;
    const q = offset.map((x, k) => add(add(x, I(u * aperture.axisU[k])), I(w * aperture.axisV[k])));
    if (!(dot(v, q)[1] < 0)) return;
    const m = cross(v, q),
      m2 = dot(m, m),
      q2 = dot(q, q);
    const bound = sqrt(div(m2, q2))[1];
    if (!Number.isFinite(bound)) return;
    work.impactRoots = (work.impactRoots ?? 0) + 1;
    impact = Math.max(impact, bound);
    const s = m[up][0] > 0 ? 1 : m[up][1] < 0 ? -1 : 0;
    if (!s || (previousSign !== undefined && previousSign !== s) || m2[0] <= 0) axial = 0;
    if (axial > 0) axial = Math.min(axial, div(mul(m[up], m[up]), m2)[0]);
    previousSign = s;
    moments.push(m);
    corners.push(q);
  }
  work.heightRoots = 1;
  const span = mul(I(ball.radius), sqrt(add(I(1), I(-Math.max(0, axial)))));
  return {
    insidePupil: impact < ball.radius,
    impact: Math.min(ball.radius, impact),
    axialReach: span[1],
    bottom: add(I(ball.center[up]), [-span[1], -span[0]])[0],
    excludesParts(parts, counters) {
      // For fixed donor position this sign is affine over the aperture.
      // For each aperture corner it is affine over the donor box.
      return parts.every((p) => {
        const box = p.map((x, k) => subtract(x, I(ball.center[k])));
        let side;
        for (const m of moments) {
          counters.cornerBoxForms = (counters.cornerBoxForms ?? 0) + 1;
          const h = dot(m, box),
            s = h[0] > 0 ? 1 : h[1] < 0 ? -1 : 0;
          if (!s || (side !== undefined && s !== side)) return false;
          side = s;
        }
        return true;
      });
    },
    membership() {
      const planes = corners.map((q, j) => {
        const n = cross(q, corners[(j + 1) % 4]),
          h = dot(n, offset);
        return h[0] > 0 ? n : h[1] < 0 ? n.map(negative) : undefined;
      });
      if (planes.some((p) => !p)) return;
      return containsPlanes(planes, position.slice());
    },
  };
}

export function donorMeridianMeasure(center, parts, position, aperture, axis, side = 1) {
  if (
    ![center, position, aperture?.center, aperture?.axisU, aperture?.axisV].every(finite) ||
    ![0, 1, 2].includes(axis) ||
    ![-1, 1].includes(side)
  )
    return;
  const B = vec(position),
    C = vec(center),
    v = minus(B, C);
  const chart = Object.fromEntries(['center', 'axisU', 'axisV'].map((n) => [n, vec(aperture[n])]));
  const offset = minus(chart.center, B),
    face = crossQ(chart.axisU, chart.axisV);
  if (!v.some((q) => q.n) || !dotQ(face, offset).n) return;
  const row = (e) => [offset, chart.axisU, chart.axisV].map((p) => dotQ(e, p));
  const horizon = [offset, chart.axisU, chart.axisV].map((a) => mulQ(a[axis], exact(side)));
  const groups = [],
    edges = [];
  const work = { donorCorners: 0, wholeApertureExclusions: 0, meridianSectors: 0, edgeIntegrals: 0 };
  let unrestricted = false,
    mass = [0, 0];
  for (const part of parts) {
    const corners = part.reduce(
      (pts, [lo, hi]) => pts.flatMap((p) => (lo === hi ? [lo] : [lo, hi]).map((x) => [...p, exact(x)])),
      [[]],
    );
    const forms = corners.map((p) => crossQ(v, minus(p, C)));
    work.donorCorners += forms.length;
    // An affine form has its extrema at physical aperture corners.
    const fixed = forms.map((e) => {
      const [c, a, b] = row(e);
      const width = addQ(a.n < 0n ? subQ(exact(0), a) : a, b.n < 0n ? subQ(exact(0), b) : b);
      return subQ(c, width).n > 0n ? 1 : addQ(c, width).n < 0n ? -1 : 0;
    });
    if (fixed.every((k) => k === 1) || fixed.every((k) => k === -1)) {
      work.wholeApertureExclusions++;
      continue;
    }
    if (forms.some((e) => !e.some((q) => q.n)) || (fixed.includes(1) && fixed.includes(-1))) {
      unrestricted = true;
      break;
    }
    groups.push(forms);
    for (const e of forms) {
      const p = crossQ(e, v);
      edges.push(p, neg(p));
    }
  }
  function integrate(cuts) {
    const area = affineApertureMeasure(chart, [horizon, ...cuts], B.map(I), axis);
    work.edgeIntegrals += area.edges;
    if (area.mass[1] > 0) mass = add(mass, area.mass);
  }
  if (unrestricted) integrate([]);
  else if (edges.length) {
    // Order the physical meridians about B-C. Between successive endpoints
    // every corner sign is fixed. The sum of the bounding rays is an exact
    // interior witness, independent of angular sampling or precision budgets.
    const base = edges[0],
      turn = (a, b) => sign(dotQ(v, crossQ(a, b)));
    const half = (p) => (turn(base, p) > 0 || (!turn(base, p) && dotQ(base, p).n > 0n) ? 0 : 1);
    edges.sort((a, b) => half(a) - half(b) || -turn(a, b));
    const rays = edges.filter((p, i) => !i || half(edges[i - 1]) !== half(p) || turn(edges[i - 1], p));
    for (let j = 0; j < rays.length; j++) {
      const a = rays[j],
        b = rays[(j + 1) % rays.length];
      const left = crossQ(v, a),
        right = crossQ(b, v);
      const mid = turn(a, b) ? sum(a, b) : left;
      work.meridianSectors++;
      if (
        groups.some((forms) => {
          const signs = forms.map((e) => sign(dotQ(e, mid)));
          return Math.min(...signs) <= 0 && Math.max(...signs) >= 0;
        })
      )
        integrate([row(left), row(right)]);
    }
  }
  return {
    projectedMass: [Math.max(0, mass[0]), Math.min(1, mass[1])],
    excludedClosedDomain: work.wholeApertureExclusions === parts.length,
    work,
  };
}

// Clear lossless sphere, half-moment input. The summed unpolarized
// reflectance and transmittance are one at every impact. The gate sign
// survives every exit, so the complete radiance integrates on a single
// intersection of the physical aperture, moment half-space and horizon.
export function halfMomentAperture(ball, gate, position, aperture, axis, side = 1) {
  if (!finite(position) || ![0, 1, 2].includes(axis) || ![-1, 1].includes(side)) return;
  const orbit = apertureOrbitBounds(ball, position, aperture, axis);
  if (!orbit?.insidePupil) return;
  const B = vec(position),
    v = minus(B, vec(ball.center));
  if (subQ(dotQ(v, v), mulQ(exact(ball.radius), exact(ball.radius))).n <= 0n) return;
  const chart = Object.fromEntries(['center', 'axisU', 'axisV'].map((n) => [n, vec(aperture[n])]));
  const q = [minus(chart.center, B), chart.axisU, chart.axisV];
  if (!dotQ(q[0], crossQ(q[1], q[2])).n) return;
  const n = crossQ(vec(gate), v),
    cuts = [q.map((a) => dotQ(a, n)), q.map((a) => mulQ(a[axis], exact(side)))];
  return affineApertureMeasure(chart, cuts, B.map(I), axis);
}

// Bind the exact-zero donor response on the entire closed angular domain.
// Strict interval tests at read time leave numerically ambiguous rim points
// to the original field. No inverse roots or transfer integration per read.
export function insideAperture(position, chart) {
  const B = vec(position),
    d = minus(vec(chart.center), B),
    u = vec(chart.axisU),
    w = vec(chart.axisV);
  const corners = [
    [u, w],
    [neg(u), w],
    [neg(u), neg(w)],
    [u, neg(w)],
  ].map(([a, b]) => sum(sum(d, a), b));
  const planes = corners.map((q, j) => {
    const n = crossQ(q, corners[(j + 1) % 4]),
      s = sign(dotQ(d, n));
    return s === 0 ? undefined : (s > 0 ? n : neg(n)).map(I);
  });
  if (planes.some((p) => !p)) return;
  return containsPlanes(planes, position);
}
function containsPlanes(planes, position) {
  return (point, work = {}) => {
    const v = point.map((x, i) => add(I(x), I(-position[i])));
    for (const n of planes) {
      work.apertureSideTests = (work.apertureSideTests ?? 0) + 1;
      const value = n.reduce((s, e, k) => add(s, mul(e, v[k])), I(0));
      if (!(value[0] > 0)) return false;
    }
    return true;
  };
}

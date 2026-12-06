// Perspective of a rounded prism extruded along a world axis. Its true
// cross-section gives tangent slopes for all longitudinal positions in the
// core. The two rounded ends lie between the core and exterior slab bounds.
import { exactBoxGeometry } from '../rounded-box.js';
import { exact, addQ, subQ, mulQ, divQ, absQ, crossQ, dotQ } from '../authored-scalar.js';
import { interval as I, add, mul, div, sqrt } from '../elementary-interval.js';
const dims = [0, 1, 2],
  sub = (a, b) => add(a, [-b[1], -b[0]]);
const square = (a) => {
  const r = [Math.max(0, a[0], -a[1]), Math.max(-a[0], a[1])];
  return mul(r, r);
};
const dot = (a, b) => a.reduce((s, x, i) => add(s, mul(x, b[i])), I(0));
export function shutterAngularShadow(shape, k, sign) {
  const { center, axes, halfSize, radius } = exactBoxGeometry(shape);
  const t = dims.find(
    (j) =>
      j !== k &&
      axes.some((row) => row[j].n && dims.every((a) => a === j || !row[a].n)) &&
      axes.filter((row) => row[j].n).length === 1,
  );
  if (t === undefined) return;
  const j = dims.find((a) => a !== k && a !== t),
    axial = axes.findIndex((row) => row[t].n);
  const ids = dims.filter((i) => i !== axial),
    dual = dims.map((i) => crossQ(axes[(i + 1) % 3], axes[(i + 2) % 3]));
  const det = dotQ(dual[0], axes[0]);
  if (!det.n) return;
  const inverse = dual.map((col) => col.map((v) => divQ(v, det)));
  const core = halfSize.map((h) => subQ(h, radius)),
    r = I(radius),
    r2 = square(r);
  const U = ids.map((i) => I(inverse[i][j])),
    D = ids.map((i) => I(mulQ(exact(-sign), inverse[i][k])));
  const dd = dot(D, D),
    ud = dot(U, D);
  const determinant = square(sub(mul(U[0], D[1]), mul(U[1], D[0])));
  const centres = [-1, 1].flatMap((a) =>
    [-1, 1].map((b) =>
      dims.map((v) =>
        I(ids.reduce((s, i, n) => addQ(s, mulQ(mulQ(exact(n ? b : a), core[i]), inverse[i][v])), center[v])),
      ),
    ),
  );
  const axialExtent = mulQ(halfSize[axial], absQ(inverse[axial][t]));
  const coreExtent = mulQ(core[axial], absQ(inverse[axial][t]));
  const edges = (h) => [I(subQ(center[t], h)), I(addQ(center[t], h))];
  const wide = edges(axialExtent),
    common = edges(coreExtent);
  // Orthogonal coordinate extent of the transformed circular fillet.
  const radial = mul(r, sqrt(dd))[1];
  // The norm of U-mD has second derivative det(U,D)^2 / |U-mD|^3.
  // Its global upper curvature is |D|^3 / |det(U,D)|. Tangency gives
  // a material contact and a quadratic outward remainder at any new slope.
  const C = div(mul(r, mul(dd, sqrt(dd))), mul(I(2), sqrt(determinant)));
  function contacts(base) {
    if (!base || !Number.isFinite(C[1])) return;
    const laws = [-1, 1].map((side, e) => {
      const m = base.outer[0][e],
        w = U.map((u, i) => sub(u, mul(I(m), D[i])));
      const len = sqrt(w.reduce((s, x) => add(s, square(x)), I(0)));
      if (len[0] <= 0) return;
      const n = w.map((x) => div(x, len));
      const rho = n.map((x) => mul(I(side), mul(r, x)));
      const dy = dot(U, rho),
        depth = dot(D, rho);
      const vertices = centres.map((c) => [add(c[j], dy), add(mul(I(-sign), c[k]), depth)]);
      return { m, side, vertices, n };
    });
    if (!laws.every(Boolean)) return;
    return (p, projection) => {
      if (!projection?.inner) return projection;
      const { distance, outer, inner } = projection;
      const K = mul(I(sign), p[k]);
      for (const [e, { m, side, vertices, n }] of laws.entries()) {
        const ranges = vertices.map(([y, d]) => div(sub(y, p[j]), add(K, d)));
        if (ranges.some((q) => !q.every(Number.isFinite))) continue;
        const extremum = side > 0 ? Math.max : Math.min;
        const support = [0, 1].map((i) => extremum(...ranges.map((q) => q[i])));
        let error = [0, div(mul(C, square(sub(support, I(m)))), distance)[1]];
        // At the support slope for the fixed contact, the remaining
        // support of the true fillet is exactly r*(|v|-n.v), v=U-mD.
        // Its conversion to slope lies between the two physical depths.
        // Rationalizing this loss keeps the sign and needs no new root.
        const v = U.map((x, i) => sub(x, mul(support, D[i])));
        const a = dot(n, v),
          b = sub(mul(n[0], v[1]), mul(n[1], v[0]));
        const abs = (x) => [Math.max(0, x[0], -x[1]), Math.max(-x[0], x[1])];
        const aa = abs(a),
          bb = abs(b);
        const major = [Math.max(aa[0], bb[0]), Math.max(aa[1], bb[1])];
        if (major[0] > 0) {
          const minor = [Math.min(aa[0], bb[0]), Math.min(aa[1], bb[1])];
          const m2 = square(minor),
            twice = mul(I(2), major);
          const excess = div(m2, twice);
          const lower = add(major, div(m2, add(twice, excess)))[0],
            upper = add(major, excess)[1];
          const denominator = add(a, [lower, upper]);
          if (denominator[0] > 0) {
            const loss = div(mul(r, square(b)), mul(denominator, distance));
            error = [Math.max(0, loss[0]), Math.min(error[1], loss[1])];
          }
        }
        if (side < 0) {
          inner[0][0] = Math.min(inner[0][0], sub(support, error)[1]);
          outer[0][0] = Math.max(outer[0][0], sub(support, error)[0]);
        } else {
          inner[0][1] = Math.max(inner[0][1], add(support, error)[0]);
          outer[0][1] = Math.min(outer[0][1], add(support, error)[1]);
        }
      }
      // Every ray in the axial core sees that same extruded cross-section.
      // Use common depths for both axial limits; the rounded ends may add light blockage.
      const ends = (edges, i) => div(sub(edges[i], p[t]), distance);
      outer[1] = [ends(wide, 0)[0], ends(wide, 1)[1]];
      inner[1] = [ends(common, 0)[1], ends(common, 1)[0]];
      return projection;
    };
  }
  return {
    j,
    t,
    centre: I(center[j])[0],
    // Axial sections of the inscribed solid give physical umbra witnesses.
    outerCorners: [-1, 1].flatMap((a) =>
      [-1, 1].flatMap((b) =>
        [-1, 1].map((c) =>
          dims.map((v) =>
            I(
              dims.reduce(
                (s, i) => addQ(s, mulQ(mulQ(exact([a, b, c][i]), halfSize[i]), inverse[i][v])),
                center[v],
              ),
            ),
          ),
        ),
      ),
    ),
    coreRows: centres.map((c) => common.map((z) => c.map((v, a) => (a === t ? z : v)))),
    referenceDepth:
      4 * ids.reduce((s, index, i) => s + I(halfSize[index])[1] * Math.max(-D[i][0], D[i][1]), 0),
    // In the receiver plane the normal of an emitter ray has components
    // (sign, lambda * faceSign) on (k,j). The rounded support is the
    // rectangular core plus r * |A + lambda B|. Its tangent at mid
    // has a quadratic remainder over the complete finite-emitter cone.
    pencilSection(range, faceSign, inverseSlope = true) {
      const mid = range[0] + (range[1] - range[0]) / 2,
        vertical = U.map((v) => mul(I(faceSign), v)),
        axial = D.map((v) => [-v[1], -v[0]]),
        B = inverseSlope ? vertical : axial,
        A = inverseSlope ? axial : vertical,
        line = (q) => B.map((b, i) => add(mul(q, b), A[i])),
        v = line(I(mid)),
        len = sqrt(v.reduce((sum, a) => add(sum, square(a)), I(0))),
        min = sqrt(line(range).reduce((sum, a) => add(sum, square(a)), I(0)))[0];
      if (!(len[0] > 0 && min > 0)) return;
      const dir = v.map((a) => div(mul(r, a), len));
      const err = div(mul(mul(r, dot(B, B)), square(sub(range, I(mid)))), mul(I(2), I(min)))[1];
      const dx = mul(I(-sign), dot(D, dir)),
        dy = dot(U, dir);
      const inner = [],
        outer = [];
      for (const side of [-1, 1])
        for (const c of centres) {
          const p = c.map((v, i) =>
            i === k ? add(v, mul(I(side), dx)) : i === j ? add(v, mul(I(side), dy)) : v,
          );
          inner.push(p);
          const axis = inverseSlope ? k : j,
            outward = inverseSlope ? sign : faceSign;
          outer.push(p.map((v, i) => (i === axis ? add(v, I(outward * side * err)) : v)));
        }
      return { inner, outer, axial: common, err };
    },
    contacts,
    project(p) {
      let l = Infinity,
        h = -Infinity,
        innerL = Infinity,
        innerH = -Infinity,
        dmin = Infinity,
        dmax = -Infinity;
      for (const c of centres) {
        const d = mul(I(sign), sub(p[k], c[k])),
          y = sub(c[j], p[j]);
        dmin = Math.min(dmin, sub(d, I(radial))[0]);
        dmax = Math.max(dmax, add(d, I(radial))[1]);
        const A = sub(square(d), mul(r2, dd));
        if (dmin <= 0 || A[0] <= 0) return;
        const B = sub(mul(d, y), mul(r2, ud));
        const tang = U.map((v, i) => sub(mul(d, v), mul(y, D[i])));
        const disc = mul(
          r2,
          sub(
            tang.reduce((s, x) => add(s, square(x)), I(0)),
            mul(r2, determinant),
          ),
        );
        if (disc[1] < 0) return;
        const root = sqrt([Math.max(0, disc[0]), disc[1]]);
        const low = div(sub(B, root), A),
          high = div(add(B, root), A);
        l = Math.min(l, low[0]);
        innerL = Math.min(innerL, low[1]);
        h = Math.max(h, high[1]);
        innerH = Math.max(innerH, high[0]);
      }
      const distance = [dmin, dmax];
      const low = div(sub(wide[0], p[t]), distance)[0],
        high = div(sub(wide[1], p[t]), distance)[1];
      const vmin = div(sub(common[0], p[t]), distance)[1],
        vmax = div(sub(common[1], p[t]), distance)[0];
      return {
        outer: [
          [l, h],
          [low, high],
        ],
        inner: [
          [innerL, innerH],
          [vmin, vmax],
        ],
        distance,
      };
    },
  };
}

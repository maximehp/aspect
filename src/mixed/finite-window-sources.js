// Unscattered finite-source radiance through the same physical pane. A
// signed boundary measure integrates the common visible angular domain of
// an entire receiving region, including disconnected shutter openings.
import { interval as I, add, mul, div, sqrt, pi, angle, beerEnclosure } from '../elementary-interval.js';
import { subQ, divQ, dotQ, crossQ } from '../authored-scalar.js';
import { collisionFootprintMoments } from './volume-collision-moments.js';
import { projectedApertureCorner } from './projected-aperture-primitive.js';
import { finitePupilMeasure } from './finite-pupil-measure.js';
import { clearBoxFlight } from './convex-flight-clearance.js';
import { paneMean } from './convex-air-supply.js';
const axes = [0, 1, 2],
  one = I(1),
  zero = () => [0, 0, 0],
  neg = (a) => [-a[1], -a[0]],
  sub = (a, b) => add(a, neg(b));
const dot = (a, b) => axes.reduce((v, j) => add(v, mul(a[j], b[j])), I(0));
const maxabs = ([a, b]) => Math.max(-a, b),
  mid = ([a, b]) => a / 2 + b / 2;
const prod = (a, b, e = 1) => (a && b ? Math.max(0, mul(I(a), I(b))[e]) : 0);
const plus = (a, b, e = 1) => (a && b ? Math.max(0, add(I(a), I(b))[e]) : a || b);
const intersection = (a, b) => [Math.max(a[0], b[0]), Math.min(a[1], b[1])];
const empty = (a) => !a || a.some(([l, h]) => l >= h);
const dual = (s) =>
  [crossQ(s.chart.axisV, s.normal), crossQ(s.normal, s.chart.axisU)].map((r) =>
    r.map((q) => I(divQ(q, dotQ(s.normal, s.normal)))),
  );
function planeWindow(sheet) {
  const rows = dual(sheet),
    axial = [sheet.chart.axisU, sheet.chart.axisV].every((v) => v.filter((q) => q.n).length === 1);
  function slopes(X, k, sign, t) {
    const delta = sheet.origin.map((v, j) => sub(v, X[j])),
      D = mul(I(sign), delta[k]);
    if (D[0] <= 0) return;
    if (axial && sheet.normal[k].n) {
      return t.map((j) => [
        div(sub(I(I(sheet.range[j][0])[1]), X[j]), D)[1],
        div(sub(I(I(sheet.range[j][1])[0]), X[j]), D)[0],
      ]);
    }
    // Each actual emitter side gives a linear inequality in the line
    // direction for a fixed origin. Its margin is affine over X, so the
    // eight extremal origins certify a centred square inside all four sides.
    const center = delta.map(mid),
      u = center.map((v) => v / (sign * center[k]));
    u[k] = sign;
    const dir = u.map(I),
      inc = neg(dot(sheet.unit, dir));
    if (inc[0] <= 0) return;
    let half = Infinity;
    function restrict(a) {
      const margin = dot(a, dir)[0],
        gradient = add(I(maxabs(a[t[0]])), I(maxabs(a[t[1]])))[1];
      if (margin <= 0) half = 0;
      else if (gradient > 0) half = Math.min(half, div(I(margin), I(gradient))[0]);
    }
    restrict(sheet.unit.map(neg));
    for (let i = 0; i < 8; i++) {
      const x = X.map((r, j) => sub(I(r[(i >> j) & 1]), sheet.origin[j])),
        H = dot(sheet.unit, x);
      if (H[0] <= 0) return;
      for (const row of rows)
        for (const side of [-1, 1]) {
          const v = row.map((q) => mul(I(side), q)),
            y = sub(one, dot(x, v));
          restrict(axes.map((j) => neg(add(mul(y, sheet.unit[j]), mul(H, v[j])))));
        }
    }
    return t.map((j) => [sub(I(u[j]), I(half))[1], add(I(u[j]), I(half))[0]]);
  }
  return { rows, slopes };
}
function shadow(o, X, k, sign, t, far, R) {
  const dist = mul(I(sign), sub(o[k], X[k])),
    d = [Math.max(0, dist[0]), Math.min(dist[1], far)];
  if (d[1] <= 0 || d[0] > d[1]) return;
  return t.map((j, i) => {
    const x = sub(o[j], X[j]),
      range =
        d[0] > 0
          ? div(x, d)
          : [x[0] > 0 ? div(I(x[0]), I(d[1]))[0] : -Infinity, x[1] < 0 ? div(I(x[1]), I(d[1]))[1] : Infinity];
    return intersection(R[i], range);
  });
}
export function apertureBoundary(R, shadows) {
  // Cancel the interior boundaries of the complement exactly by their
  // signed multiplicity, then evaluate the spherical primitives only at
  // surviving physical corners.
  const masks = shadows.filter((v) => !empty(v)).sort((a, b) => a[1][0] - b[1][0]);
  const knots = [...new Set([...R[0], ...masks.flatMap((v) => v[0])])].sort((a, b) => a - b),
    corners = new Map();
  function mark(u, v, s) {
    if (!corners.has(u)) corners.set(u, new Map());
    const row = corners.get(u);
    row.set(v, (row.get(v) ?? 0) + s);
  }
  for (let q = 1; q < knots.length; q++) {
    const a = knots[q - 1],
      b = knots[q];
    let pos = R[1][0];
    function span(end) {
      if (end <= pos) return;
      mark(a, pos, 1);
      mark(b, end, 1);
      mark(a, end, -1);
      mark(b, pos, -1);
    }
    for (const [x, y] of masks)
      if (x[0] < b && x[1] > a) {
        span(y[0]);
        pos = Math.max(pos, y[1]);
      }
    span(R[1][1]);
  }
  return corners;
}
export function openingVector(R, shadows) {
  const corners = apertureBoundary(R, shadows),
    M = axes.map(() => I(0));
  let omega = I(0),
    count = 0;
  for (const [u, row] of corners)
    for (const [v, s] of row)
      if (s) {
        count++;
        const x = I(u),
          y = I(v),
          r = sqrt(add(one, add(mul(x, x), mul(y, y))));
        omega = add(omega, mul(I(s), angle(div(mul(x, y), r))));
        for (const j of axes) M[j] = add(M[j], mul(I(0.5 * s), projectedApertureCorner(x, y, j, 1)));
      }
  return { M, omega, corners: count };
}
function windowMass(W, masks, t, gate, cell, n) {
  const corners = apertureBoundary(W, masks),
    moment = [I(0), I(0)];
  let area = I(0);
  for (const [u, row] of corners)
    for (const [v, s] of row)
      if (s) {
        const x = sub(I(u), gate.origin[t[0]]),
          y = sub(I(v), gate.origin[t[1]]);
        const A = mul(I(s), mul(x, y));
        area = add(area, A);
        moment[0] = add(moment[0], mul(I(0.5), mul(A, x)));
        moment[1] = add(moment[1], mul(I(0.5), mul(A, y)));
      }
  if (area[0] <= 0) return;
  const base = dot(
    n,
    gate.origin.map((v, j) => sub(v, cell[j])),
  );
  const H = add(mul(area, base), add(mul(n[t[0]], moment[0]), mul(n[t[1]], moment[1])));
  return { area, height: Math.max(0, H[0]) };
}

// Keep the part of a physical face chart guaranteed inside a half-space.
// Budget its two coordinate extents at the corner of greatest margin.
function admitHalfSpace(R, c, a) {
  if (add(c, add(mul(a[0], R[0]), mul(a[1], R[1])))[0] >= 0) return R;
  const corner = a.map((v, j) => R[j][Number(mid(v) >= 0)]);
  const margin = add(c, add(mul(a[0], I(corner[0])), mul(a[1], I(corner[1]))))[0];
  if (margin <= 0) return;
  const rate = a.map(maxabs),
    cost = rate.map((v, j) => mul(I(v), sub(I(R[j][1]), I(R[j][0])))[1]);
  const half = mul(I(0.5), I(margin))[0];
  return R.map((range, j) => {
    const available = cost[1 - j] <= half ? sub(I(margin), I(cost[1 - j]))[0] : half;
    if (cost[j] <= available || rate[j] === 0) return range;
    const width = div(I(available), I(rate[j]))[0],
      end = I(corner[j]);
    return corner[j] === range[0]
      ? [range[0], Math.min(range[1], add(end, I(width))[0])]
      : [Math.max(range[0], sub(end, I(width))[1]), range[1]];
  });
}

// Mixed primitive of 1-max(|u|,|v|) on the inscribed face. The available
// material depth goes to zero at the chart rim, including a solar sliver.
export function faceDepthMoment(R, masks) {
  const corners = apertureBoundary(R, masks);
  let area = I(0),
    weighted = I(0);
  for (const [u, row] of corners)
    for (const [v, s] of row)
      if (s) {
        const a = I(Math.min(Math.abs(u), Math.abs(v))),
          b = I(Math.max(Math.abs(u), Math.abs(v)));
        const A = mul(I(s), mul(I(u), I(v)));
        area = add(area, A);
        const cubic = div(mul(a, mul(a, a)), I(6));
        weighted = add(weighted, sub(mul(A, sub(one, mul(I(0.5), b))), mul(I(s * Math.sign(u * v)), cubic)));
      }
  return { area: Math.max(0, area[0]), weighted: Math.max(0, weighted[0]) };
}
function support(o, row, center) {
  if (o.supportVector) return o.supportVector(row, center);
  if (o.vertices)
    return Math.max(
      ...o.vertices.map(
        (p) =>
          dot(
            row,
            p.map((v, j) => sub(v, center[j])),
          )[1],
      ),
    );
  return dot(
    row,
    o.map((v, j) => sub(v, center[j])),
  )[1];
}

export function finiteWindowSources(gate, pane, tint, lampIds, sheets, obstacles, shell, sigma, bodies, sourceShutter) {
  const k = pane.axis,
    sign = -pane.inward,
    t = axes.filter((j) => j !== k),
    aperture = planeWindow(gate);
  const rounded = new Map(bodies.map((b) => [b.box, b.measure]));
  function outsideOpening(o) {
    const g = sheets[o.receiver];
    if (!g) return false;
    const inRoom = g.range.every(([l, h], j) => subQ(l, shell[j][0]).n >= 0n && subQ(h, shell[j][1]).n <= 0n);
    if (!inRoom) return false;
    return g.range.some(
      ([l, h], j) =>
        !subQ(l, h).n &&
        (!subQ(l, shell[j][0]).n || !subQ(l, shell[j][1]).n) &&
        (j !== k
          ? subQ(gate.range[j][0], shell[j][0]).n > 0n && subQ(shell[j][1], gate.range[j][1]).n > 0n
          : subQ(l, gate.chart.center[k]).n !== 0n ||
            t.some(
              (i) =>
                subQ(g.range[i][0], gate.range[i][1]).n >= 0n ||
                subQ(gate.range[i][0], g.range[i][1]).n >= 0n,
            )),
    );
  }
  const nativeBoxes = new WeakSet(obstacles);
  const lamps = lampIds.map((id) => {
    const g = sheets[id],
      emitter = planeWindow(g),
      blocks = obstacles.filter((o) => o.receiver !== id && o.receiver !== pane.id && !outsideOpening(o));
    const external = blocks.filter((o) => mul(I(sign), sub(o[k], gate.box[k]))[1] > 0);
    const shutter=sourceShutter?.(id,pane.id);
    const otherBodies=shutter ? bodies.filter(b=>!shutter.containsOwner(b.id)) : bodies;
    const screened=new Set(bodies.filter(b=>shutter?.containsOwner(b.id)).map(b=>b.box));
    const otherExternal=external.filter(o=>!screened.has(o));
    const interior=t.map(j=>[I(gate.range[j][0])[1],I(gate.range[j][1])[0]]);
    function apertureStatus(p) {
      if(!shutter)return;
      // p lies on the pane. Every possible ray to this source lies in
      // the same prepared slope cone within the physical aperture.
      if(t.some((j,i)=>p[j][0]<interior[i][0] || p[j][1]>interior[i][1]))return;
      return shutter.status(t.map(j=>p[j]));
    }
    const emitterNormal = crossQ(g.chart.axisU, g.chart.axisV);
    const emitterArea = mul(I(4), sqrt(I(dotQ(emitterNormal, emitterNormal))));
    // For parallel rectangular interfaces the finite emitter footprint
    // translates across one physical aperture in the pane. An obstacle
    // projects into that plane through the entire common angular cone.
    function onParallelFace(f, cell, owner, transmit) {
      if (t.some((j) => f.raw[j].n !== 0n) || f.raw[k].n * BigInt(sign) <= 0n || f.points.length !== 4)
        return;
      if (![gate.chart.axisU, gate.chart.axisV].every((v) => v.filter((q) => q.n).length === 1)) return;
      const coords = t.map((j) => [...new Set(f.points.map((p) => p[j].n + '/' + p[j].d))]);
      if (coords.some((q) => q.length !== 2)) return;
      const face = t.map((j) => {
        const q = f.points.map((p) => I(p[j]));
        return [Math.min(...q.map((v) => v[1])), Math.max(...q.map((v) => v[0]))];
      });
      if (
        dot(
          g.unit,
          cell.map((q, j) => sub(q, g.origin[j])),
        )[0] <= 0
      )
        return;
      const plane = I(f.origin[k]),
        D = mul(I(sign), sub(gate.box[k], plane));
      if (D[0] <= 0 || mul(I(sign), sub(g.box[k], gate.box[k]))[0] <= 0) return;
      const common = emitter.slopes(cell, k, sign, t);
      if (empty(common)) return;
      const span = t.map((j, i) => add(cell[j], mul(D, common[i])));
      const W = t.map((j, i) => intersection(span[i], [I(gate.range[j][0])[1], I(gate.range[j][1])[0]]));
      if (empty(W)) return;
      const masks = [],
        origin = axes.map((j) => (j === k ? gate.box[k] : I(0)));
      for (const o of blocks) {
        if (o === owner || clearBoxFlight(cell, g.box, [o])) continue;
        if (mul(I(sign), sub(o[k], plane))[1] <= 0) continue;
        const mask = t.map((j, i) => {
          const ends = [-1, 1].map((side) =>
            Math.max(
              ...common[i].map((a) => {
                const row = axes.map((jj) => (jj === j ? I(side) : jj === k ? I(-side * sign * a) : I(0)));
                return support(o, row, origin);
              }),
            ),
          );
          return intersection(W[i], [-ends[0], ends[1]]);
        });
        if (!empty(mask)) masks.push(mask);
      }
      const r2 = common.reduce((v, q) => add(v, mul(I(maxabs(q)), I(maxabs(q)))), one),
        r = sqrt(r2);
      const cos = div(one, r)[0],
        flight = div(D, I(cos)),
        plate = sub(one, I(pane.law.range([cos, 1])[1]))[0];
      const radiance = axes.map((c) =>
        prod(tint[c], prod(transmit(cos), prod(plate, beerEnclosure(mul(sigma[c], flight)[1])[0], 0), 0), 0),
      );
      return { k, sign, t, face, plane, D, common, W, masks, radiance };
    }
    function onFace(f, cell, owner, transmit) {
      if (![gate.chart.axisU, gate.chart.axisV].every((v) => v.filter((q) => q.n).length === 1)) return;
      const { center, basis, dual, jacobian } = f.chart;
      const heading = g.box.map((q, j) => sub(q, cell[j]));
      const axial = mul(I(sign), heading[k]),
        D = mul(I(sign), sub(gate.box[k], cell[k]));
      if (axial[0] <= 0 || D[0] <= 0 || D[1] >= axial[0]) return;
      const H = dot(
        f.normal,
        g.box.map((q, j) => sub(q, center[j])),
      );
      const G = dot(
        g.unit,
        cell.map((q, j) => sub(q, g.origin[j])),
      );
      if (H[0] <= 0 || G[0] <= 0) return;
      let R = [
        [-1, 1],
        [-1, 1],
      ];
      for (const j of t) {
        const slope = div(heading[j], axial);
        for (const side of [1, -1]) {
          const m = I(side === 1 ? slope[0] : slope[1]),
            s = I(side);
          const edge = I(gate.range[j][side === 1 ? 0 : 1]);
          const base = sub(add(center[j], mul(m, mul(I(sign), sub(gate.box[k], center[k])))), edge);
          R = admitHalfSpace(
            R,
            mul(s, base),
            basis.map((v) => mul(s, sub(v[j], mul(I(sign), mul(m, v[k]))))),
          );
          if (empty(R)) return;
        }
      }
      const masks = [];
      const admitted = axes.map((j) => add(center[j], add(mul(R[0], basis[0][j]), mul(R[1], basis[1][j]))));
      for (const o of blocks)
        if (o !== owner && !clearBoxFlight(admitted, g.box, [o])) {
          const high = support(o, f.normal, center),
            low = -support(o, f.normal.map(neg), center);
          if (high <= 0 || low >= H[1]) continue;
          const mask = dual.map((v, j) => {
            const slope = div(dot(v, heading), H);
            const bound = [-1, 1].map((side) =>
              Math.max(
                ...slope.map((m) =>
                  support(
                    o,
                    v.map((q, i) => mul(I(side), sub(q, mul(I(m), f.normal[i])))),
                    center,
                  ),
                ),
              ),
            );
            return intersection(R[j], [-bound[0], bound[1]]);
          });
          if (!empty(mask)) masks.push(mask);
        }
      const measure = faceDepthMoment(R, masks);
      if (!measure.area) return;
      const r2 = heading.reduce((r, v) => add(r, mul(I(maxabs(v)), I(maxabs(v)))), I(0)),
        r = sqrt(r2);
      const mu = Math.max(0, Math.min(1, div(H, r)[0])),
        cos = Math.max(0, Math.min(1, div(axial, r)[0]));
      const plate = sub(one, I(pane.law.range([cos, 1])[1]))[0];
      const power = div(mul(jacobian, mul(emitterArea, mul(I(H[0]), I(G[0])))), mul(r2, r2))[0];
      const flight = div(I(D[1]), I(cos));
      const radiance = axes.map((c) =>
        prod(tint[c], prod(transmit(mu), prod(plate, beerEnclosure(mul(sigma[c], flight)[1])[0], 0), 0), 0),
      );
      const gain = radiance.map((v) => prod(power, v, 0));
      const common = emitter.slopes(admitted, k, sign, t);
      let cone;
      if (!empty(common)) {
        const slopes = axes.map((j) => (j === k ? I(sign) : common[t.indexOf(j)]));
        const r2 = slopes.reduce((v, q) => {
            const a = [Math.max(0, q[0], -q[1]), maxabs(q)];
            return add(v, mul(a, a));
          }, I(0)),
          r = sqrt(r2);
        const mass = common.map((q) => sub(I(q[1]), I(q[0])));
        cone = {
          R,
          masks,
          wi: slopes.map((q) => div(q, r)),
          omega: Math.max(0, div(mul(...mass), mul(r2, r))[0]),
        };
      }
      return {
        power: gain.map((q) => prod(q, measure.area, 0)),
        weighted: gain.map((q) => prod(q, measure.weighted, 0)),
        cell: admitted,
        moments: collisionFootprintMoments(apertureBoundary(R, masks)),
        cone,
        radiance,
        heading: g.box.map((q, j) => sub(q, admitted[j])),
      };
    }
    function onWindow(cell, n, owner, B, transmit, normalTransmission) {
      if (![gate.chart.axisU, gate.chart.axisV].every((v) => v.filter((q) => q.n).length === 1))
        return zero();
      const D = mul(I(sign), sub(gate.box[k], cell[k]));
      if (D[0] <= 0) return zero();
      const W = t.map((j, i) =>
        intersection(
          [I(gate.range[j][0])[1], I(gate.range[j][1])[0]],
          [add(cell[j], mul(D, I(B[i][0])))[1], add(cell[j], mul(D, I(B[i][1])))[0]],
        ),
      );
      if (empty(W)) return zero();
      const ray = t.map((j, i) => div(sub(W[i], cell[j]), D));
      const far = mul(I(sign), sub(g.box[k], cell[k]))[1],
        masks = [];
      for (const o of blocks)
        if (o !== owner) {
          const depth = mul(I(sign), sub(o[k], cell[k]));
          const s = shadow(o, cell, k, sign, t, far, ray);
          if (empty(s)) continue;
          const p = t.map((j, i) => {
            const simple = add(cell[j], mul(D, s[i]));
            // Express the intercept on the pane from the real blocker. The
            // short distance from the shutters to the pane retains the common
            // vertical gaps as the receiving point moves across a whole face.
            let bound = add(o[j], mul(s[i], mul(I(sign), sub(gate.box[k], o[k]))));
            if (o.support) {
              const high = [-1, 1].map((side) =>
                Math.max(...s[i].map((m) => o.support(j, side, k, m * side, sign, gate.box[k]))),
              );
              bound = intersection(bound, [-high[0], high[1]]);
            }
            return intersection(W[i], intersection(simple, bound));
          });
          if (!empty(p)) masks.push(p);
        }
      const mass = windowMass(W, masks, t, gate, cell, n);
      if (!mass?.height) return zero();
      const delta = axes.map((j) => (j === k ? sub(gate.box[k], cell[k]) : sub(W[t.indexOf(j)], cell[j])));
      const r2 = delta.reduce((v, q) => add(v, mul(I(maxabs(q)), I(maxabs(q)))), I(0)),
        r = sqrt(r2);
      const H = mass.height,
        mu = Math.max(0, div(I(dot(n, delta)[0]), r)[0]);
      const weighted = transmit
        ? Math.max(
            prod(transmit(mu), H, 0),
            prod(normalTransmission ?? 0, Math.max(0, div(mul(I(H), I(H)), mul(mass.area, r))[0]), 0),
          )
        : H;
      const cos = div(D, r)[0],
        T = sub(one, I(pane.law.range([Math.max(0, cos), 1])[1]))[0];
      const gain = div(mul(I(weighted), I(D[0])), mul(pi, mul(r2, r2)))[0];
      return axes.map((c) =>
        prod(gain, prod(tint[c], prod(T, beerEnclosure(mul(r, sigma[c])[1])[0], 0), 0), 0),
      );
    }
    function directional(p, w, polarized) {
      const visibility=apertureStatus(p);
      if(visibility?.[1]===0)return [0,0];
      const side = dot(g.unit, w),
        height = dot(
          g.unit,
          p.map((v, j) => sub(v, g.origin[j])),
        );
      if (side[1] <= 0 || height[1] <= 0) return [0, 0];
      if (side[0] <= 0 || height[0] <= 0) return [0, 1];
      const L = div(height, side),
        z = p.map((v, j) => sub(v, mul(L, w[j])));
      const offset = z.map((v, j) => sub(v, g.origin[j])),
        uv = emitter.rows.map((row) => dot(row, offset));
      if (uv.some(([a, b]) => a > 1 || b < -1) || (visibility?.[0]===1 ? otherBodies : bodies).some((b) => b.measure.blocksFrom(p, w, L)))
        return [0, 0];
      const lens = sqrt(dot(w, w)),
        cos = lens[0] > 0 ? div(mul(I(pane.inward), w[k]), lens) : [0, 1];
      const R = pane.law.range([Math.max(0, cos[0]), Math.min(1, cos[1])], polarized),
        T = sub(one, R);
      const lit =
        uv.every(([a, b]) => a > -1 && b < 1) &&
        (visibility?.[0]===1 ? otherExternal : external).every((o) => clearBoxFlight(p, z, [o]) || rounded.get(o)?.missesFrom(p, w, L));
      return [lit ? Math.max(0, T[0]) : 0, Math.min(1, T[1])];
    }
    function illuminate(cell, normal, owner, transmit, normalTransmission) {
      const A = aperture.slopes(cell, k, sign, t),
        B = emitter.slopes(cell, k, sign, t);
      if (empty(B)) return zero();
      const fixed = onWindow(cell, normal, owner, B, transmit, normalTransmission);
      if (empty(A)) return fixed;
      const R = A.map((v, j) => intersection(v, B[j]));
      if (empty(R)) return fixed;
      const far = mul(I(sign), sub(g.box[k], cell[k]))[1];
      const masks = blocks.filter((o) => o !== owner).map((o) => shadow(o, cell, k, sign, t, far, R));
      const v = openingVector(R, masks);
      if (!v.corners || v.omega[1] <= 0) return fixed;
      const n = [...t.map((j) => normal[j]), mul(I(sign), normal[k])],
        mass = Math.max(0, dot(n, v.M)[0]);
      if (!mass) return fixed;
      const radius = sqrt(R.reduce((s, r) => add(s, mul(I(maxabs(r)), I(maxabs(r)))), one));
      const mu = Math.max(0, div(add(n[2], add(mul(n[0], R[0]), mul(n[1], R[1]))), radius)[0]);
      const weighted = transmit
        ? Math.max(
            prod(transmit(mu), mass, 0),
            prod(normalTransmission ?? 0, Math.max(0, div(mul(I(mass), I(mass)), I(v.omega[1]))[0]), 0),
          )
        : mass;
      const paneCos = div(one, radius)[0],
        T = sub(one, I(pane.law.range([paneCos, 1])[1]))[0];
      const D = mul(mul(I(sign), sub(gate.box[k], cell[k])), radius);
      return axes.map((c) =>
        Math.max(
          fixed[c],
          prod(
            prod(weighted, div(one, pi)[0], 0),
            prod(tint[c], prod(T, beerEnclosure(mul(D, sigma[c])[1])[0], 0), 0),
            0,
          ),
        ),
      );
    }
    function reachable(cell) {
      const a = mul(I(sign), sub(gate.box[k], cell[k])),
        b = mul(I(sign), sub(g.box[k], cell[k]));
      if (a[0] <= 0 || b[0] <= 0) return true;
      return t.every((j) => {
        const A = div(sub(gate.box[j], cell[j]), a),
          B = div(sub(g.box[j], cell[j]), b);
        return A[0] <= B[1] && B[0] <= A[1];
      });
    }
    function solidAngle(cell) {
      const delta = g.origin.map((v, j) => sub(v, cell[j]));
      const H = neg(dot(g.unit, delta));
      if (H[0] <= 0) return 1;
      const U = g.chart.axisU,
        V = g.chart.axisV;
      const transverse = [U, crossQ(emitterNormal, U)].map((row) => {
        const length = sqrt(I(dotQ(row, row)));
        const offset = div(dot(row.map(I), delta), length);
        const extent = div(add(I(maxabs(I(dotQ(row, U)))), I(maxabs(I(dotQ(row, V))))), length)[1];
        return div(add(offset, [-extent, extent]), H);
      });
      const width = transverse.map((r) => sub(I(r[1]), I(r[0])));
      const r2 = transverse.reduce((s, v) => {
        const a = I(Math.max(0, v[0], -v[1]));
        return add(s, mul(a, a));
      }, one);
      return Math.min(1, div(mul(...width), mul(mul(I(4), pi), mul(r2, sqrt(r2))))[1]);
    }
    function admitsFace(f) {
      const P = f.points.map((p) => p.map(I));
      const X = axes.map((j) => [Math.min(...P.map((p) => p[j][0])), Math.max(...P.map((p) => p[j][1]))]);
      if (!reachable(X)) return false;
      const D = mul(I(sign), sub(g.box[k], X[k]));
      if (D[0] <= 0 || mul(I(sign), sub(gate.box[k], X[k]))[0] <= 0) return true;
      return t.every((j) => {
        const slope = div(sub(g.box[j], X[j]), D);
        const W = P.map((p) => add(p[j], mul(slope, mul(I(sign), sub(gate.box[k], p[k])))));
        return (
          Math.max(...W.map((r) => r[1])) >= I(gate.range[j][0])[0] &&
          Math.min(...W.map((r) => r[0])) <= I(gate.range[j][1])[1]
        );
      });
    }
    // One physical face and optical law determine the entire finite
    // emitter footprint, including its disconnected shadows and depth.
    // Its scalar RGB amplitude is applied only in the binding below.
    const facets = new WeakMap(), illumination = new WeakMap(), upperPupils = new WeakMap(), bodyCones = new WeakMap();
    function facetGeometry(face, cell, owner, transmit, footprint) {
      if (!footprint) return { pupil: onParallelFace(face, cell, owner, transmit), term: onFace(face, cell, owner, transmit) };
      let row = facets.get(footprint);
      if (!row || row.cell !== cell || row.owner !== owner || row.transmit !== transmit) {
        row = {
          cell, owner, transmit,
          pupil: onParallelFace(face, cell, owner, transmit),
          term: onFace(face, cell, owner, transmit),
        };
        facets.set(footprint, row);
      }
      return row;
    }
    function componentGeometry(cell) {
      if (nativeBoxes.has(cell) && bodyCones.has(cell)) return bodyCones.get(cell);
      let geometry;
      if (reachable(cell)) {
        const delta = g.box.map((v, j) => sub(v, cell[j]));
        const distance = sqrt(delta.reduce((r, q) => {
          const a = [Math.max(0, q[0], -q[1]), maxabs(q)];
          return add(r, mul(a, a));
        }, I(0)));
        geometry = {
          directions: delta.map(v => distance[0] > 0 ? intersection([-1,1], div(v,distance)) : [-1,1]),
          solidAngle: solidAngle(cell), admitsFace,
        };
      }
      if (nativeBoxes.has(cell)) bodyCones.set(cell,geometry);
      return geometry;
    }
    function illuminateFacet(cell, n, owner, transmit, normalTransmission, footprint) {
      if (!footprint) return illuminate(cell,n,owner,transmit,normalTransmission);
      if (!illumination.has(footprint)) illumination.set(footprint,illuminate(cell,n,owner,transmit,normalTransmission));
      return illumination.get(footprint);
    }
    function upper(cell,n,footprint) {
      if (footprint && upperPupils.has(footprint)) return upperPupils.get(footprint);
      const value = reachable(cell) ? Math.min(finitePupilMeasure(g, cell, n), finitePupilMeasure(gate, cell, n)) : 0;
      if (footprint) upperPupils.set(footprint,value);
      return value;
    }
    return {
      directional, illuminate: illuminateFacet, reachable, facetGeometry, componentGeometry, upper,
      airMean: box => paneMean(box, gate, aperture.rows, k, sign, g, blocks, pane.law, tint, sigma),
    };
  });
  return (weights) => ({
    airMean(box) {
      const sum = zero();
      for (const [i, lamp] of lamps.entries()) {
        if (!weights[i].some(Boolean)) continue;
        const mean = lamp.airMean(box);
        if (mean) for (const c of axes) sum[c] = plus(sum[c], prod(weights[i][c], mean[c], 0), 0);
      }
      return sum;
    },
    components(cell) {
      return lamps.flatMap((l, i) => {
        if (!weights[i].some(Boolean)) return [];
        const geometry = l.componentGeometry(cell);
        return geometry ? [{
          source: lampIds[i], peak: weights[i].map((v,c) => prod(v,tint[c])), ...geometry,
        }] : [];
      });
    },
    cap(cell) {
      const possible = lamps.map((l) => l.reachable(cell));
      return axes.map((c) => Math.max(0, ...weights.map((w, i) => (possible[i] ? prod(w[c], tint[c]) : 0))));
    },
    read(p, w, polarized) {
      const lo = zero(),
        hi = zero();
      for (const [i, l] of lamps.entries()) {
        if (!weights[i].some(Boolean)) continue;
        const a = l.directional(p, w, polarized);
        for (const c of axes) {
          const scale = weights[i][c];
          lo[c] = plus(lo[c], prod(scale, prod(tint[c], a[0], 0), 0), 0);
          hi[c] = Math.max(hi[c], prod(scale, prod(tint[c], a[1])));
        }
      }
      return [lo, hi];
    },
    illuminate(cell, n, owner, transmit, normalTransmission, footprint) {
      const lo = zero();
      for (const [i, l] of lamps.entries())
        if (weights[i].some(Boolean)) {
          const a = l.illuminate(cell, n, owner, transmit, normalTransmission, footprint);
          for (const c of axes) lo[c] = plus(lo[c], prod(a[c], weights[i][c], 0), 0);
        }
      return lo;
    },
    facetSupply(f, cell, owner, transmit, footprint) {
      const total = { power: zero(), weighted: zero(), sources: [], pupils: [] };
      for (const [i, l] of lamps.entries())
        if (weights[i].some(Boolean)) {
          const { pupil, term } = l.facetGeometry(f, cell, owner, transmit, footprint);
          if (pupil)
            total.pupils.push({
              ...pupil,
              source: lampIds[i],
              radiance: pupil.radiance.map((v, c) => prod(v, weights[i][c], 0)),
            });
          if (term) {
            total.sources.push({
              source: lampIds[i],
              cell: term.cell,
              heading: term.heading,
              weighted: term.weighted.map((q, c) => prod(weights[i][c], q, 0)),
              cone: term.cone,
              moments: term.moments,
              radiance: term.radiance.map((q, c) => prod(weights[i][c], q, 0)),
            });
            for (const key of ['power', 'weighted'])
              for (const c of axes)
                total[key][c] = plus(total[key][c], prod(weights[i][c], term[key][c], 0), 0);
          }
        }
      return total;
    },
    upper(cell, n, footprint) {
      const v = zero();
      for (const [i, l] of lamps.entries()) {
        const p = l.upper(cell, n, footprint);
        for (const c of axes) v[c] = plus(v[c], prod(p, prod(tint[c], weights[i][c])));
      }
      return v;
    },
  });
}

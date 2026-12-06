import { exact, addQ, subQ, mulQ, divQ, dotQ, crossQ, absQ } from '../authored-scalar.js';
import { interval as I, add, mul, div, sqrt, beerEnclosure, pi } from '../elementary-interval.js';
import { sheetChart } from '../sheet-geometry.js';
import { exactBoxGeometry } from '../rounded-box.js';
import { orientedLineWindow } from './oriented-line-window.js';
import { windowAirResidence } from './window-air-residence.js';
import { clearBoxFlight } from './convex-flight-clearance.js';

const axes = [0, 1, 2],
  zero = I(0),
  one = I(1);
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const plus = (a, b) => a.map((x, j) => addQ(x, b[j]));
const scale = (a, k) => a.map((x) => mulQ(x, k));
const corners = (box) => box[0].flatMap((x) => box[1].flatMap((y) => box[2].map((z) => [x, y, z])));
const range = (values) => [Math.min(...values.map((x) => x[0])), Math.max(...values.map((x) => x[1]))];
const upper = (x) => Math.max(Math.abs(x[0]), Math.abs(x[1]));
const minAbs = (x) => Math.max(0, x[0], -x[1]);
const lower = (a, b) => (a && b ? Math.max(0, mul(I(a), I(b))[0]) : 0);

// The projected local ball is an ellipse. Its largest squared axis
// is bounded by the largest absolute row sum of the 2 by 2 Gram matrix.
// A conformal section (including the rotated studio blades) gives equality.
function roundedSection(shape, project) {
  const { center, axes: rows, halfSize, radius } = exactBoxGeometry(shape);
  const dual = axes.map((j) => crossQ(rows[(j + 1) % 3], rows[(j + 2) % 3]));
  const determinant = dotQ(rows[0], dual[0]);
  if (!determinant.n) return;
  const columns = dual.map((v) => project(v.map((x) => divQ(x, determinant))));
  const [a, b] = [0, 1].map((j) => columns.map((v) => v[j]));
  const cross = absQ(dotQ(a, b));
  const extent = Math.max(...[a, b].map((v) => sqrt(I(addQ(dotQ(v, v), cross)))[1]));
  const r = exact(mul(I(radius), I(extent))[1]);
  let points = [project(center)];
  for (const [j, col] of columns.entries()) {
    const h = subQ(halfSize[j], radius);
    if (!h.n || !col.some((x) => x.n)) continue;
    points = points.flatMap((p) => [h, subQ(exact(0), h)].map((t) => plus(p, scale(col, t))));
  }
  return points.map((p) => [...p, r]);
}

function endEdges(sheet, z) {
  const { center, axisU, axisV } = sheetChart(sheet);
  const [long, short] = subQ(absQ(axisU[z]), absQ(axisV[z])).n > 0n ? [axisU, axisV] : [axisV, axisU];
  if (!long[z].n) return;
  const sign = long[z].n > 0n ? 1 : -1;
  return [-sign, sign].map((s) =>
    [-1, 1].map((t) => plus(center, plus(scale(long, exact(s)), scale(short, exact(t))))),
  );
}

// At p a longitudinal slope between the high and low edge slopes
// forces a hit. Each pairwise gap has an affine numerator because
// p.x*p.z cancels. Its denominator is quadratic in depth. Degree-two
// Bernstein coefficients on each depth interval give a common lower
// ratio, even when the intervals at opposite observers are disjoint.
function movingGap(edges, project, k, z, sites) {
  const x = (p) => project(p)[0];
  let gap = Infinity;
  for (const low of edges.flatMap((pair) => pair[0]))
    for (const high of edges.flatMap((pair) => pair[1])) {
      const values = sites.map((p) => {
        const a = subQ(x(p), x(low)),
          b = subQ(x(p), x(high));
        const n = subQ(mulQ(subQ(p[z], low[z]), b), mulQ(subQ(p[z], high[z]), a));
        return { a, b, n };
      });
      for (let i = 0; i < values.length; i++)
        for (let j = i; j < values.length; j++) {
          if (axes.some((axis) => axis !== k && subQ(sites[i][axis], sites[j][axis]).n)) continue;
          const u = values[i],
            v = values[j];
          const d = addQ(mulQ(u.a, v.b), mulQ(v.a, u.b));
          const n = addQ(u.n, v.n);
          if (n.n <= 0n) return 0;
          gap = Math.min(gap, I(divQ(n, d))[0]);
        }
    }
  return Math.max(0, gap);
}

// At either end of a finite sheet the transverse line crosses an
// authored edge. Opposite signs of longitudinal clearance on those
// edges force a genuine 3D intersection by continuity, even for a
// tilted emitter. A ratio of affine functions with positive denominator
// takes its extreme on a pair of physical vertices.
export function windowLineSupply(room, obstacles, pane, emitter, z) {
  const k = pane.axis,
    j = axes.find((i) => i !== k && i !== z);
  if (!axes.includes(z) || z === k) return;
  const id = pane.aperture,
    gate = room.rectangles[id],
    lamp = room.rectangles[emitter];
  if (!lamp?.emission || lamp.emission.length !== 1 || lamp.emission[0].powers?.some(Boolean)) return;
  const edges = [gate, lamp].map((s) => endEdges(s, z));
  if (edges.some((e) => !e)) return;
  const sign = exact(pane.inward),
    project = (p) => [mulQ(sign, p[k]), p[j]];
  const sections = edges.flat().map((edge) => edge.map(project));
  const chart = sheetChart(lamp),
    normal = crossQ(chart.axisU, chart.axisV);
  const plane = sections[0][0][0],
    source = edges[1].flat();
  const gateChart = sheetChart(gate);
  const gateNormal = crossQ(gateChart.axisU, gateChart.axisV);
  const gateArea2 = dotQ(gateNormal, gateNormal);
  const dual = [crossQ(gateChart.axisV, gateNormal), crossQ(gateNormal, gateChart.axisU)];
  if (source.some((p) => subQ(project(p)[0], plane).n >= 0n)) return;
  const light = lamp.emission[0].rgb.slice(),
    tint = gate.material.transmittance;
  const medium = room.media[0];
  const sigma = axes.map((c) => add(I(medium.scattering[c]), I(medium.absorption[c])));
  const outer = [],
    inside = [];
  const roundedStart = room.rectangles.length + room.solids.length;
  const nearest = range(source.map((p) => I(project(p)[0])));
  for (const [i, box] of obstacles.entries()) {
    if (i === id || i === emitter) continue;
    const depth = mul(I(sign), box[k]);
    if (depth[1] < nearest[0]) continue;
    let shape;
    if (i < room.rectangles.length) {
      const { center, axisU, axisV } = sheetChart(room.rectangles[i]);
      const points = [-1, 1].flatMap((a) =>
        [-1, 1].map((b) => plus(center, plus(scale(axisU, exact(a)), scale(axisV, exact(b))))),
      );
      shape = points.map(project);
      // Coplanar surrounds are safe only when disjoint from the open gate.
      if (
        shape.every((p) => !subQ(p[0], plane).n) &&
        dual.some((row) =>
          [-1, 1].some((side) =>
            points.every(
              (p) =>
                subQ(
                  mulQ(
                    exact(side),
                    dotQ(
                      row,
                      p.map((x, k) => subQ(x, gateChart.center[k])),
                    ),
                  ),
                  gateArea2,
                ).n >= 0n,
            ),
          ),
        )
      )
        continue;
    } else if (i < roundedStart)
      shape = room.solids[i - room.rectangles.length].vertices.map((p) => project(p.map(exact)));
    else shape = roundedSection(room.roundedBoxes[i - roundedStart], project);
    if (!shape) return;
    if (depth[0] < I(plane)[1] && !clearBoxFlight(obstacles[id], obstacles[emitter], [box]))
      outer.push(shape);
    if (depth[1] > I(plane)[0]) inside.push({ box, shape });
  }
  const lines = orientedLineWindow(sections, outer);
  let air;
  function prepareAir() {
    const gas = medium.center.map((x, i) => add(I(x), [-medium.half[i], medium.half[i]]));
    const sites = corners(gas).map((p) => p.map(exact));
    if (
      sites.some(
        (p) =>
          dotQ(
            normal,
            p.map((x, i) => subQ(x, chart.center[i])),
          ).n <= 0n || source.some((q) => subQ(project(p)[0], project(q)[0]).n <= 0n),
      )
    )
      return;
    const gap = movingGap([edges[1]], project, k, z, sites);
    const local = (p) => [pane.inward > 0 ? p[k] : [-p[k][1], -p[k][0]], p[j], p[z]];
    return windowAirResidence({
      lines,
      edges: edges.map((pair) => pair.map((edge) => edge.map((p) => [...project(p), p[z]]))),
      gas: local(gas),
      boxes: inside.map(({ box }) => local(box)),
      gap,
      pane,
      tint,
      light,
      sigma,
      medium,
      local,
    });
  }
  return {
    terms: lines.terms,
    exterior: outer.length,
    airResidence: () => (air ??= prepareAir() ?? false),
    prepare(box, { exactSupport = false } = {}) {
      if (
        !Array.isArray(box) ||
        box.length !== 3 ||
        !box.every((r) => r.length === 2 && r.every(Number.isFinite) && r[0] <= r[1])
      )
        return;
      const domain = box.map((r) => r.slice()),
        sites = corners(domain).map((p) => p.map(exact));
      if (
        sites.some(
          (p) =>
            subQ(project(p)[0], plane).n <= 0n ||
            dotQ(
              normal,
              p.map((x, i) => subQ(x, chart.center[i])),
            ).n <= 0n,
        )
      )
        return;
      function slopes(edge, axis) {
        return range(
          sites.flatMap((p) =>
            edge.map((q) => I(divQ(subQ(p[axis], q[axis]), subQ(project(p)[0], project(q)[0])))),
          ),
        );
      }
      function jointSlope(axis) {
        const spans = edges.map((pair) => slopes(pair.flat(), axis));
        return [Math.max(...spans.map((r) => r[0])), Math.min(...spans.map((r) => r[1]))];
      }
      const slope = jointSlope(j),
        vertical = jointSlope(z);
      if (slope[0] > slope[1] || vertical[0] > vertical[1]) return;
      const cos = [minAbs(slope), upper(slope)]
        .reverse()
        .map((x, e) => div(one, sqrt(add(one, mul(I(x), I(x)))))[e]);
      // Elevation sine lambda gives dOmega=dtheta dlambda. Choose a single
      // interval valid over the whole domain, keeping transverse visibility.
      function elevation(m) {
        const t = mul(I(m), cos);
        return t.map((x, e) => div(I(x), sqrt(add(one, mul(I(x), I(x)))))[e]);
      }
      const l = Math.max(...edges.map((pair) => elevation(slopes(pair[1], z)[1])[1]));
      const h = Math.min(...edges.map((pair) => elevation(slopes(pair[0], z)[0])[0]));
      const depth = Math.max(...sites.map((p) => I(subQ(project(p)[0], plane))[1]));
      function supply(width, transverse) {
        const mu = lower(cos[0], transverse);
        if (!(mu > 0 && width > 0)) return;
        const R = pane.law.range([mu, 1]);
        const far = div(I(depth), I(mu));
        const density = light.map((v, c) =>
          lower(
            lower(v, tint[c]),
            lower(Math.max(0, sub(one, I(R[1]))[0]), beerEnclosure(mul(sigma[c], far)[1])[0]),
          ),
        );
        const incident = density.map((v) => lower(v, width));
        return { width, density, incident, projected: incident.map((v) => lower(v, transverse)) };
      }
      const s = I(Math.max(Math.abs(l), Math.abs(h)));
      const common =
        l < h && l > -1 && h < 1 ? supply(sub(I(h), I(l))[0], sqrt(sub(one, mul(s, s)))[0]) : undefined;
      // d lambda / d slope = cos(theta) * transverse^3.
      const gap = movingGap(edges, project, k, z, sites);
      const m = I(upper(mul(vertical, cos)));
      const transverse = div(one, sqrt(add(one, mul(m, m))))[0];
      const jacobian = lower(cos[0], lower(transverse, lower(transverse, transverse)));
      const moving = supply(lower(gap, jacobian), transverse);
      if (!common && !moving) return;
      const best = (key) => axes.map((c) => Math.max(common?.[key][c] ?? 0, moving?.[key][c] ?? 0));
      const incident = best('incident'),
        projected = best('projected');
      let admitted = lines,
        blocks = 0;
      for (const { shape, box: obstacle } of inside) {
        if (clearBoxFlight(domain, obstacles[id], [obstacle])) continue;
        admitted = admitted.excluding(shape);
        blocks++;
      }
      const contains = (p) => p?.length === 3 && p.every((x, i) => x >= domain[i][0] && x <= domain[i][1]);
      const point = (p) => project(p.map(exact));
      const xy = (p) => [pane.inward * p[k], p[j]];
      const fast = exactSupport
        ? undefined
        : admitted.downstream([pane.inward > 0 ? domain[k] : [-domain[k][1], -domain[k][0]], domain[j]]);
      const inGas = sites.every((p) =>
        p.every((x, i) => subQ(absQ(subQ(x, exact(medium.center[i]))), exact(medium.half[i])).n <= 0n),
      );
      return {
        terms: admitted.terms,
        active: fast?.terms,
        constants: fast?.constants,
        blocks,
        elevation: common && [l, h],
        density: common?.density,
        common,
        moving,
        gap,
        at(p) {
          if (!contains(p)) return;
          const angular = fast?.at(xy(p)) ?? admitted.at(point(p));
          return { angular, integral: incident.map((v) => lower(v, angular.mass[0])) };
        },
        along(p, q) {
          if (!inGas || !contains(p) || !contains(q)) return;
          const length = sqrt(
            p.reduce((a, x, i) => {
              const d = sub(I(x), I(q[i]));
              return add(a, mul(d, d));
            }, zero),
          );
          if (!(length[0] > 0)) return;
          const angular = fast?.along(xy(p), xy(q)) ?? admitted.along(point(p), point(q));
          return {
            angular,
            scattered: incident.map((v, c) => {
              const mass = mul(length, angular);
              const gain = div(mul(I(medium.scattering[c]), mass), mul(I(4), pi));
              return lower(v, lower(gain[0], beerEnclosure(mul(sigma[c], length)[1])[0]));
            }),
          };
        },
        // Projected power per longitudinal metre on the oriented segment.
        across(p, q) {
          if (!contains(p) || !contains(q) || p[z] !== q[z]) return;
          const angular =
            fast?.across(xy(p), xy(q)) ??
            admitted
              .facing(point(p), point(q))
              .through([point(p), point(q)])
              .measure();
          return {
            angular,
            powerPerLength: projected.map((v) => lower(v, angular[0])),
          };
        },
      };
    },
  };
}

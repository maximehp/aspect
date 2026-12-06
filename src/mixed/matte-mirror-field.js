// Pull back two prepared Lambertian domains through one finite ideal mirror.
// The four aperture coordinates are continuous. Each intervening sheet is
// a homogeneous sign condition on the same two endpoints.
import { sheetChart } from '../sheet-geometry.js';
import { exact, addQ, subQ, mulQ, divQ, crossQ, dotQ } from '../authored-scalar.js';
import { interval as I, add, mul, div, sqrt, beerEnclosure } from '../elementary-interval.js';
import { clearBoxFlight } from './convex-flight-clearance.js';
import { matteMirrorCollector } from './matte-mirror-collector.js';
import { exactBoxGeometry } from '../rounded-box.js';

const axes = [0, 1, 2];
const zero = () => [0, 0, 0];
const dark = () => [zero(), zero()];
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const abs = ([l, h]) => [Math.max(0, l, -h), Math.max(-l, h)];
const dot = (a, b) => a.reduce((v, x, j) => add(v, mul(x, b[j])), I(0));
const delta = (a, b) => a.map((x, j) => sub(x, b[j]));
const length = (d) => sqrt(d.reduce((s, x) => add(s, mul(abs(x), abs(x))), I(0)));
const boxOf = (points) =>
  axes.map((j) => [Math.min(...points.map((p) => p[j][0])), Math.max(...points.map((p) => p[j][1]))]);
const corners = (box) => Array.from({ length: 8 }, (_, i) => box.map((r, j) => r[(i >> j) & 1]));
const plusQ = (p, u, v, c) => p.map((x, j) => addQ(x, addQ(mulQ(u, c.axisU[j]), mulQ(v, c.axisV[j]))));
const chartCorners = (c) =>
  [-1, 1].flatMap((u) => [-1, 1].map((v) => plusQ(c.center, exact(u), exact(v), c)));

// A crossing has height zero. At opposite endpoint heights a,b, its
// homogeneous edge coordinate is a*edge(p)-b*edge(m), divided by a-b.
function planarScreen(points, mirrorCorners, donorCorners) {
  const minus = (a, b) => a.map((x, j) => subQ(x, b[j]));
  const origin = points[0];
  const normal = crossQ(minus(points[1], origin), minus(points[2], origin));
  if (!normal.some((v) => v.n) || points.some((p) => dotQ(normal, minus(p, origin)).n)) return;
  const heights = (sites) => sites.map((p) => dotQ(normal, minus(p, origin)).n);
  const A = heights(mirrorCorners),
    B = heights(donorCorners);
  for (const s of [1n, -1n]) {
    if (
      (A.every((x) => s * x > 0n) && B.every((x) => s * x >= 0n)) ||
      (A.every((x) => s * x >= 0n) && B.every((x) => s * x > 0n))
    )
      return false;
  }
  const form = (row, p) => {
    const coeff = row.map(I),
      off = I(dotQ(row, p));
    return (x) => sub(dot(coeff, x), off);
  };
  const height = form(normal, origin);
  const edges = points.map((p, j) => {
    const inward = crossQ(normal, minus(points[(j + 1) % points.length], p));
    if (!inward.some((v) => v.n) || points.some((q) => dotQ(inward, minus(q, p)).n < 0n)) return;
    return form(inward, p);
  });
  if (!edges.every(Boolean)) return;
  function crossing(m, p) {
    const a = height(m),
      b = height(p);
    if ((a[0] > 0 && b[0] > 0) || (a[1] < 0 && b[1] < 0)) return 0;
    const pos = a[0] > 0 && b[1] < 0,
      neg = a[1] < 0 && b[0] > 0;
    if (!pos && !neg) return 0.5;
    let inside = true;
    for (const edge of edges) {
      const q = sub(mul(a, edge(p)), mul(b, edge(m)));
      if (pos ? q[1] < 0 : q[0] > 0) return 0;
      if (pos ? q[0] <= 0 : q[1] >= 0) inside = false;
    }
    return inside ? 1 : 0.5;
  }
  crossing.vertices = points;
  return crossing;
}
function ballScreen(ball) {
  const { center, radius } = exactBoxGeometry(ball);
  const C = center.map(I),
    r2 = I(mulQ(radius, radius));
  return (m, p) => {
    const d = delta(p, m),
      h = delta(C, m);
    const den = dot(d, d),
      t = dot(d, h);
    // The endpoint distance remains relevant when the closest point on
    // the infinite line lies outside the material-to-mirror segment.
    const l = delta(C, p);
    const start = sub(dot(h, h), r2),
      end = sub(dot(l, l), r2);
    if (start[1] < 0 || end[1] < 0) return 1;
    if ((t[1] <= 0 && start[0] > 0) || (t[0] >= den[1] && end[0] > 0)) return 0;
    const discriminant = sub(mul(t, t), mul(den, start));
    if (discriminant[1] < 0) return 0;
    return discriminant[0] > 0 && t[0] > 0 && t[1] < den[0] ? 1 : 0.5;
  };
}
export function matteMirrorField(room, index, domains, obstacles, mirrorStrips) {
  const mirror = room.rectangles[index];
  if (mirror?.material?.kind !== 'mirror') return;
  const rho = mirror.material.reflectance;
  if (rho?.length !== 3 || !rho.every((x) => Number.isFinite(x) && x >= 0 && x <= 1)) return;
  const c = sheetChart(mirror),
    N = crossQ(c.axisU, c.axisV),
    n2 = dotQ(N, N);
  if (!n2.n) return;
  const mirrorCorners = chartCorners(c),
    tips = mirrorCorners.map((p) => p.map(I)),
    box = boxOf(tips);
  const chart = [c.center, c.axisU, c.axisV].map((v) => v.map(I));
  // Back-reflect an outgoing direction, without normalizing the mirror
  // normal or relying on a length-one direction supplied by the caller.
  const matrix = axes.map((i) =>
    axes.map((j) => I(subQ(divQ(mulQ(exact(2), mulQ(N[i], N[j])), n2), exact(Number(i === j))))),
  );
  const air = room.media[0];
  const airBox = axes.map((j) => [
    I(subQ(exact(air.center[j]), exact(air.half[j])))[1],
    I(addQ(exact(air.center[j]), exact(air.half[j])))[0],
  ]);
  const sigma = axes.map((j) => add(I(air.scattering[j]), I(air.absorption[j])));
  const programs = domains.map((d) => {
    const donorCorners = corners(d.qbox);
    const screens = [];
    for (const [i, b] of obstacles.entries()) {
      if (
        b.receiver === index ||
        b.receiver === d.receiver ||
        clearBoxFlight(box, d.box, [b], undefined, tips)
      )
        continue;
      const fallback = (m, p) => (clearBoxFlight(m, p, [b]) ? 0 : 0.5);
      const retain = (test) => {
        test.obstacle = b;
        screens.push(test);
      };
      if (b.receiver !== undefined) {
        const [a, b1, d1, e] = chartCorners(sheetChart(room.rectangles[b.receiver]));
        const cut = planarScreen([a, d1, e, b1], mirrorCorners, donorCorners);
        if (cut !== false) retain(cut ?? fallback);
      } else {
        const j = i - room.rectangles.length,
          solid = room.solids?.[j];
        if (solid) {
          const vertices = solid.vertices.map((p) => p.map(exact));
          for (const face of solid.faces) {
            const cut = planarScreen(
              face.map((k) => vertices[k]),
              mirrorCorners,
              donorCorners,
            );
            if (cut !== false) retain(cut ?? fallback);
          }
        } else {
          const shape = room.roundedBoxes?.[j - (room.solids?.length ?? 0)];
          retain(
            shape?.material?.kind === 'dielectric' && shape.halfSize.every((x) => x === shape.radius)
              ? ballScreen(shape)
              : fallback,
          );
        }
      }
    }
    return { d, screens, plane: I(d.qbox[d.axis][0]) };
  });
  function bind(fields, powers, mirrorUnits) {
    function readUV(u, v, wo, work) {
      if (
        ![u, v].every((x) => Number.isFinite(x) && Math.abs(x) <= 1) ||
        wo?.length !== 3 ||
        !wo.every(Number.isFinite) ||
        !wo.some(Boolean)
      )
        return;
      const m = axes.map((j) => add(chart[0][j], add(mul(I(u), chart[1][j]), mul(I(v), chart[2][j]))));
      const outgoing = wo.map(I),
        dir = matrix.map((row) => dot(row, outgoing));
      const result = dark();
      function contribute(value, possible) {
        for (const k of axes) {
          if (!possible) result[0][k] = Math.max(result[0][k], value[0][k]);
          result[1][k] = Math.max(result[1][k], value[1][k]);
        }
      }
      for (const [s, { d, screens, plane }] of programs.entries()) {
        const k = d.axis,
          incoming = mul(I(-d.sign), dir[k]),
          h = mul(I(d.sign), sub(m[k], plane));
        if (incoming[1] <= 0 || h[1] <= 0) continue;
        const weight = (L, e, j, factor) =>
          L && rho[j] && factor ? Math.max(0, mul(mul(I(L), I(rho[j])), I(factor))[e]) : 0;
        if (incoming[0] <= 0 || h[0] <= 0) {
          contribute([zero(), fields[s].bounds[1].map((x, j) => weight(x, 1, j, 1))], true);
          continue;
        }
        const t = div(h, incoming);
        const p = m.map((x, i) => (i === k ? plane : add(x, mul(t, dir[i]))));
        if (p.some(([l, h], i) => l > d.box[i][1] || h < d.box[i][0])) continue;
        // A partly covered rim may have a genuine discontinuity.
        let possible = p.some(([l, h], i) => i !== k && (l < d.innerBox[i][0] || h > d.innerBox[i][1]));
        let blocked = false;
        for (const cut of screens) {
          if (work) work.visibilityTests = (work.visibilityTests ?? 0) + 1;
          const state = cut(m, p);
          if (state === 1) {
            blocked = true;
            break;
          }
          if (state) possible = true;
        }
        if (blocked) continue;
        if (work) work.donorReads = (work.donorReads ?? 0) + 1;
        const cell = p.map(([l, h], i) => [Math.max(l, d.box[i][0]), Math.min(h, d.box[i][1])]);
        const L = fields[s].preparedRange(cell);
        const distance = length(delta(cell, m));
        const inside = [cell, m].every((q) => q.every(([l, h], i) => l >= airBox[i][0] && h <= airBox[i][1]));
        const T = sigma.map((ext) => {
          const tau = mul(ext, distance);
          return [beerEnclosure(Math.max(0, tau[1]))[0], inside ? beerEnclosure(Math.max(0, tau[0]))[1] : 1];
        });
        contribute(
          L.map((row, e) => row.map((x, j) => weight(x, e, j, T[j][e]))),
          possible,
        );
      }
      return result;
    }
    return {
      readUV,
      screens: programs.map((p) => p.screens.length),
      collect(receiver, side = 1, patch) {
        const op = matteMirrorCollector(
          room,
          index,
          c,
          programs,
          obstacles,
          receiver,
          side,
          patch,
          mirrorStrips(),
        );
        return op && (mirrorUnits ? op.spectral(mirrorUnits(), powers) : op(fields, powers));
      },
    };
  }
  return bind;
}

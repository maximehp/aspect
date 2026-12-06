// Flux from one physical flat face through a finite glazed opening. All
// origins in the donor domain share an open rectangle of perspective slopes.
import { interval as I, add, mul, div, sqrt } from '../elementary-interval.js';
import { subQ } from '../authored-scalar.js';
import { clearBoxFlight } from './convex-flight-clearance.js';
import { orientedProjectedAperture, projectedAperturePrimitive } from './projected-aperture-primitive.js';
const axes = [0, 1, 2],
  sub = (a, b) => add(a, [-b[1], -b[0]]);

function shadowSupport(box, j, side, k, m, sign, origin) {
  if (box.support) return box.support(j, side, k, m, sign, origin);
  function at(y, z) {
    return sub(mul(I(side), y), mul(I(m * sign), sub(z, origin)))[1];
  }
  return box.vertices ? Math.max(...box.vertices.map((p) => at(p[j], p[k]))) : at(box[j], box[k]);
}
// A surface of constant x_j - m x_k separates an entire finite bundle
// from a convex blocker. Use the true rounded support of both solids.
export function finiteBundleSeparation(Y, W) {
  const delta = W.map((r, i) => sub(r, Y[i])),
    tests = [];
  for (const k of axes) {
    const sign = delta[k][0] > 0 ? 1 : delta[k][1] < 0 ? -1 : 0;
    if (!sign) continue;
    const depth = mul(I(sign), delta[k]),
      origin = I(Y[k][0] / 2 + Y[k][1] / 2);
    for (const j of axes)
      if (j !== k)
        for (const side of [-1, 1]) {
          const m = div(mul(I(side), delta[j]), depth)[1];
          if (!Number.isFinite(m)) continue;
          const from = shadowSupport(Y, j, side, k, m, sign, origin);
          tests.push({ j, side, k, m, sign, origin, from });
        }
  }
  return (o) =>
    tests.some(
      ({ j, side, k, m, sign, origin, from }) =>
        add(I(from), I(shadowSupport(o, j, -side, k, -m, sign, origin)))[1] < 0,
    );
}

// One angular rectangle remains clear for every origin in Y. Each shadow
// constrains directions only up to the far physical depth of its blocker.
function commonPupilSlopes(Y, W, k, sign, blocks) {
  const t = axes.filter((j) => j !== k),
    D = mul(I(sign), sub(W[k], Y[k]));
  if (!(D[0] > 0)) return;
  const slopes = t.map((j) => [div(sub(I(W[j][0]), Y[j]), D)[1], div(sub(I(W[j][1]), Y[j]), D)[0]]);
  if (slopes.some(([a, b]) => a >= b)) return;
  for (const o of blocks) {
    if (clearBoxFlight(Y, W, [o])) continue;
    const depth = mul(I(sign), sub(o[k], Y[k]));
    if (depth[1] <= 0) continue;
    let best;
    for (const [index, j] of t.entries()) {
      const [a, b] = slopes[index],
        h = Math.min(depth[1], D[1]);
      let l = a,
        r = b;
      if (o[j][1] < Y[j][0]) l = Math.max(l, div(sub(I(o[j][1]), I(Y[j][0])), I(h))[1]);
      else if (o[j][0] > Y[j][1]) r = Math.min(r, div(sub(I(o[j][0]), I(Y[j][1])), I(h))[0]);
      else continue;
      const fraction = (r - l) / (b - a);
      if (fraction > 0 && (!best || fraction > best.fraction)) best = { index, l, r, fraction };
    }
    if (!best) return;
    slopes[best.index] = [best.l, best.r];
  }
  return slopes;
}

export function directionalSourceMoments(cell, source, blocks) {
  const { axisU, axisV } = source.chart;
  if ([axisU, axisV].some((v) => v.filter((q) => q.n).length !== 1)) return;
  const k = source.normal.findIndex((v) => v.n),
    t = axes.filter((j) => j !== k);
  const sign = source.normal[k].n > 0n ? -1 : 1;
  const W = source.range.map(([l, h]) => [I(l)[1], I(h)[0]]);
  W[k] = source.box[k];
  const R = commonPupilSlopes(cell, W, k, sign, blocks);
  if (!R) return;
  // The coordinate planes are real hemispheres. Within each intersection
  // the positive part of a signed vector moment bounds the cosine integral
  // for every surface normal, including along a cylindrical or spherical rim.
  const moments = [];
  for (const u of [-1, 1])
    for (const v of [-1, 1]) {
      const cut = R.map(([a, b], j) => ((j ? v : u) > 0 ? [Math.max(0, a), b] : [a, Math.min(0, b)]));
      if (cut.some(([a, b]) => a >= b)) continue;
      const m = Array(3);
      for (const [j, world] of [...t, k].entries()) {
        const dir = [0, 0, 0],
          orientation = [u, v, sign][j];
        dir[j] = j === 2 ? 1 : orientation;
        m[world] = mul(I(orientation), projectedAperturePrimitive(cut, dir));
      }
      moments.push(m);
    }
  return moments;
}

export function exteriorFaceWindow(body, gate, pane, sheets, obstacles) {
  const k = pane.axis,
    t = axes.filter((j) => j !== k);
  // The world-coordinate rectangle is the true pupil only in this case.
  if ([gate.chart.axisU, gate.chart.axisV].some((v) => v.filter((q) => q.n).length !== 1)) return [];
  const W = gate.range.map(([l, h]) => [I(l)[1], I(h)[0]]);
  W[k] = gate.box[k];
  const blocks = obstacles.filter((o) => {
    if (o === body.box || o.receiver === pane.id) return false;
    const r = sheets[o.receiver]?.range;
    if (r) {
      const near = r[k][pane.inward > 0 ? 0 : 1];
      const side = BigInt(pane.inward) * subQ(near, gate.chart.center[k]).n;
      if (side > 0n) return false;
      if (
        side === 0n &&
        t.some((j) => subQ(r[j][0], gate.range[j][1]).n >= 0n || subQ(gate.range[j][0], r[j][1]).n >= 0n)
      )
        return false;
    }
    return !clearBoxFlight(body.box, W, [o]);
  });
  const clear = [];
  for (const i of axes)
    for (const sign of [-1, 1]) {
      const f = body.measure.flatFace(i, sign);
      if (!f) continue;
      const Y = f.cell,
        D = mul(I(pane.inward), sub(gate.box[k], Y[k]));
      if (!(D[0] > 0)) continue;
      const window = W.map((r) => r.slice());
      for (const o of blocks) {
        if (clearBoxFlight(Y, window, [o])) continue;
        let best;
        for (const j of t) {
          const [a, b] = window[j],
            low = Y[j][0] > o[j][1],
            high = Y[j][1] < o[j][0];
          if (!low && !high) continue;
          // A strict interior endpoint makes clearance a geometric property
          // even for coincident edges and binary-width gaps.
          const A = low ? Math.max(a, o[j][1] / 2 + Y[j][0] / 2) : a;
          const B = high ? Math.min(b, o[j][0] / 2 + Y[j][1] / 2) : b;
          const fraction = (B - A) / (b - a);
          if (fraction > 0 && (!best || fraction > best.fraction)) best = { j, A, B, fraction };
        }
        if (!best) break;
        window[best.j] = [best.A, best.B];
      }
      const slopes = commonPupilSlopes(Y, W, k, pane.inward, blocks);
      if (!slopes) continue;
      const normal = [...t.map((j) => f.normal[j]), mul(I(pane.inward), f.normal[k])];
      let throughput = 0;
      // A grazing direction can have arbitrarily low plate transmission.
      // The central unit-slope cone and the complete common pupil are nested
      // subsets of the same flux; keep the stronger physical lower bound.
      for (const clip of [1, Infinity]) {
        const R = slopes.map(([a, b]) => [Math.max(a, -clip), Math.min(b, clip)]);
        if (R.some(([a, b]) => a >= b)) continue;
        const d = R.reduce((v, [a, b]) => {
          const h = I(Math.max(-a, b));
          return add(v, mul(h, h));
        }, I(1));
        const c = div(I(1), sqrt(d))[0],
          T = sub(I(1), I(pane.law.range([c, 1])[1]))[0];
        const mass = orientedProjectedAperture(R, normal)[0];
        throughput = Math.max(throughput, mul(I(T), I(mass))[0]);
      }
      if (throughput > 0)
        clear.push({
          ...f,
          window: clearBoxFlight(Y, window, blocks) ? window : undefined,
          slopes,
          throughput,
        });
    }
  return clear;
}

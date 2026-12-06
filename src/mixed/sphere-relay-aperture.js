// A reflected ray leaves the virtual ball and must cross the finite mirror.
// A transmitted ray leaves the real ball and must cross the finite pane.
// All internal windings obey these same four (or more) physical edge cuts.
import { interval as I, add, mul, div, sqrt } from '../elementary-interval.js';
import { sheetChart } from '../sheet-geometry.js';
import { exactBoxGeometry } from '../rounded-box.js';
import { subQ } from '../authored-scalar.js';
import { dot, sub as minus } from '../cpu-geometry.js';

const neg = ([lo, hi]) => [-hi, -lo];
const sub = (a, b) => add(a, neg(b));
const dotI = (a, b) => a.reduce((s, v, k) => add(s, mul(v, b[k])), I(0));
const vector = (v) => v.map(I);
const norm = (v) => sqrt(dotI(v, v));
const offset = (a, b) => a.map((x, i) => sub(x, b[i]));

// h is positive on the source side, s is positive inside a finite edge.
// At the plane crossing the signed edge value is proportional to
// h(Q)s(P)-h(P)s(Q), Q in the ball. For any reachable P beyond the
// gate this gives s(P)-h(P) sup_Q(s(Q)/h(Q)) >= 0.
function relayCuts(ball, gate, reflected, work) {
  const length = Math.hypot(...gate.n);
  if (!(length > 0)) return;
  const n = gate.n.map((x) => x / length);
  const h = dot(n, minus(ball.c, gate.c));
  const center = reflected ? ball.c.map((x, k) => x - 2 * h * n[k]) : ball.c;
  if (!Number.isFinite(h) || !gate.sides?.length || gate.sides.length !== gate.v.length) return;
  // Includes rounding of the unfolded center and the packed plane-hit collar.
  const scale = 1 + Math.max(...ball.c.map(Math.abs), ...gate.c.map(Math.abs), ball.r);
  const radius = I(ball.r + 128 * Number.EPSILON * scale + 2e-6);
  const origin = vector(gate.c),
    Q = vector(center);
  const height = vector(gate.n.map((v) => v * Math.sign(reflected ? -h : h)));
  const edges = gate.sides.map((side, j) => {
    const e = vector(side),
      base = offset(origin, vector(gate.v[j]));
    return { e, distance: add(dotI(e, base), I(2e-6)) };
  });
  const outside = finiteCuts(origin, Q, height, radius, edges, work);
  if (!outside) return;
  return (target) => {
    // The tessellated hull of a rounded box need not enclose its true limb.
    // Enclose the full oriented outer box as well as the packed support.
    const box = target.lo.map((lo, k) => {
      let hi = target.hi[k];
      if (target.r < 0) {
        if (!target.half || !target.v?.length) return [-Infinity, Infinity];
        const reach = target.half.reduce((sum, h, j) => sum + Math.abs(h * target.v[j][k]), 0);
        lo = Math.min(lo, target.c[k] - reach);
        hi = Math.max(hi, target.c[k] + reach);
      }
      return [lo - 2e-6, hi + 2e-6];
    });
    return outside(box);
  };
}
function finiteCuts(origin, Q, height, radius, edges, work) {
  const extent = mul(radius, norm(height));
  const centerHeight = dotI(height, offset(Q, origin));
  const heights = add(centerHeight, [-extent[1], extent[1]]);
  if (!(heights[0] > 0)) return;
  const cuts = [];
  for (const { e, distance } of edges) {
    const s = add(distance, dotI(e, offset(Q, origin)));
    const spread = mul(radius, norm(e));
    const slope = I(div(add(s, [-spread[1], spread[1]]), heights)[1]);
    cuts.push({ distance, coefficients: e.map((v, k) => sub(v, mul(slope, height[k]))) });
    work.edgePlanes++;
  }
  return (world) => {
    const box = offset(world, origin);
    for (const cut of cuts) {
      work.boxPlaneTests++;
      if (add(cut.distance, dotI(cut.coefficients, box))[1] < 0) return true;
    }
    return false;
  };
}

export function sphereRelayApertures(ball, shapes, authored) {
  const gates = new Map();
  const work = { branches: 0, edgePlanes: 0, boxPlaneTests: 0, excluded: 0, maskBytes: 0 };
  for (const gate of shapes) {
    if (gate.r !== 0 || (gate.kind !== 1 && gate.kind !== 4)) continue;
    const branches = [];
    for (const reflected of gate.kind === 1 ? [true] : [true, false]) {
      const outside = relayCuts(ball, gate, reflected, work);
      if (!outside) continue;
      const physical = authored?.relayTest(ball.i, gate.i, reflected);
      if (authored && !physical) continue;
      const mask = new Uint8Array(shapes.length);
      for (const target of shapes) {
        if (target !== gate && outside(target)) {
          if (physical) {
            work.authoredChecks = (work.authoredChecks ?? 0) + 1;
            if (!physical(target.i)) continue;
          }
          mask[target.i] = 1;
          work.excluded++;
        }
      }
      branches[Number(reflected)] = mask;
      work.branches++;
      work.maskBytes += mask.byteLength;
    }
    gates.set(gate.i, branches);
  }
  return {
    work,
    excludes(gate, target, reflected) {
      const mask = gates.get(gate.i)?.[Number(reflected)];
      if (!mask) return false;
      return target.members ? target.members.every((i) => mask[i] === 1) : mask[target.i] === 1;
    },
  };
}

// Evaluate a second enclosure from authored operands before a packed miss
// can remove a physical path. Membership in a finite skew chart follows
// from the duals V×N and N×U, both with half width N·N, N=U×V.
export function authoredRelayGeometry(room, work) {
  const charts = room.rectangles.map(sheetChart),
    boxes = [];
  const cross = (a, b) =>
    a.map((_, k) => sub(mul(a[(k + 1) % 3], b[(k + 2) % 3]), mul(a[(k + 2) % 3], b[(k + 1) % 3])));
  const abs = (x) => Math.max(-x[0], x[1]);
  for (const c of charts)
    boxes.push(
      c.center.map((q, k) => {
        const s = add(I(abs(I(c.axisU[k]))), I(abs(I(c.axisV[k]))))[1];
        return add(I(q), [-s, s]);
      }),
    );
  const solids = room.roundedBoxes.map(exactBoxGeometry);
  for (const s of solids)
    boxes.push(
      s.center.map((q, k) => {
        const r = I(s.radius);
        const reach = s.axes.reduce(
          (l, a, j) => add(l, mul(I(abs(I(a[k]))), I(subQ(s.halfSize[j], s.radius)))),
          r,
        )[1];
        return add(I(q), [-reach, reach]);
      }),
    );
  for (const solid of room.solids ?? [])
    for (const face of solid.faces) {
      const p = face.map((i) => solid.vertices[i]);
      boxes.push([0, 1, 2].map((k) => [Math.min(...p.map((v) => v[k])), Math.max(...p.map((v) => v[k]))]));
    }
  work.relaySupportBoxes = boxes.length;
  return (ball, id, reflected) => {
    const b = solids[ball - charts.length],
      c = charts[id],
      m = room.rectangles[id]?.material;
    if (
      !b ||
      b.halfSize.some((q) => subQ(q, b.radius).n) ||
      !c ||
      !(m?.kind === 'thinGlass' || (m?.kind === 'mirror' && reflected))
    )
      return;
    const O = c.center.map(I),
      C = b.center.map(I),
      u = c.axisU.map(I),
      v = c.axisV.map(I);
    const n = cross(u, v),
      nn = dotI(n, n),
      h = dotI(n, offset(C, O));
    if (!(nn[0] > 0) || (h[0] <= 0 && h[1] >= 0)) return;
    const step = div(mul(I(2), h), nn);
    const Q = reflected ? C.map((x, k) => sub(x, mul(n[k], step))) : C;
    const height = (reflected ? h[1] < 0 : h[0] > 0) ? n : n.map(neg);
    const edges = [cross(v, n), cross(n, u)].flatMap((e) =>
      [e, e.map(neg)].map((a) => ({ e: a, distance: nn })),
    );
    const outside = finiteCuts(O, Q, height, I(b.radius), edges, work);
    return outside && ((target) => !!boxes[target] && outside(boxes[target]));
  };
}

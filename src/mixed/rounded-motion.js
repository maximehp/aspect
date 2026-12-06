// Signed change of oriented line measure under a rigid translation.
// Project a convex body perpendicular to w. Every transverse fibre is
// an interval, so the moving projection gains and loses its transverse
// width times projected speed per unit time. A rounded box is a sum of
// three segments and a ball, mapped by the inverse authored frame.
import { exactBoxGeometry } from '../rounded-box.js';
import { subQ } from '../authored-scalar.js';
import { interval as I, add, mul, div, sqrt, pi } from '../elementary-interval.js';
import { passiveMaterialCollection } from './enclosed-air-supply.js';
import { diffuseVariation, squaredFrameNorm } from './diffuse-variation.js';
const axes = [0, 1, 2],
  sub = (a, b) => add(a, [-b[1], -b[0]]);
const sum = (terms) => terms.reduce(add, I(0));
const square = (x) => mul(x, x);
const norm = (v) => sqrt(sum(v.map(square)));
const dot = (a, b) => sum(a.map((x, j) => mul(x, b[j])));
const cross = (a, b) =>
  axes.map((j) => {
    const k = (j + 1) % 3,
      l = (j + 2) % 3;
    return sub(mul(a[k], b[l]), mul(a[l], b[k]));
  });
const magnitude = (x) => Math.max(-x[0], x[1]);
const disjoint = (a, b) => axes.some((j) => a[j][1] < b[j][0] || a[j][0] > b[j][1]);
const times = (x, y) => (x && y ? mul(I(x), I(y))[1] : 0);
const plus = (x, y) => (x && y ? add(I(x), I(y))[1] : x || y);

function lineSweep(shape, columns, velocity) {
  const radius = I(shape.radius),
    half = shape.halfSize.map((x) => I(subQ(x, shape.radius)));
  const generators = columns.map((u) => cross(u, velocity));
  const scale = squaredFrameNorm(columns);
  const speed = norm(velocity);
  const flat = sum(generators.map((v, j) => mul(half[j], norm(v))));
  // Integral |a.w| dOmega = 2 pi |a|. Integral |v cross w| = pi² |v|.
  const full = add(
    mul(mul(I(4), pi), flat),
    mul(mul(I(2), square(pi)), mul(radius, mul(sqrt(I(scale)), speed))),
  )[1];
  // Cauchy surface formula bounds one endpoint's intercepted line mass.
  const faces = mul(I(8), sum(axes.map((j) => mul(half[j], half[(j + 1) % 3]))));
  const fillets = mul(mul(I(4), pi), mul(radius, add(sum(half), radius)));
  const area = mul(I(scale), add(faces, fillets))[1];
  const lines = mul(pi, I(area))[1];
  function width(w) {
    const u = generators.map((g) => dot(g, w));
    return mul(I(2), add(mul(radius, norm(u)), sum(u.map((x, j) => mul(half[j], I(magnitude(x)))))))[1];
  }
  // All straight connections to a finite owner lie in one angular
  // cap about the displacement centre. Bound its solid angle and every
  // direction component without registering any directions.
  function through(swept, owner) {
    const delta = owner.map((x, j) => sub(x, swept[j]));
    const mid = delta.map(([l, h]) => mul(I(0.5), add(I(l), I(h))));
    const spread = norm(delta.map((x, j) => I(magnitude(sub(x, mid[j])))));
    const distance = norm(mid);
    if (!(distance[0] > spread[1])) return full;
    const s2 = square(div(spread, distance));
    const omega = mul(mul(I(2), pi), div(s2, add(I(1), sqrt(sub(I(1), s2)))));
    const near = norm(delta.map(([l, h]) => I(Math.max(0, l, -h))));
    if (!(near[0] > 0)) return full;
    const far = norm(delta.map((x) => I(magnitude(x))));
    const w = delta.map((x) => div(x, [near[0], far[1]]));
    return Math.min(full, times(omega[1], width(w)));
  }
  return { full, lines, width, through };
}

// The complete old incident field can be held fixed on a convex vacuum
// boundary around the sweep. Applying the difference of the two local
// operators there gives a signed source for the new passive room.
// Each sign spends at most one changed silhouette and one reflected
// output. This latter term can remain large even for a tiny translation.
export function roundedMotion(room, index, to, boxes, lamps, control) {
  const b = room.roundedBoxes?.[index],
    m = b?.material ?? { kind: 'diffuse', color: b?.color };
  if (
    !Number.isInteger(index) ||
    !b ||
    m.kind !== 'diffuse' ||
    to?.length !== 3 ||
    !to.every(Number.isFinite)
  )
    return;
  const start = exactBoxGeometry(b),
    end = exactBoxGeometry({ ...b, center: to });
  const shift = end.center.map((x, j) => subQ(x, start.center[j]));
  const id = room.rectangles.length + (room.solids?.length ?? 0) + index,
    box = boxes[id];
  if (!box?.coreDirections) return;
  const moving = shift.some((x) => x.n),
    velocity = shift.map(I);
  const swept = box.map((x, j) => add(x, [Math.min(0, velocity[j][0]), Math.max(0, velocity[j][1])]));
  const gas = (room.media ?? []).map((s) => s.center.map((x, j) => add(I(x), [-s.half[j], s.half[j]])));
  if (gas.some((g) => !disjoint(swept, g)) || boxes.some((o, j) => j !== id && !disjoint(swept, o))) return;
  const law = lineSweep(start, box.coreDirections, velocity);
  const rate = moving ? law.full : 0;
  const contained = axes.every((j) => swept[j][0] >= control[j][0] && swept[j][1] <= control[j][1]);
  const peak = axes.map((c) => Math.max(0, ...lamps.map((l) => l.rgb[c])));
  const direct = [0, 0, 0],
    separate = [0, 0, 0];
  for (const lamp of lamps) {
    const measure = moving ? law.through(swept, boxes[lamp.id]) : 0;
    for (const c of axes) {
      direct[c] = plus(direct[c], times(measure, lamp.rgb[c]));
      const residual = moving ? plus(Math.min(rate, law.lines), times(m.color[c], law.lines)) : 0;
      const cost = contained ? Math.min(lamp.entry, residual) : residual;
      separate[c] = plus(separate[c], times(cost, lamp.rgb[c]));
    }
  }
  const blocked = peak.map((x) => times(x, Math.min(rate, law.lines)));
  const reflected = peak.map((x, c) => (moving ? times(times(x, m.color[c]), law.lines) : 0));
  const variation = moving ? diffuseVariation(room, boxes, gas, id, swept, velocity, rate, peak) : undefined;
  const each = blocked.map((x, c) => {
    const law = variation?.channels?.[c];
    return Math.min(separate[c], plus(x, reflected[c]), law?.incoming === 0 ? law.fixed : Infinity);
  });
  if (![rate, law.lines, ...direct, ...each].every(Number.isFinite)) return;
  return {
    rate,
    intercept: law.lines,
    direct,
    blocked,
    reflected,
    variation,
    each,
    directionalRate(w) {
      if (w?.length !== 3 || !w.every(Number.isFinite)) return;
      const v = w.map(I),
        length = norm(v);
      if (!(length[0] > 0)) return;
      return moving ? law.width(v.map((x) => div(x, length))) : 0;
    },
    atSheet(j) {
      const r = room.rectangles[j];
      if (!Number.isInteger(j) || !r || r.emission) return;
      return passiveMaterialCollection(r.material ?? { kind: 'diffuse', color: r.color }, each);
    },
  };
}

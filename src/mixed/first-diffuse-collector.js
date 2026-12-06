// First Lambertian donation to an arbitrary finite axial detector. Pull a
// possible second-flight obstruction back through the SAME first material
// position to the emitting gate. Both legs then use its original aperture.
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
import { subQ, exact } from '../authored-scalar.js';
import { finitePupilMeasure } from './finite-pupil-measure.js';
import { clearBoxFlight } from './convex-flight-clearance.js';
const dims = [0, 1, 2],
  one = I(1),
  zero = I(0),
  neg = (q) => [-q[1], -q[0]],
  sub = (a, b) => add(a, neg(b));
const clip = (a, b) => [Math.max(a[0], b[0]), Math.min(a[1], b[1])],
  empty = (b) => b.some((r) => r[1] < r[0]);
const quotient = (a, b) => (b[0] > 0 ? div(a, b) : b[1] < 0 ? div(neg(a), neg(b)) : undefined);
const mag = (q) => [Math.max(0, q[0], -q[1]), Math.max(-q[0], q[1])];
function pullback(box, beam) {
  const depth = sub(box[beam.k], beam.gate);
  return beam.uv.map((j, t) => sub(box[j], mul(beam.slopes[t], depth)));
}
function illuminatedBounds(shape, axis, beam) {
  const { k, uv, frame, gate, slopes } = beam;
  const b = shape.map((r) => r.slice()),
    ap = frame.map(([l, h]) => [l[0], h[1]]);
  if (axis !== k) {
    const i = uv.indexOf(axis),
      x = quotient(sub(b[axis], ap[i]), slopes[i]);
    if (x) b[k] = clip(b[k], add(gate, x));
  }
  const depth = sub(b[k], gate);
  for (const [i, j] of uv.entries()) b[j] = clip(b[j], add(ap[i], mul(slopes[i], depth)));
  return b;
}
function footprint(donor, target, obstacle, axis) {
  // X=(1-t)Y+tP for an intermediate point X, finite detector Y and
  // illuminated donor P. A common t bounds every transverse coordinate.
  let t = [0, 1];
  for (const j of dims) {
    const x = quotient(sub(obstacle[j], target[j]), sub(donor[j], target[j]));
    if (x) t = clip(t, x);
  }
  if (t[1] < t[0]) return;
  if (t[0] <= 0) return donor;
  const b = donor.map((r, j) =>
    j === axis ? r : clip(r, add(target[j], div(sub(obstacle[j], target[j]), t))),
  );
  return empty(b) ? undefined : b;
}
const normalOf = (axis, sign) => dims.map((j) => I(j === axis ? sign : 0));
export function prepareFirstDiffuse(room, fixed, beam) {
  const physical = [...room.rectangles, ...(room.solids ?? []), ...(room.roundedBoxes ?? [])],
    rows = new Map();
  for (const [id, body] of physical.entries()) {
    const m = body.material ?? { kind: 'diffuse', color: body.color };
    if (body.emission || m.kind !== 'diffuse' || !m.color?.some((v) => v > 0)) continue;
    const sh = fixed.rectangles[id],
      axis = sh ? dims.find((i) => !subQ(sh[i][1], sh[i][0]).n) : undefined;
    const b = axis === undefined ? fixed.geometry[id] : illuminatedBounds(fixed.geometry[id], axis, beam);
    if (empty(b) || mul(I(beam.sign), sub(b[beam.k], beam.gate))[1] <= 0) continue;
    const incident =
      axis === undefined
        ? [-1, 1]
        : axis === beam.k
          ? I(beam.sign)
          : mul(I(beam.sign), beam.slopes[beam.uv.indexOf(axis)]);
    let incoming = 0;
    if (axis === undefined) incoming = Math.min(1, mul(I(4), I(finitePupilMeasure(beam.sourcePupil, b)))[1]);
    else
      for (const sign of [-1, 1])
        if (sign > 0 ? incident[0] <= 0 : incident[1] >= 0)
          incoming = Math.max(incoming, finitePupilMeasure(beam.sourcePupil, b, normalOf(axis, sign)));
    const bright = m.color.map((r, c) =>
      r && incoming ? mul(I(r), mul(I(beam.tint[c]), I(incoming)))[1] : 0,
    );
    const area =
      axis === undefined
        ? 0
        : dims.filter((i) => i !== axis).reduce((v, i) => mul(v, sub(I(b[i][1]), I(b[i][0]))), one)[1];
    const pupil = axis === undefined ? null : { box: b, origin: b, unit: normalOf(axis, 1), area };
    rows.set(id, { sh, axis, b, incident, bright, color: m.color, pupil });
  }
  return rows;
}
export function firstDiffuseCollector(
  possibleOwners,
  fixed,
  beam,
  sigma,
  observe,
  detector,
  owner = -1,
  evaluate,
  rows,
  audit = false,
) {
  if (
    !Array.isArray(detector) ||
    detector.length !== 3 ||
    !detector.every((r) => r?.length === 2 && r.every(Number.isFinite) && r[1] >= r[0])
  )
    return;
  const flat = dims.filter((j) => detector[j][1] === detector[j][0]);
  if (flat.length !== 1) return;
  const normal = flat[0];
  if (owner !== -1) {
    const sheet = fixed.rectangles[owner];
    if (
      !sheet ||
      !dims.every(
        (j) =>
          subQ(exact(detector[j][0]), sheet[j][0]).n >= 0n &&
          subQ(sheet[j][1], exact(detector[j][1])).n >= 0n,
      ) ||
      subQ(sheet[normal][1], sheet[normal][0]).n
    )
      return;
  }
  const area = dims
    .filter((j) => j !== normal)
    .reduce((a, j) => mul(a, sub(I(detector[j][1]), I(detector[j][0]))), one);
  const scores = new Map(),
    shadows = [],
    capacity = [[], []],
    separate = [0, 0, 0];
  let checks = 0,
    donors = 0,
    individualReads = 0;
  function admit({ b, bright, pupil }) {
    for (const [i, side] of [-1, 1].entries()) {
      const range = sub(b[normal], detector[normal]);
      if (side > 0 ? range[1] <= 0 : range[0] >= 0) continue;
      const angle = pupil ? finitePupilMeasure(pupil, detector, normalOf(normal, side)) : 1;
      if (angle > 0) capacity[i].push({ angle, bright });
    }
  }
  const aperture = beam.frame.map(([l, h]) => [l[0], h[1]]);
  for (const [id, row] of rows) {
    if (!possibleOwners.has(id) || id === owner) continue;
    const { sh, axis: j, b, incident, color } = row;
    if (j === undefined) {
      scores.set(id, [[0, 0, 0], color]);
      admit(row);
      continue;
    }
    const delta = detector.map((r, i) => sub(r, b[i]));
    const facing = incident[0] > 0 ? neg(delta[j]) : incident[1] < 0 ? delta[j] : [0, mag(delta[j])[1]];
    if (facing[1] <= 0) continue;
    admit(row);
    donors++;
    if (!audit) continue;
    const distance2 = delta.reduce((r, v) => {
      const a = mag(v);
      return add(r, mul(a, a));
    }, zero);
    const den = mul(pi, mul(distance2, distance2)),
      height = mag(delta[normal]);
    if (den[1] <= 0 || height[1] === 0) continue;
    const numerator = mul(area, mul([Math.max(0, facing[0]), facing[1]], height));
    const upper = den[0] > 0 ? Math.min(1, div(numerator, den)[1]) : 1;
    if (!upper) continue;
    const lower = Math.max(0, div(I(numerator[0]), I(den[1]))[0]);
    const far = sqrt(distance2)[1];
    scores.set(id, [
      color.map((v, c) =>
        lower && v ? Math.max(0, mul(I(v), mul(I(lower), beerEnclosure(mul(I(far), sigma[c])[1])))[0]) : 0,
      ),
      color.map((v) => (v ? Math.min(1, mul(I(v), I(upper))[1]) : 0)),
    ]);
    if (!lower) continue;
    const second = [];
    for (const [other, o] of fixed.geometry.entries()) {
      if (other === id || other === owner) continue;
      checks++;
      if (clearBoxFlight(b, detector, [o])) continue;
      const obstruction = footprint(b, detector, o, j);
      if (!obstruction) continue;
      const rect = pullback(obstruction, beam).map((r, t) => clip(r, aperture[t]));
      if (rect.every(([l, h]) => h > l)) {
        shadows.push({ owner: id, rect });
        second.push(rect);
      }
    }
    const arrival = evaluate(sh, j, id, second);
    if (arrival) {
      individualReads++;
      for (const c of dims)
        if (arrival.unit[0][c] && scores.get(id)[0][c])
          separate[c] = Math.max(
            0,
            add(I(separate[c]), mul(I(arrival.unit[0][c]), I(scores.get(id)[0][c])))[0],
          );
    }
  }

  // A ray arriving at one detector side has one last diffuse owner.
  // Integrate the radiance-height levels over at most one projected hemisphere.
  const reciprocal = dims.map((c) => {
    let total = zero;
    for (const side of capacity) {
      const rows = side.slice().sort((a, b) => b.bright[c] - a.bright[c]);
      let angles = zero;
      for (let i = 0; i < rows.length; i++) {
        angles = add(angles, I(rows[i].angle));
        const step = sub(I(rows[i].bright[c]), I(rows[i + 1]?.bright[c] ?? 0));
        total = add(total, mul(I(Math.min(1, angles[1])), I(Math.max(0, step[1]))));
      }
    }
    return total[1] > 0 ? mul(mul(pi, area), total)[1] : 0;
  });
  if (!audit)
    return { unit: [[0, 0, 0], reciprocal], donors, flightChecks: 0, shadowSupports: 0, integrals: 0 };
  const result = observe((_, id) => scores.get(id), shadows);
  if (!result) return;
  const unit = [
    separate.map((v, c) => Math.max(v, result.unit[0][c])),
    reciprocal.map((v, c) => Math.min(v, result.unit[1][c])),
  ];
  return {
    ...result,
    unit,
    forward: result.unit,
    separate,
    reciprocal,
    donors,
    individualReads,
    flightChecks: checks,
    shadowSupports: shadows.length,
  };
}

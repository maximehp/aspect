// Integrate a single isotropic collision over the prolate half-spheroid of
// broken flights between two points on one outward-facing Lambertian plane.
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure, logRatio } from '../elementary-interval.js';
import { exact, subQ } from '../authored-scalar.js';
const sub = (a, b) => add(a, [-b[1], -b[0]]),
  scale = (s, a) => mul(I(s), a),
  sq = (a) => mul(a, a);

export function planarCollisionMass(u) {
  if (u === Infinity) return [1, 1];
  if (!(u > 1)) return [0, 0];
  const U = I(u),
    inv = div(I(1), U),
    excess = sub(U, I(1)),
    factor = mul(excess, add(I(1), inv));
  // At very large U the finite mass is within 4U/[3(U²-1)] of one.
  const tail = u >= 2 ? div(scale(4, inv), scale(3, sub(I(1), sq(inv))))[1] : 1;
  const lower = Math.max(0, sub(I(1), I(tail))[0]);
  if (u > 1e5) return [lower, 1];
  const log = logRatio(excess, add(U, I(1)), I(2));
  const result = sub(scale(0.25, mul(sq(factor), log)), scale(0.5, mul(sq(excess), inv)));
  return [Math.max(lower, result[0]), Math.min(1, result[1])];
}

// The centred position maximizes the integral of 1/r over a rectangle.
export function planarAreaPotential(box, axis) {
  const [a, b] = box.flatMap((r, j) => (j === axis ? [] : [scale(0.5, sub(I(r[1]), I(r[0])))]));
  if (a[0] <= 0 || b[0] <= 0) return Infinity;
  const hyp = sqrt(add(sq(a), sq(b)));
  function edge(x, y) {
    const width = add(y, div(sq(y), add(hyp, x)));
    return mul(x, logRatio(x, add(hyp, y), width));
  }
  return scale(4, add(edge(a, b), edge(b, a)))[1];
}

// Encapsulate all single-scatter flights within a convex portion of the
// authored air. A half-spheroid of minor radius e stays inside the segment
// joining its foci enlarged by e. The material must emit at one focus.
export function planarAirOpening(source, patch, light, medium, air, blocks) {
  const { x, z } = source.clearSolarDomain,
    y = source.axis,
    sign = source.sign,
    gate = source.gateGeometry,
    plane = source.qbox[y][0];
  if (subQ(plane, air[y][0]).n < 0n || subQ(plane, air[y][1]).n > 0n) return;
  const height = (b) => scale(sign, sub(b, I(plane)));
  const cap = sign > 0 ? subQ(air[y][1], plane) : subQ(plane, air[y][0]);
  let H = I(cap)[0];
  if (H <= 0) return;
  const axes = [x, z],
    room = axes.map((j) => [I(air[j][0])[1], I(air[j][1])[0]]);
  const ranges = axes.map((j, t) => [Math.max(room[t][0], patch[j][0]), Math.min(room[t][1], patch[j][1])]);
  if (ranges.some(([l, r]) => r <= l)) return;
  const screens = [];
  for (const b of blocks) {
    const vertical = height(b[y]);
    if (vertical[1] <= 0 || vertical[0] >= H) continue;
    const choices = axes.flatMap((j, t) => {
      const [l, h] = ranges[t];
      return b[j][1] < l
        ? [{ t, edge: 0, v: b[j][1], gap: l - b[j][1] }]
        : b[j][0] > h
          ? [{ t, edge: 1, v: b[j][0], gap: b[j][0] - h }]
          : [];
    });
    if (!choices.length) H = Math.min(H, vertical[0]);
    else screens.push({ vertical, choices });
  }
  if (H <= 0) return;
  for (const { vertical, choices } of screens) {
    if (vertical[0] >= H) continue;
    const best = choices.reduce((a, b) => (a.gap > b.gap ? a : b));
    const C = room[best.t];
    C[best.edge] = best.edge ? Math.min(C[1], best.v) : Math.max(C[0], best.v);
  }
  // Where the solar region touches a clearance plane, move its endpoint
  // inward, retaining at least the middle half along either tangent.
  const inset = Math.min(H, ...ranges.map(([l, h]) => (h - l) / 4));
  const donor = ranges.map(([l, h], t) => [
    Math.max(l, add(I(room[t][0]), I(inset))[1]),
    Math.min(h, sub(I(room[t][1]), I(inset))[0]),
  ]);
  if (donor.some(([l, h]) => h <= l)) return;
  const radius = (l, h, t) => Math.min(sub(I(l), I(room[t][0]))[0], sub(I(room[t][1]), I(h))[0]);
  const clearance = Math.min(H, ...donor.map(([l, h], t) => radius(l, h, t)));
  if (!(clearance > 0)) return;
  const widths = donor.map(([l, h]) => sub(I(h), I(l))),
    area = mul(...widths);
  const centre = donor.map(([l, h]) => scale(0.5, add(I(l), I(h))));
  const variance = div(add(sq(widths[0]), sq(widths[1])), I(12));
  const entry = scale(light.metric, add(scale(gate.sign, sub(patch[x], gate.box[x])), I(light.spill)));
  const coefficient = medium.scattering.map((s, c) =>
    Math.max(
      0,
      div(
        mul(scale(s, I(light.unit[c])), beerEnclosure(Math.max(0, mul(gate.sigma[c], entry)[1]))),
        scale(4, pi),
      )[0],
    ),
  );

  return {
    donor,
    room,
    read(p) {
      const e = Math.min(clearance, ...axes.map((j, t) => radius(p[j], p[j], t)));
      if (!(e > 0)) return;
      const offsets = axes.map((j, t) => sub(I(p[j]), centre[t]));
      const fourE2 = scale(4, sq(I(e)));
      function transmitted(t, geometric) {
        if (!(t[1] > 0 && Number.isFinite(t[1]))) return [0, 0, 0];
        const U = sqrt(add(I(1), div(fourE2, I(t[1]))))[0];
        const mass = planarCollisionMass(U)[0],
          length = sqrt(add(I(t[1]), fourE2));
        return coefficient.map((v, c) =>
          v && mass
            ? Math.max(
                0,
                mul(
                  scale(v, I(mass)),
                  mul(geometric, beerEnclosure(Math.max(0, mul(gate.sigma[c], length)[1]))),
                )[0],
              )
            : 0,
        );
      }
      // At fixed minor diameter r and prolate latitude v, the joint kernel
      // is proportional to exp(-sigma sqrt(t+r²)) /
      // [sqrt(t+r²) (r²+(1-v²)t)²], t being squared focal separation.
      // This positive mixture is convex decreasing in t, including Beer.
      const mean2 = offsets.reduce((v, u) => add(v, sq(u)), variance);
      const whole = transmitted(mean2, div(area, sqrt(I(mean2[1]))));
      // The singular 1/d integrates exactly to 2*pi*R over an emitting
      // disk centred on the observer. Its radial measure is uniform in d.
      const R = Math.min(
        ...axes.map((j, t) => Math.min(sub(I(p[j]), I(donor[t][0]))[0], sub(I(donor[t][1]), I(p[j]))[0])),
      );
      if (!(R > 0)) return whole;
      const disk = transmitted(sq(I(R)), scale(2, mul(pi, I(R))));
      return whole.map((v, c) => Math.max(v, disk[c]));
    },
  };
}

// In a closed room every admitted straight ray has a first forward boundary.
// At one aperture intercept every possible boundary retains its own reward.
// Integrate extrema with the existing physical aperture measure. The edge
// sweep is transient and stores no illumination cells or receiver samples.
import { interval as I, add, mul, sqrt, beerEnclosure } from '../elementary-interval.js';
import { exact, subQ } from '../authored-scalar.js';

const channels = [0, 1, 2],
  zero = () => [0, 0, 0];
const minus = (a, b) => add(a, [-b[1], -b[0]]);
const positive = (a, b, side) => (a && b ? Math.max(0, mul(I(a), I(b))[side]) : 0);
const ordered = (values) => [...new Set(values)].sort((a, b) => a - b);
export function closedFirstArrival(room, gateBox, limits, beam, masks, sigma) {
  const { k, uv, sign, weight, cut } = beam;
  // limits comes from the exact six-face coverage proof in enclosedAirSupply.
  // Use this result only for a complete pane contained in that proved face.
  if (
    !gateBox ||
    subQ(gateBox[k][0], limits[k][sign > 0 ? 0 : 1]).n ||
    uv.some((j) => subQ(gateBox[j][0], limits[j][0]).n < 0n || subQ(limits[j][1], gateBox[j][1]).n < 0n)
  )
    return;
  const inside = beam.frame.map(([a, b]) => [a[1], b[0]]);
  const outside = beam.frame.map(([a, b]) => [a[0], b[1]]);
  const owners = [...room.rectangles, ...(room.solids ?? []), ...(room.roundedBoxes ?? [])];
  const half = room.media[0].half;
  // The entire unscattered segment, including the part outside the pane,
  // can spend at most one diagonal in a single convex homogeneous medium.
  const longest = mul(I(2), sqrt(half.reduce((v, h) => add(v, mul(I(h), I(h))), I(0))))[1];
  const survival = sigma.map((s) => beerEnclosure(mul(s, I(longest))[1])[0]);
  // Intersect the physical body with each side of the gate *before*
  // projecting. A full-depth floor ending at the entrance can obstruct
  // an exterior flight only along its front edge.
  const shell = limits.map(([l, h]) => [I(l)[0], I(h)[1]]);
  const clipped = [];
  for (const m of masks)
    for (const front of [true, false]) {
      if (front ? m.depth[0] > 0 : m.depth[1] < 0) continue;
      const box = m.box.map(([a, b], j) =>
        front ? [a, b] : [Math.max(a, shell[j][0]), Math.min(b, shell[j][1])],
      );
      if (front) {
        if (sign > 0) box[k][1] = Math.min(box[k][1], beam.gate[1]);
        else box[k][0] = Math.max(box[k][0], beam.gate[0]);
      }
      if (box.some(([a, b]) => a > b)) continue;
      const shift = minus(box[k], beam.gate);
      const rect = uv.map((j, t) => {
        const r = minus(box[j], mul(beam.slopes[t], shift));
        return [Math.max(outside[t][0], r[0]), Math.min(outside[t][1], r[1])];
      });
      if (rect.every(([a, b]) => a < b)) clipped.push({ owner: m.owner, rect, front });
    }
  function observe(score, secondShadows = []) {
    const events = clipped.map((m) => {
      const value = m.front ? undefined : score(owners[m.owner], m.owner);
      if (
        value &&
        (value.length !== 2 ||
          value.some((row) => row.length !== 3 || row.some((v) => !Number.isFinite(v) || v < 0 || v > 1)) ||
          value[0].some((v, c) => v > value[1][c]))
      )
        throw RangeError('A terminal observable must have ordered RGB bounds in [0,1]');
      return { ...m, back: !m.front, value: value ?? [zero(), zero()] };
    });
    events.push(...secondShadows.map((m) => ({ ...m, second: true })));
    const y = ordered([...outside[0], ...events.flatMap((e) => e.rect[0])]);
    const lo = zero(),
      hi = zero();
    let integrals = 0,
      segments = 0;
    function integrate(rect, rewards) {
      if (rewards.every((v) => !v[1])) return true;
      const inner = rect.map(([a, b], t) => [Math.max(a, inside[t][0]), Math.min(b, inside[t][1])]);
      const outerMass = cut(rect)?.area;
      if (!outerMass || !outerMass.every(Number.isFinite)) return false;
      let lowerMass = 0;
      if (rewards.some((v) => v[0]) && inner.every(([a, b]) => a < b))
        lowerMass = inner.every((v, t) => v[0] === rect[t][0] && v[1] === rect[t][1])
          ? outerMass[0]
          : (cut(inner)?.area[0] ?? 0);
      integrals++;
      for (const c of channels) {
        const l = positive(lowerMass, rewards[c][0], 0),
          h = positive(outerMass[1], rewards[c][1], 1);
        if (l) lo[c] = Math.max(0, add(I(lo[c]), I(l))[0]);
        if (h) hi[c] = add(I(hi[c]), I(h))[1];
      }
      return true;
    }
    for (let i = 1; i < y.length; i++) {
      const span = [y[i - 1], y[i]],
        active = events.filter((e) => e.rect[0][0] < span[1] && e.rect[0][1] > span[0]);
      const z = ordered([...outside[1], ...active.flatMap((e) => e.rect[1])]);
      let last;
      for (let j = 1; j < z.length; j++) {
        const depth = [z[j - 1], z[j]],
          row = active.filter((e) => e.rect[1][0] < depth[1] && e.rect[1][1] > depth[0]);
        const possible = row.filter((e) => e.back),
          blocked = row.some((e) => e.front),
          occluded = new Set(row.filter((e) => e.second).map((e) => e.owner));
        const rewards = channels.map((c) =>
          possible.length
            ? [
                blocked ? 0 : Math.min(...possible.map((e) => (occluded.has(e.owner) ? 0 : e.value[0][c]))),
                Math.max(...possible.map((e) => e.value[1][c])),
              ]
            : [0, 1],
        );
        segments++;
        if (last && rewards.every((v, c) => v[0] === last.rewards[c][0] && v[1] === last.rewards[c][1]))
          last.depth[1] = depth[1];
        else {
          if (last && !integrate([span, last.depth], last.rewards)) return;
          last = { depth, rewards };
        }
      }
      if (last && !integrate([span, last.depth], last.rewards)) return;
    }
    const unit = [
      lo.map((v, c) => positive(v, positive(weight[0][c], survival[c], 0), 0)),
      hi.map((v, c) => positive(v, weight[1][c], 1)),
    ];
    return { unit, integrals, segments, obstacles: events.length };
  }
  observe.possibleOwners = new Set(clipped.filter((m) => !m.front).map((m) => m.owner));
  return observe;
}
export function diffuseFirstAbsorption(body) {
  const law = body.material ?? { kind: 'diffuse', color: body.color };
  if (
    body.emission ||
    law.kind !== 'diffuse' ||
    !law.color?.every((v) => Number.isFinite(v) && v >= 0 && v <= 1)
  )
    return;
  const loss = law.color.map((v) => (v === 1 ? I(0) : v === 0 ? I(1) : minus(I(1), I(v))));
  return [loss.map((v) => Math.max(0, v[0])), loss.map((v) => Math.min(1, v[1]))];
}

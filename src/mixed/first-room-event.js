// Split the first event after emission. Straight plate transmission does not
// change direction. A photon which reaches a mirror or solid dielectric before
// its first diffuse or volume event spends one unit of the exceptional power.
import { interval as I, add, mul, div, pi } from '../elementary-interval.js';
import { exact, addQ, subQ } from '../authored-scalar.js';
import { firstRedirectEnvelope } from './first-redirect-envelope.js';
import { finitePupilMeasure } from './finite-pupil-measure.js';
const axes = [0, 1, 2],
  one = I(1);
const neg = (v) => [-v[1], -v[0]],
  sub = (a, b) => add(a, neg(b));
const prod = (a, b) => (a && b ? mul(I(a), I(b))[1] : 0);
const sum = (a, b) => (a && b ? add(I(a), I(b))[1] : a || b);
const ratio = (a, b) => (a ? (b > 0 ? div(I(a), I(b))[1] : Infinity) : 0);
function intersectsGate(from, to, gate, k) {
  const d = sub(to[k], from[k]),
    positive = d[0] > 0;
  if (!positive && d[1] >= 0) return true;
  const offset = sub(gate.origin[k], from[k]);
  const t = positive ? div(offset, d) : div(neg(offset), neg(d));
  if (t[0] > 1 || t[1] < 0) return false;
  return axes.every((j) => {
    if (j === k) return true;
    const x = add(from[j], mul(t, sub(to[j], from[j])));
    return x[1] >= gate.box[j][0] && x[0] <= gate.box[j][1];
  });
}
export function firstRoomEvent({
  room,
  sheets,
  planes,
  donors,
  bodies,
  ingress,
  ballPupil,
  shell,
  sides,
  enclosed,
  collect,
}) {
  const glazing = planes.filter((p) => p.plate);
  if (glazing.length !== 1) return;
  const gate = glazing[0].g,
    k = gate.normal.findIndex((q) => q.n);
  if (gate.normal.filter((q) => q.n).length !== 1) return;
  const medium = room.media[0],
    air = medium.center.map((v, j) => add(I(v), [-medium.half[j], medium.half[j]]));
  const height = gate.range[k][0];
  const center = exact(medium.center[k]),
    radius = exact(medium.half[k]);
  const airRange = [subQ(center, radius), addQ(center, radius)];
  const resets = [
    ...donors,
    {
      box: air,
      rho: medium.scattering.map((s, c) => Math.min(1, ratio(s, add(I(s), I(medium.absorption[c]))[0]))),
      top: 1,
      volume: true,
    },
  ];
  const interior = new Map();
  for (const s of sides) {
    if (!s.geom.range.every(([l, h], j) => I(l)[0] > I(shell[j][0])[1] && I(h)[1] < I(shell[j][1])[0]))
      continue;
    if (!interior.has(s.id)) interior.set(s.id, []);
    interior.get(s.id).push(s);
  }
  const lamps = ingress.perLamp.map((lamp, i) => {
    const source = sheets[lamp.emitter],
      plane = gate.origin[k];
    const reflect = (r, j) => (j === k ? sub(mul(I(2), plane), r) : r);
    const image = {
      ...source,
      origin: source.origin.map(reflect),
      box: source.box.map(reflect),
      unit: source.unit.map((r, j) => (j === k ? neg(r) : r)),
    };
    const common = [0, 0, 0],
      limiting = [];
    const angular = [];
    const below = source.box[k][1] < plane[0],
      above = source.box[k][0] > plane[1];
    for (const s of resets) {
      const inside = interior.get(s.i);
      // A specular return stays strictly on the incident side of the plate.
      // Exact closed ranges include flush walls and the gas up to the pane.
      const range = s.volume ? airRange : s.g?.range[k];
      const across =
        range && ((below && subQ(range[0], height).n >= 0n) || (above && subQ(range[1], height).n <= 0n));
      const direct = !inside || intersectsGate(s.box, source.box, gate, k);
      const reflected = !inside && !across;
      // Both terms must use the same receiving hemisphere.
      const angle = (n) =>
        sum(
          direct ? finitePupilMeasure(source, s.box, n) : 0,
          reflected ? finitePupilMeasure(image, s.box, n) : 0,
        );
      const measure = s.g
        ? Math.max(angle(s.g.unit), angle(s.g.unit.map(neg)))
        : prod(s.volume ? 1 : 4, angle());
      const pupil = Math.min(1, prod(s.top, measure));
      const row = { rho: s.rho, p: [] };
      if (s.volume) angular.unshift(row);
      else angular.push(row);
      for (const c of axes) {
        const p = inside ? Math.min(pupil, Math.max(...inside.map((side) => side.lamps[i].t.p[c]))) : pupil;
        row.p.push(pupil);
        const gain = s.rho[c],
          drive = prod(gain, p);
        // A direct hit and all later events share one probability measure.
        const cap =
          drive === 0 && gain === 1
            ? 1
            : Math.min(1, ratio(drive, add(sub(one, I(gain)), mul(I(gain), I(p)))[0]));
        if (cap > common[c]) {
          common[c] = cap;
          limiting[c] = s.volume ? 'air' : s.i;
        }
      }
    }
    // A gas event pays its own albedo. Only its direct pupil can see unit
    // brightness. All other common histories have already redistributed.
    const gas = angular[0];
    const commonAir = common.map((v, c) =>
      Math.min(v, prod(gas.rho[c], sum(v, prod(gas.p[c], sub(one, I(v))[1])))),
    );
    let fraction = 0;
    const first = [],
      entries = [];
    for (const item of [...bodies, ...planes.filter((p) => !p.plate)]) {
      const box = item.g?.box ?? item.box;
      const visible = intersectsGate(box, source.box, gate, k);
      const f = !visible
        ? 0
        : item.g
          ? finitePupilMeasure(item.g, source.box, source.unit)
          : ballPupil(item, source.box, source.unit);
      first.push({ id: item.i, gate: visible, fraction: f });
      entries.push({ id: item.i, gate: visible, box });
      fraction = sum(fraction, f);
    }
    const power = prod(prod(pi[1], source.area), Math.min(1, fraction));
    const tagged = new Set(first.filter((f) => f.gate).map((f) => f.id));
    const admitted = tagged.size
      ? ingress.firstBoundaryPower?.(lamp.emitter, (_, id) =>
          tagged.has(id)
            ? [
                [1, 1, 1],
                [1, 1, 1],
              ]
            : undefined,
        )
      : undefined;
    return {
      boundary: admitted
        ? { unit: admitted.unit, integrals: admitted.integrals, segments: admitted.segments }
        : undefined,
      exceptional: lamp.directPower.map((v, c) => Math.min(v, power, admitted?.unit[1][c] ?? Infinity)),
      id: lamp.emitter,
      common,
      commonAir,
      limiting,
      envelope: enclosed
        ? firstRedirectEnvelope(
            medium,
            gate,
            k,
            source.box,
            entries,
            angular,
            collect && ((v) => collect(i, v)),
          )
        : undefined,
      first,
      unitPower: power,
      excluded: first.every((q) => !q.gate),
    };
  });
  return lamps;
}

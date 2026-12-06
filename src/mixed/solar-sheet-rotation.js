import { exact, addQ, subQ, mulQ, divQ, absQ, dotQ, crossQ } from '../authored-scalar.js';
import { interval as I, add, mul } from '../elementary-interval.js';
import { rotationSheetDrive } from './rotation-sheet-drive.js';

const axes = [0, 1, 2],
  half = exact(0.5);
const difference = (a, b) => a.map((x, j) => subQ(x, b[j]));
function portion(chart, box) {
  const center = chart.center.slice(),
    vectors = [];
  for (const axis of [chart.axisU, chart.axisV]) {
    const indices = axes.filter((j) => axis[j].n);
    if (indices.length !== 1) return;
    const j = indices[0],
      [l, h] = box[j].map(exact);
    if (subQ(h, l).n <= 0n || [l, h].some((x) => subQ(absQ(subQ(x, center[j])), absQ(axis[j])).n > 0n))
      return;
    center[j] = mulQ(half, addQ(l, h));
    vectors.push(axes.map((i) => (i === j ? mulQ(half, subQ(h, l)) : exact(0))));
  }
  return { center, axisU: vectors[0], axisV: vectors[1] };
}
function common(a, b) {
  const result = [];
  for (const [l, h] of a)
    for (const [x, y] of b) {
      const left = Math.max(l, x),
        right = Math.min(h, y);
      if (left < right) result.push([left, right]);
    }
  return result;
}
// fullSource factors the emitter's affine projected height out of the
// joint distance, glazing and atmosphere integral. Its uniform credit
// uses a lower height over the box. Dividing by the true patch minimum
// and multiplying by the actual height therefore remains conservative.
export function solarSheetRotation(authored, chart, medium, side, lamp, strips, restrict) {
  const normal = crossQ(chart.axisU, chart.axisV);
  if (dotQ(normal, difference(authored.center, chart.center)).n * BigInt(side) <= 0n) return;
  const source = crossQ(lamp.axisU, lamp.axisV);
  const terms = [];
  for (const { box, lower, returned } of strips) {
    const part = portion(chart, box);
    if (!part || !(lower.some(Boolean) || returned?.some(Boolean))) continue;
    const a = dotQ(source, difference(part.center, lamp.center)),
      u = dotQ(source, part.axisU),
      v = dotQ(source, part.axisV);
    const minimum = subQ(a, addQ(absQ(u), absQ(v)));
    if (minimum.n <= 0n) continue;
    const coefficients = [a, u, v].map((x) => divQ(x, minimum));
    const drive = rotationSheetDrive(authored, part, medium, coefficients, false, true);
    const mask = restrict(part);
    if (!mask || !drive) continue;
    // The same aperture carries all disjoint earlier returns. Its affine
    // height divided by the maximum is at most one everywhere. Fold that
    // guaranteed fraction into the existing height moment once at bind.
    let power = lower;
    if (returned?.some(Boolean)) {
      const maximum = addQ(a, addQ(absQ(u), absQ(v)));
      const fraction = I(divQ(minimum, maximum));
      power = lower.map((x, c) => {
        const extra = mul(fraction, I(returned[c]))[0];
        return extra > 0 ? Math.max(x, add(I(x), I(extra))[0]) : x;
      });
    }
    terms.push({ drive, mask, lower: power });
  }
  if (!terms.length) return;
  const contact = rotationSheetDrive(authored, chart, medium, [1, 0, 0], false, true);
  const bind = (orbit) => {
    const active = [];
    for (const term of terms) {
      if (!orbit.arcs[0].length && !orbit.reflected[0]) break;
      const patch = term.mask(...orbit.maskArguments);
      const arcs = [common(orbit.arcs[0], patch.arcs[0]), []];
      const reflected = [orbit.reflected[0] && patch.reflected[0], 0];
      if (!arcs[0].length && !reflected[0]) continue;
      // Both masks have the same terminal plane. The full-sheet air
      // minimum remains valid on each restricted subarc.
      const transmission = [
        arcs[0].map(([l, h]) => orbit.transmission[0][orbit.arcs[0].findIndex(([a, b]) => l >= a && h <= b)]),
        [],
      ];
      active.push({ lower: term.lower, read: term.drive({ ...orbit, arcs, reflected, transmission }) });
    }
    function sum(method, args) {
      const result = { s: [0, 0, 0], p: [0, 0, 0] };
      for (const { read, lower } of active) {
        const value = read[method](...args);
        for (const pol of ['s', 'p'])
          for (const c of axes) {
            const x = value[pol][c];
            if (x && lower[c])
              result[pol][c] = Math.max(0, add(I(result[pol][c]), mul(I(lower[c]), I(x)))[0]);
          }
      }
      const power =
        orbit.measure &&
        Object.fromEntries(
          ['s', 'p'].map((pol) => [
            pol,
            result[pol].map((x) => (x ? Math.max(0, mul(orbit.measure, I(x))[0]) : 0)),
          ]),
        );
      return { lower: result, active: active.length, ...(power && { powerLower: power }) };
    }
    return {
      point: () => ({ ...sum('point', []), contact: contact?.(orbit).point() }),
      collect: (...args) => ({ ...sum('collect', args), contact: contact?.(orbit).collect(...args) }),
    };
  };
  bind.terms = terms.length;
  return bind;
}

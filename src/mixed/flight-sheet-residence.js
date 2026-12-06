// Maximum collection from a continuous straight first flight, including all
// emitting positions on it and all incoming directions of the finite sheet.
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const dot = (a, b) => a.reduce((sum, x, j) => add(sum, mul(x, b[j])), I(0));
const abs = (r) => [Math.max(0, r[0], -r[1]), Math.max(-r[0], r[1])];
const square = (r) => mul(abs(r), abs(r));
const length = (v) => sqrt(v.reduce((sum, x) => add(sum, square(x)), I(0)));
export function flightSheetResidence({ unit, origin, area, axisU, axisV }, extent, source, sigma, scatter) {
  if (!source) return;
  const { vector, entryPower } = source;
  const norm = length(vector);
  if (!(norm[0] > 0)) return;
  const d = vector.map((v) => div(v, norm));
  // For each outgoing direction u, project the receiver support onto
  // (d - u*(u.d))/|d x u|². The emitting interval has at most this width.
  // The azimuthal RMS encloses the complete remaining elliptic integral.
  const width = [axisU, axisV].reduce((sum, e) => {
    const e2 = dot(e, e);
    const along = Math.min(e2[1], square(dot(e, d))[1]);
    return add(sum, sqrt(mul(I(0.5), add(e2, I(along)))));
  }, I(0))[1];
  const height = dot(
    unit,
    extent.map((r, j) => sub(r, origin[j])),
  );
  if (height[1] <= 0) return { width, heightLength: 0, length: 0, power: [0, 0, 0] };
  // At a common height no footprint of this area subtends more than a
  // centred disk. Integrate its solid angle once over all heights met.
  const normalSpeed = abs(dot(unit, vector));
  const speed = div(normalSpeed, norm)[0];
  let heightLength = Infinity;
  if (speed > 0) {
    const low = I(Math.max(0, height[0])),
      high = I(height[1]),
      r2 = div(area, pi);
    const primitive = (h) => div(r2, add(sqrt(add(square(h), r2)), h));
    heightLength = div(sub(primitive(low), primitive(high)), I(2 * speed))[1];
  }
  const bound = Number.isFinite(heightLength) ? Math.min(width, heightLength) : width;
  if (!(bound >= 0 && Number.isFinite(bound))) return;
  const power = sigma.map((s, i) => {
    if (!entryPower[i] || !scatter[i] || !bound) return 0;
    // In optical travel from first entering the medium, the directional
    // collection fraction f is in [0,1/2] with integral at most bound.
    // Its largest incoming Beer-weighted value fills the earliest segment.
    const path = mul(I(2), I(bound));
    const loss = sub(I(1), beerEnclosure(mul(s, path)[1]));
    const unweighted = mul(I(scatter[i]), I(bound))[1];
    const weighted = div(mul(I(scatter[i]), loss), mul(I(2), s))[1];
    const chance = Number.isFinite(weighted)
      ? Math.min(unweighted, weighted, 0.5)
      : Math.min(unweighted, 0.5);
    return mul(I(entryPower[i]), I(chance))[1];
  });
  return { width, heightLength, length: bound, power };
}

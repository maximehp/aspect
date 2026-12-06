// Each vacant interval of projected world distance is a lower bound on
// flight length in the medium. Coordinates absent from the projection of
// every displaced solid are vacant for the entire family of endpoint lines.
import { interval as I, add, mul, div, sqrt } from '../elementary-interval.js';
const lower = (x, y) => add(I(x), I(y))[0];
const upper = (x, y) => add(I(x), I(y))[1];
export function separatingMediumLength(a, b, gas, displacements, padding = 0) {
  let longest = 0;
  for (let j = 0; j < 3; j++) {
    const lo = Math.max(
      upper(Math.min(a.hi[j], b.hi[j]), padding),
      upper(upper(gas.c[j], -gas.half[j]), padding),
    );
    const hi = Math.min(
      lower(Math.max(a.lo[j], b.lo[j]), -padding),
      lower(lower(gas.c[j], gas.half[j]), -padding),
    );
    if (!(hi > lo)) continue;
    const contained = [0, 1, 2].every(
      (k) =>
        k === j ||
        (Math.min(a.lo[k], b.lo[k]) > upper(upper(gas.c[k], -gas.half[k]), padding) &&
          Math.max(a.hi[k], b.hi[k]) < lower(lower(gas.c[k], gas.half[k]), -padding)),
    );
    if (!contained) continue;
    let start = lo,
      vacant = 0;
    for (const [l, h] of displacements[j]) {
      if (h <= start) continue;
      if (l >= hi) break;
      vacant = lower(vacant, Math.max(0, lower(l, -start)));
      start = Math.max(start, h);
      if (start >= hi) break;
    }
    longest = Math.max(longest, lower(vacant, Math.max(0, lower(hi, -start))));
  }
  return Math.max(0, lower(longest, -padding));
}
export function displacementProjections(media, padding = 0) {
  return [0, 1, 2].map((k) =>
    media
      .map((m) => [lower(lower(m.c[k], -m.half[k]), -padding), upper(upper(m.c[k], m.half[k]), padding)])
      .sort((a, b) => a[0] - b[0]),
  );
}

// A lower polynomial for exp(tau) gives an upper on transmitted light.
// Only the upper is needed for the strongest possible surviving signal.
export function separatedTransmittance(length, extinction) {
  const tau = I(Math.min(64, Math.max(0, mul(I(length), I(extinction))[0])));
  if (!tau[0]) return 1;
  const quadratic = add(I(0.5), div(tau, I(6)));
  const denominator = add(I(1), mul(tau, add(I(1), mul(tau, quadratic))));
  return Math.min(1, div(I(1), denominator)[1]);
}

// Every segment between the two endpoint boxes shares an affine parameter t.
// Certify the inner interval in the gas and subtract the union of all times
// at which even one member of the family could enter a displaced volume.
export function mediumFlightFamily(gas, solids, padding = 0) {
  const box = (m, inset) => ({
    lo: m.c.map((x, k) =>
      inset ? upper(upper(x, -m.half[k]), padding) : lower(lower(x, -m.half[k]), -padding),
    ),
    hi: m.c.map((x, k) =>
      inset ? lower(lower(x, m.half[k]), -padding) : upper(upper(x, m.half[k]), padding),
    ),
  });
  const inside = box(gas, true),
    excluded = solids.map((m) => box(m, false));
  function intersect(range, left, right, outer) {
    // Restrict the common parameter to (1-t)*left + t*right >= 0.
    if (left >= 0 && right >= 0) return true;
    if (left < 0 && right < 0) return false;
    const root = div(I(Math.abs(left)), add(I(Math.abs(left)), I(Math.abs(right))));
    if (!root.every(Number.isFinite)) return outer;
    if (left < 0) range[0] = Math.max(range[0], root[outer ? 0 : 1]);
    else range[1] = Math.min(range[1], root[outer ? 1 : 0]);
    return range[1] > range[0];
  }
  function times(a, b, m, outer) {
    const op = outer ? upper : lower,
      r = [0, 1],
      bot = outer ? 'hi' : 'lo',
      top = outer ? 'lo' : 'hi';
    for (let k = 0; k < 3; k++) {
      if (
        !intersect(r, op(a[bot][k], -m.lo[k]), op(b[bot][k], -m.lo[k]), outer) ||
        !intersect(r, op(m.hi[k], -a[top][k]), op(m.hi[k], -b[top][k]), outer)
      )
        return;
    }
    return r;
  }
  const endpoints = (b) => ({
    lo: b.lo.map((x) => lower(x, -padding)),
    hi: b.hi.map((x) => upper(x, padding)),
  });
  return (from, to) => {
    const a = endpoints(from),
      b = endpoints(to);
    const gasTime = times(a, b, inside, false);
    if (!gasTime) return 0;
    let distance2 = I(0);
    for (let j = 0; j < 3; j++) {
      const gap = I(Math.max(0, lower(a.lo[j], -b.hi[j]), lower(b.lo[j], -a.hi[j])));
      distance2 = add(distance2, mul(gap, gap));
    }
    if (!(distance2[0] > 0)) return 0;
    const cuts = excluded
      .map((m) => times(a, b, m, true))
      .filter(Boolean)
      .sort((a, b) => a[0] - b[0]);
    let [start, end] = gasTime,
      vacant = 0;
    for (const [l, h] of cuts) {
      if (h <= start) continue;
      if (l >= end) break;
      vacant = lower(vacant, Math.max(0, lower(l, -start)));
      start = Math.max(start, h);
      if (start >= end) break;
    }
    vacant = lower(vacant, Math.max(0, lower(end, -start)));
    return Math.max(0, lower(mul(sqrt(distance2), I(Math.max(0, vacant)))[0], -padding));
  };
}

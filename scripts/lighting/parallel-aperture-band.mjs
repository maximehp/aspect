// The lateral position on a parallel blocking sheet is a sum of two
// independent uniform coordinates, one on the lamp and one on the opening.
// Integrate its trapezoidal density on the complement of the opaque bands.
import { dot, sub, cross } from '../../src/mixed/geometry.js';
export function parallelBand(lamp, gate, center, half, axis, travel, events) {
  if (
    !events.length ||
    events.some(({ s, leg }) => leg === 2 || s.le || !s.sides || !['diffuse', 'glossy'].includes(s.m.kind))
  )
    return;
  const first = events[0].s,
    n = gate.n,
    parallel = (v) => cross(v, n).every((x) => x === 0);
  if (
    !parallel(lamp.n) ||
    dot(axis, n) !== 0 ||
    events.some(({ s }) => !parallel(s.n) || dot(sub(s.center, first.center), n) !== 0)
  )
    return;
  const a = dot(sub(first.center, lamp.center), n) / dot(sub(gate.center, lamp.center), n);
  const coeff = [
    sub(lamp.vertices[1], lamp.vertices[0]).map((x) => 0.5 * (1 - a) * x),
    sub(lamp.vertices[3], lamp.vertices[0]).map((x) => 0.5 * (1 - a) * x),
    gate.u.map((x) => a * half[0] * x),
    gate.v.map((x) => a * half[1] * x),
  ];
  const c = lamp.center.map((v, k) => (1 - a) * v + a * center[k]);
  for (const [width, along] of [
    [first.u, first.v],
    [first.v, first.u],
  ]) {
    const scale = coeff
      .map((v) => Math.abs(dot(v, width)))
      .filter((x) => x !== 0)
      .sort((a, b) => b - a);
    if (scale.length !== 2) continue;
    const bands = [],
      centerAt = (t) => c.map((v, k) => v + (1 - a) * t * axis[k]);
    let admitted = true;
    for (const { s, leg, reach } of events) {
      if ((leg === 0 && !(a > 0 && a < 1)) || (leg === 1 && !(a > 1 && a < 1 + reach - 1e-8))) return;
      if (
        s.vertices.length !== 4 ||
        !s.vertices.every((p, i) => {
          const edge = sub(s.vertices[(i + 1) % 4], p);
          return dot(edge, width) === 0 || dot(edge, along) === 0;
        })
      )
        return;
      const ext = s.vertices.map((v) => dot(v, along)),
        h = coeff.reduce((q, v) => q + Math.abs(dot(v, along)), 0);
      if (
        travel.some((t) => {
          const z = dot(centerAt(t), along);
          return z - h <= Math.min(...ext) + 1e-8 || z + h >= Math.max(...ext) - 1e-8;
        })
      ) {
        admitted = false;
        break;
      }
      const edges = s.vertices.map((p) => dot(p, width));
      bands.push([Math.min(...edges), Math.max(...edges)]);
    }
    if (!admitted) continue;
    bands.sort((l, r) => l[0] - r[0]);
    const ends = [];
    for (const [lo, hi] of bands) {
      if (ends.length && lo <= ends.at(-1)) ends[ends.length - 1] = Math.max(ends.at(-1), hi);
      else ends.push(lo, hi);
    }
    const [A, B] = scale,
      W = A + B,
      H = A - B,
      C = 1 / (4 * A * B);
    function integral(lo, hi) {
      lo = Math.max(lo, -W);
      hi = Math.min(hi, W);
      if (lo >= hi) return 0;
      let m = 0;
      if (lo < -H) {
        const z = Math.min(hi, -H);
        m += (z - lo) * (W + (z + lo) / 2) * C;
      }
      const l = Math.max(lo, -H),
        h = Math.min(hi, H);
      if (h > l) m += (h - l) / (2 * A);
      if (hi > H) {
        const z = Math.max(lo, H);
        m += (hi - z) * (W - (hi + z) / 2) * C;
      }
      return m;
    }
    const slope = (1 - a) * dot(axis, width),
      origin = dot(c, width);
    return (t) => {
      const z = origin + slope * t;
      let lo = -W,
        sum = 0;
      for (let j = 0; j < ends.length; j += 2) {
        sum += integral(lo, ends[j] - z);
        lo = ends[j + 1] - z;
      }
      return Math.max(0, Math.min(1, sum + integral(lo, W)));
    };
  }
}

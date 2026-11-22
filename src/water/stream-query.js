import { amountOf, pointAt, speedAt } from './flight.js';
import { roots } from './crossing.js';
import { dot, length, normalise, sub } from './geometry.js';

export function streamRadius(arc, age) {
  const sphere = Math.cbrt(3 * amountOf(arc) / (4 * Math.PI));
  if (arc.dropVolume !== undefined) return sphere;
  const speed = length(speedAt(arc, age));
  // A compact drop bounds the cross-section near a zero-speed turning point.
  return speed ? Math.min(sphere, Math.sqrt(arc.rate / (Math.PI * speed))) : sphere;
}

// Stationary distances to a parabola solve a cubic. Its quadratic derivative
// partitions it into monotone intervals. This query leaves the release intact.
function nearestAge(arc, now, point) {
  const lo = now - arc.last, hi = now - arc.first;
  if (lo === hi) return lo;
  const r = sub(arc.origin, point), v = arc.velocity, g = arc.acceleration;
  const a = .5 * dot(g, g), b = 1.5 * dot(g, v), c = dot(v, v) + dot(r, g), d = dot(r, v);
  const cuts = [lo, ...roots([c, 2 * b, 3 * a]).filter(x => x > lo && x < hi), hi].sort((x, y) => x - y);
  const derivative = t => ((a * t + b) * t + c) * t + d;
  const candidates = [lo, hi];
  for (let i = 1; i < cuts.length; i++) {
    let l = cuts[i - 1], h = cuts[i];
    if (derivative(l) > 0 || derivative(h) < 0) continue;
    for (let j = 0; j < 44; j++) {
      const m = (l + h) / 2;
      if (derivative(m) > 0) h = m; else l = m;
    }
    candidates.push((l + h) / 2);
  }
  let best = lo, distance = Infinity;
  for (const t of candidates) {
    const offset = sub(pointAt(arc, t), point), dd = dot(offset, offset);
    if (dd < distance) { best = t; distance = dd; }
  }
  return best;
}

export function streamAt(arcs, time, point) {
  for (const arc of arcs) {
    const age = nearestAge(arc, time, point), center = pointAt(arc, age), offset = sub(point, center);
    const radius = streamRadius(arc, age);
    if (dot(offset, offset) > radius * radius) continue;
    return { body: null, from: arc.from, velocity: speedAt(arc, age), pressure: 0, radius,
      normal: length(offset) ? normalise(offset) : [0, 1, 0] };
  }
  return null;
}

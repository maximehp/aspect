// One ballistic path P(a), a body translating at V, and time s since the pose
// was supplied. Every face and edge test is C(a) - dot(n,V)*s <= 0,
// with C quadratic. Keep birth time b = start + s - a free until a real
// boundary changes who owns part of the stream.
import { contains, dot, edgePlanes, length, plus, scale, signedDistance, sub } from './geometry.js';

import { surfaceCrossings } from './surface.js';

export const pointAt = (arc, a) => plus(plus(arc.origin, arc.velocity, a), arc.acceleration, .5 * a * a);
export const speedAt = (arc, a) => plus(arc.velocity, arc.acceleration, a);
const evaluate = (p, a) => (p[2] * a + p[1]) * a + p[0];
const minus = (a, b, k = 1) => a.map((x, i) => x - k * b[i]);

export function roots([c, b, a]) {
  if (a === 0) return b === 0 ? [] : [-c / b];
  const d = b * b - 4 * a * c;
  if (d < 0) return [];
  if (d === 0) return [-b / (2 * a)];
  const q = -.5 * (b + (b < 0 ? -1 : 1) * Math.sqrt(d));
  return [q / a, c / q];
}

function pathPlane(arc, plane, velocity) {
  const n = plane.normal;
  return { p: [signedDistance(plane, arc.origin), dot(n, arc.velocity), .5 * dot(n, arc.acceleration)],
    speed: dot(n, velocity) };
}

function movingBoundsOverlap(arc, lo, hi, body, dt) {
  const a = pointAt(arc, lo), b = pointAt(arc, hi);
  for (let i = 0; i < 3; i++) {
    const t = -arc.velocity[i] / arc.acceleration[i];
    const c = t > lo && t < hi ? arc.origin[i] + arc.velocity[i] * t * .5 : a[i];
    const travel = dt * body.velocity[i], eps = body.shape.tolerance + (i === 1 ? body.field?.value.amplitude ?? 0 : 0);
    if (Math.min(a[i], b[i], c) > body.shape.max[i] + Math.max(0, travel) + eps ||
        Math.max(a[i], b[i], c) < body.shape.min[i] + Math.min(0, travel) - eps) return false;
  }
  return true;
}

function faceBranches(arc, body, face, clip, kind, start, end, lo, hi, paths) {
  const dt = end - start, { p, speed } = pathPlane(arc, face, body.velocity);
  const constraints = clip.map(plane => pathPlane(arc, plane, body.velocity));
  const eps = body.shape.tolerance;
  function branch(age, first, last, extra) {
    const towards = p[1] + 2 * p[2] * age - speed;
    if (towards === 0 || (kind === 'surface' && towards >= 0) || (kind === 'edge' && towards <= 0)) return;
    if (body.id === arc.from && length(sub(pointAt(arc, age), arc.origin)) <= eps * 8 && age < 1e-7) return;
    paths.push({ body, face, first, last, normal: towards < 0 ? face.normal : scale(face.normal, -1),
      surface: kind === 'surface', capture: kind === 'surface' || (kind === 'wall' && body.shape.pocket && towards > 0),
      leave: kind === 'edge', ...extra });
  }
  if (speed === 0) {
    for (const a of roots(p)) {
      if (a <= 0 || a < lo || a > hi) continue;
      let from = 0, to = dt;
      for (const c of constraints) {
        const d = evaluate(c.p, a);
        if (c.speed > 0) from = Math.max(from, (d - eps) / c.speed);
        else if (c.speed < 0) to = Math.min(to, (d - eps) / c.speed);
        else if (d > eps) { from = Infinity; break; }
      }
      const first = Math.max(start + from - a, arc.first), last = Math.min(start + to - a, arc.last);
      if (first <= last) branch(a, first, last, { constant: a, ageAt: () => a });
    }
    return;
  }
  const time = scale(p, 1 / speed), birth = minus(time, [0, 1, 0]);
  // Work in local time so short intervals retain precision during long play.
  const boundaries = [time, minus(time, [dt, 0, 0]),
    minus(birth, [arc.first - start, 0, 0]), minus(birth, [arc.last - start, 0, 0]),
    [birth[1], 2 * birth[2], 0], [time[1], 2 * time[2], 0],
    ...constraints.map(c => minus(c.p, time, c.speed))];
  const cuts = [lo, ...boundaries.flatMap(roots).filter(a => a > lo && a < hi), hi].sort((a, b) => a - b);
  // A single droplet has a zero-width birth interval. Its plane intersection
  // is still a root in age and does not occupy an open interval between cuts.
  if (arc.dropVolume !== undefined) {
    for (const age of roots(minus(birth, [arc.first - start, 0, 0]))) {
      const t = evaluate(time, age);
      if (age <= 0 || age < lo || age > hi || t < 0 || t > dt ||
          constraints.some(c => evaluate(c.p, age) - c.speed * t > eps)) continue;
      branch(age, arc.first, arc.last, { constant: age, ageAt: () => age });
    }
    return;
  }
  for (let i = 1; i < cuts.length; i++) {
    const left = cuts[i - 1], right = cuts[i];
    if (!(right > left)) continue;
    const a = (left + right) / 2, t = evaluate(time, a), b = start + t - a;
    if (t < 0 || t > dt || b < arc.first || b > arc.last ||
        constraints.some(c => evaluate(c.p, a) - c.speed * t > eps)) continue;
    const bl = start + evaluate(birth, left), br = start + evaluate(birth, right);
    const first = Math.max(arc.first, Math.min(bl, br)), last = Math.min(arc.last, Math.max(bl, br));
    if (last <= first) continue;
    const ageAt = birthTime => {
      const values = roots(minus(birth, [birthTime - start, 0, 0]));
      // The turning point is already a cut. Exactly one root is on this branch.
      const nearest = values.reduce((best, x) => Math.abs(x - a) < Math.abs(best - a) ? x : best, Infinity);
      return Math.max(left, Math.min(right, nearest));
    };
    branch(a, first, last, { time, ageAt });
  }
}

function branches(arc, bodies, start, end) {
  const lo = Math.max(0, start - arc.last), hi = end - arc.first, paths = [];
  if (hi < lo) return paths;
  for (const body of bodies) {
    const { shape } = body;
    if (!movingBoundsOverlap(arc, lo, hi, body, end - start)) continue;
    for (let i = 0; i < shape.walls.length; i++) {
      const face = shape.walls[i], edges = edgePlanes(face);
      if (arc.slide?.body === body.id && arc.slide.index === i) {
        for (const edge of edges) faceBranches(arc, body, edge, edges, 'edge', start, end, lo, hi, paths);
      } else faceBranches(arc, body, face, edges, 'wall', start, end, lo, hi, paths);
    }
    if (!body.amount || !shape.pocket) continue;
    const field = body.field?.value;
    if (field?.amplitude) {
      const shift = scale(body.velocity, (end - start)/2);
      const localArc = { ...arc, origin: sub(arc.origin, shift) };
      for (const age of surfaceCrossings(field, localArc, lo, hi, Math.max(1e-7, shape.tolerance))) {
        if (!(age > 0)) continue;
        const p = pointAt(localArc, age);
        const base = [p[0], body.level, p[2]];
        base[1] += body.slope[0]*(p[0]-shape.middle[0]) + body.slope[1]*(p[2]-shape.middle[2]);
        if (!contains(shape, base) || body.cache.excluded.some(b => contains(b.shape, p))) continue;
        const first = Math.max(arc.first, start - age), last = Math.min(arc.last, end - age);
        if (last < first) continue;
        paths.push({ body, first, last, normal: field.at(p[0], p[2]).normal, capture: true, surface: true,
          constant: age, ageAt: () => age });
      }
    } else for (const face of body.faces)
      faceBranches(arc, body, face, edgePlanes(face), 'surface', start, end, lo, hi, paths);
  }
  return paths;
}

function orderCuts(a, b, start) {
  const from = Math.max(a.first, b.first), to = Math.min(a.last, b.last);
  if (to <= from || (!a.time && !b.time)) return [];
  // Equal birth and equal age means the same crossing time on both faces.
  const ages = !a.time ? [a.constant] : !b.time ? [b.constant] : roots(minus(a.time, b.time));
  return ages.map(age => start + evaluate(a.time ?? b.time, age) - age)
    .filter(birth => birth > from && birth < to);
}

export function contacts(arc, bodies, start, end) {
  const paths = branches(arc, bodies, start, end);
  if (!paths.length) return [{ first: arc.first, last: arc.last }];
  function firstHit(birth) {
    let best = null, age = Infinity;
    for (const p of paths) {
      if (birth < p.first || birth > p.last) continue;
      const a = p.ageAt(birth);
      if (a < age || (a === age && p.capture)) { age = a; best = p; }
    }
    return best;
  }
  if (arc.dropVolume !== undefined) return [{ first: arc.first, last: arc.last, path: firstHit(arc.first) }];
  const cuts = [arc.first, arc.last];
  paths.forEach((p, i) => {
    cuts.push(p.first, p.last);
    for (let j = 0; j < i; j++) cuts.push(...orderCuts(p, paths[j], start));
  });
  cuts.sort((a, b) => a - b);
  const parts = [];
  for (let i = 1; i < cuts.length; i++) {
    if (cuts[i] <= cuts[i - 1]) continue;
    const path = firstHit((cuts[i] + cuts[i - 1]) / 2);
    if (parts.length && parts.at(-1).path === path) parts.at(-1).last = cuts[i];
    else parts.push({ first: cuts[i - 1], last: cuts[i], path });
  }
  return parts;
}

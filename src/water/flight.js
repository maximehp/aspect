// Each interval owns a volume rate on a shared trajectory. A detached drop
// with one launch instant instead owns its volume at that instant.
import { contacts, pointAt, roots, speedAt } from './crossing.js';
import { dot, edgePlanes, length, normalise, plus, scale, signedDistance, sub } from './geometry.js';

export { pointAt, speedAt };
export const amountOf = arc => arc.dropVolume ?? (arc.last - arc.first) * arc.rate;

const sameVector = (a, b) => a.every((x, i) => x === b[i]);
export function retain(arcs, next) {
  const previous = arcs.at(-1);
  if (previous && previous.dropVolume === undefined && next.dropVolume === undefined &&
      previous.last === next.first && previous.rate === next.rate && previous.from === next.from &&
      previous.slide?.face === next.slide?.face && sameVector(previous.origin, next.origin) &&
      sameVector(previous.velocity, next.velocity) && sameVector(previous.acceleration, next.acceleration)) {
    arcs[arcs.length - 1] = { ...previous, last: next.last };
  } else arcs.push(next);
}

function splitAmount(arc, fraction) {
  return arc.dropVolume !== undefined ? { ...arc, dropVolume: arc.dropVolume * fraction }
    : { ...arc, rate: arc.rate * fraction };
}

function redirect(hit, base, gravity) {
  if (hit.leave) return [base];
  const velocity = hit.body.velocityAt(hit.point), relative = sub(hit.velocity, velocity);
  const normalSpeed = dot(relative, hit.normal), tangent = plus(relative, hit.normal, -normalSpeed);
  if (dot(gravity, hit.normal) > 0) return [{ ...base, velocity: plus(velocity, tangent) }];
  const slide = { body: hit.body.id, face: hit.face, index: hit.body.shape.walls.indexOf(hit.face) };
  const acceleration = plus(gravity, hit.normal, -dot(gravity, hit.normal));
  const out = { ...base, velocity: plus(velocity, tangent), acceleration, slide };
  if (length(tangent) > .05 * Math.abs(normalSpeed) || length(acceleration) > .05 * length(gravity)) return [out];
  const axis = normalise(sub(hit.face.points[1], hit.face.points[0]));
  return [-1, 1].map(sign => ({ ...splitAmount(out, .5),
    velocity: plus(out.velocity, axis, sign * Math.abs(normalSpeed) * .5) }));
}

// Only normal impact energy beyond the cost of lifting a capillary-scale
// crown can send some of the arriving water away again. Both jets draw
// from that same arrival, and their reaction uses their actual momentum.
function impactSpray(hit, base, gravity) {
  const velocity = hit.body.velocityAt(hit.point), relative = sub(hit.velocity, velocity);
  const vertical = -relative[1], g = -gravity[1];
  if (vertical <= 0 || (!hit.surface && hit.point[1] < hit.body.level - hit.body.shape.tolerance)) return [];
  const diameter = base.dropVolume !== undefined ? Math.cbrt(6 * base.dropVolume / Math.PI)
    : 2 * Math.sqrt(base.rate / (Math.PI * Math.max(.01, length(relative))));
  const head = vertical * vertical / (2 * g), cost = diameter + .072 / (hit.body.density * g * Math.max(diameter, 1e-12));
  if (head <= cost) return [];
  const fraction = .12 * (1 - cost / head);
  const horizontal = [relative[0], 0, relative[2]];
  const side = length(horizontal) ? normalise([-horizontal[2], 0, horizontal[0]]) : [1, 0, 0];
  return [-1, 1].map(sign => ({ ...splitAmount(base, fraction / 2),
    velocity: plus(plus(plus(velocity, horizontal, .45), [0, vertical * .32, 0]), side, sign * vertical * .27) }));
}

function detached(arc, first, last, now, gravity, resolution, out) {
  const from = now - last, to = now - first;
  // The maximum speed on an interval of affine velocities is at an endpoint.
  const distanceBound = (to - from) * Math.max(length(speedAt(arc, from)), length(speedAt(arc, to)));
  const count = Math.max(1, Math.ceil(distanceBound / resolution));
  const share = amountOf({ ...arc, first, last }) / count;
  for (let i = 0; i < count; i++) {
    const age = from + (i + .5) * (to - from) / count;
    out.push({ first: now, last: now, dropVolume: share, rate: 0, from: arc.from,
      origin: pointAt(arc, age), velocity: speedAt(arc, age), acceleration: gravity });
  }
}

// A moved support must not leave a parcel sliding along a plane in midair.
// Preserve the part still on a coplanar replacement and rebase just the rest.
export function reconcileSlides(arcs, bodies, now, gravity, resolution) {
  const out = [];
  for (const arc of arcs) {
    if (!arc.slide) { out.push(arc); continue; }
    const body = bodies.get(arc.slide.body), face = body.shape.walls[arc.slide.index];
    if (face === arc.slide.face) { out.push(arc); continue; }
    const eps = body.shape.tolerance, old = arc.slide.face;
    if (length(sub(face.normal, old.normal)) > 1e-10 || Math.abs(signedDistance(face, old.points[0])) > eps) {
      detached(arc, arc.first, arc.last, now, gravity, resolution, out);
      continue;
    }
    const edges = edgePlanes(face), cuts = [arc.first, arc.last];
    for (const plane of edges) {
      const ages = roots([signedDistance(plane, arc.origin), dot(plane.normal, arc.velocity), .5 * dot(plane.normal, arc.acceleration)]);
      cuts.push(...ages.map(a => now - a).filter(t => t > arc.first && t < arc.last));
    }
    cuts.sort((a, b) => a - b);
    for (let i = 1; i < cuts.length; i++) {
      const first = cuts[i - 1], last = cuts[i], p = pointAt(arc, now - (first + last) / 2);
      if (last === first && arc.dropVolume === undefined) continue;
      if (edges.every(edge => signedDistance(edge, p) <= eps))
        out.push({ ...arc, first, last, slide: { ...arc.slide, face } });
      else detached(arc, first, last, now, gravity, resolution, out);
    }
  }
  return out;
}

export function transport(arcs, bodies, start, end, gravity, resolution, onContact) {
  const pending = arcs.slice(), remaining = [];
  for (let i = 0; i < pending.length; i++) {
    const arc = pending[i];
    for (const { first, last, path } of contacts(arc, bodies, start, end)) {
      if (!path) { retain(remaining, { ...arc, first, last }); continue; }
      const a = path.ageAt(first), b = path.ageAt(last);
      const travel = Math.abs(b - a) * Math.max(length(speedAt(arc, a)), length(speedAt(arc, b)));
      // Capture and static-plane redirects usually need one entire interval.
      // Translating planes can give successive releases different impact
      // points. Bound the length represented by one new launch position.
      const count = Math.max(1, Math.ceil(travel / resolution));
      for (let j = 0; j < count; j++) {
        const lo = first + (last - first) * j / count, hi = j === count - 1 ? last : first + (last - first) * (j + 1) / count;
        const age = path.ageAt((lo + hi) / 2);
        const hit = { ...path, point: pointAt(arc, age), velocity: speedAt(arc, age) };
        const volume = amountOf({ ...arc, first: lo, last: hi });
        const t0 = Math.max(start, Math.min(end, lo + path.ageAt(lo))), t1 = Math.max(start, Math.min(end, hi + path.ageAt(hi)));
        const base = { origin: hit.point, velocity: hit.velocity, acceleration: gravity, from: hit.body.id,
          first: Math.min(t0, t1), last: Math.max(t0, t1), rate: 0 };
        if (base.first === base.last) base.dropVolume = volume; else base.rate = volume / (base.last - base.first);
        const outgoing = hit.capture ? impactSpray(hit, base, gravity) : redirect(hit, base, gravity);
        if (!hit.leave) onContact(hit, volume, outgoing);
        pending.push(...outgoing);
      }
    }
  }
  return remaining;
}

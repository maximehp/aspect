// Direct exterior input across a separating vacuum plane. The nearest
// terminal supplies one time pulse. Intersect it with the complement
// of all shutter intervals before taking a duration or an RGB moment.
import { exact, subQ } from '../authored-scalar.js';
import { interval as I, add, mul, div, sqrt } from '../elementary-interval.js';
import { exactBoxGeometry } from '../rounded-box.js';
import { shutterAngularShadow } from './shutter-angular-shadow.js';
import { shutterProjection } from './cumulative-projection.js';
import { compare } from '../quadratic-real.js';
import { roundedLineTime, root, start, end, earlier, later, bracket } from './rounded-line-time.js';
import { obstacleBoxes } from './clear-air-volume.js';
import { shutterFamily } from './shutter-family.js';
const axes = [0, 1, 2],
  zero = [0, 0, 0];
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const hull = (a, b) => a.map(([l, h], j) => [Math.min(l, b[j][0]), Math.max(h, b[j][1])]);
const vector = (v) => Array.isArray(v) && v.length === 3 && v.every(Number.isFinite);
function possible(box, p, d) {
  let lo = 0,
    hi = Infinity;
  for (const j of axes) {
    const s = sub(box[j], I(p[j]));
    if (!d[j].n) {
      if (s[0] > 0 || s[1] < 0) return false;
      continue;
    }
    const v = I(d[j]);
    if (v[0] <= 0 && v[1] >= 0) continue;
    const t = v[0] > 0 ? div(s, v) : div([-s[1], -s[0]], [-v[1], -v[0]]);
    if (t.some(Number.isNaN)) continue;
    lo = Math.max(lo, t[0]);
    hi = Math.min(hi, t[1]);
  }
  return lo <= hi;
}
function contains(span, t) {
  if (t < span.low[0] || t > span.high[1]) return false;
  if (t >= span.low[1] && t <= span.high[0]) return true;
  const q = root(exact(t));
  return compare(span.a, q) <= 0 && compare(q, span.b) <= 0;
}
const interval = ([a, b]) => ({ a, b, low: bracket(a), high: bracket(b) });
function duration(a, b) {
  if (compare(a, b) >= 0) return I(0);
  const width = sub(bracket(b), bracket(a));
  return [Math.max(0, width[0]), Math.min(1, width[1])];
}
function combine(blocks, active, front, back) {
  const union = [];
  for (const [a, b] of blocks.sort((x, y) => compare(x[0], y[0]))) {
    const last = union.at(-1);
    if (last && compare(a, last[1]) <= 0) last[1] = later(b, last[1]);
    else union.push([a, b]);
  }
  const pulse = active && interval(active.map(root));
  let foreground = I(0),
    background = I(0),
    left = start;
  function clear(right) {
    if (compare(left, right) >= 0) return;
    if (!pulse) {
      background = add(background, duration(left, right));
      return;
    }
    foreground = add(foreground, duration(later(left, pulse.a), earlier(right, pulse.b)));
    background = add(
      background,
      add(duration(left, earlier(right, pulse.a)), duration(later(left, pulse.b), right)),
    );
  }
  for (const [a, b] of union) {
    clear(a);
    left = b;
  }
  clear(end);
  const blocked = union.map(interval);
  return {
    intervals: blocked.length,
    mean: axes.map((j) => {
      const m = add(mul(foreground, I(front[j])), mul(background, I(back[j])));
      return [Math.max(0, m[0]), Math.min(Math.max(front[j], back[j]), m[1])];
    }),
    at(t) {
      if (!Number.isFinite(t) || t < 0 || t > 1) return;
      if (blocked.some((s) => contains(s, t))) return [...zero];
      return [...(pulse && contains(pulse, t) ? front : back)];
    },
  };
}

function projectedSource(rows, axis, sign, terminals, source) {
  const far = sign * terminals.get(source.id)[axis][sign > 0 ? 1 : 0];
  for (const [id, box] of terminals)
    if (id !== source.id && sign * box[axis][sign > 0 ? 0 : 1] <= far) return;
  const profiles = rows.map(({ shape, to }) => {
    const g = exactBoxGeometry(shape),
      end = exactBoxGeometry({ ...shape, center: to });
    const law = shutterAngularShadow(shape, axis, -sign);
    return law && { law, velocity: end.center.map((x, j) => I(subQ(x, g.center[j]))) };
  });
  if (!profiles[0] || profiles.some((x) => x?.law.j !== profiles[0].law.j)) return;
  const { j, t } = profiles[0].law;
  const corners = source.corners(exact(0));
  const base = [0, 2, 3, 1].map((i) => corners[i].map(I));
  const dot = (a, b) => a.map((x, j) => mul(x, b[j])).reduce(add);
  return (p, n, time) => {
    const normal = n.map(I),
      length = sqrt(dot(normal, normal));
    if (!(length[0] > 0)) return;
    const rays = base.map((v) => v.map((x, j) => sub(add(x, mul(I(time), source.velocity[j])), I(p[j]))));
    const side = dot(source.normal, rays[0]);
    if (side[0] > 0) return zero.map(() => I(0));
    if (!(side[1] < 0)) return;
    const shadows = profiles.map(({ law, velocity }) =>
      law.project(p.map((x, j) => sub(I(x), mul(I(time), velocity[j])))),
    );
    if (shadows.some((x) => !x)) return;
    const mass = shutterProjection(
      rays,
      normal.map((x) => div(x, length)),
      axis,
      sign,
      j,
      t,
      shadows,
    );
    if (!mass || !mass.every(Number.isFinite) || mass[0] > mass[1]) return;
    return source.rgb.map((x) =>
      x && mass[1] ? [Math.max(0, mul(I(x), mass)[0]), mul(I(x), mass)[1]] : I(0),
    );
  };
}

export function shutterTime(room, terminals, edits, source, read, instant) {
  const { corners } = source;
  if (!Array.isArray(edits)) return;
  const shapes = room.roundedBoxes ?? [],
    changed = new Map();
  for (const edit of edits) {
    const i = edit?.index;
    if (!Number.isInteger(i) || !shapes[i] || changed.has(i) || !vector(edit.to)) return;
    changed.set(i, [...edit.to]);
  }
  const boxes = obstacleBoxes(room);
  if (!boxes) return;
  const offset = room.rectangles.length + (room.solids?.length ?? 0);
  const fixed = boxes.slice(0, offset).filter((_, i) => !terminals.has(i));
  for (const m of room.media ?? []) fixed.push(m.center.map((x, j) => add(I(x), [-m.half[j], m.half[j]])));
  const owners = shapes.map((shape, i) => {
    const to = changed.get(i) ?? shape.center;
    let box = boxes[offset + i];
    if (changed.has(i)) {
      const moved = obstacleBoxes({ rectangles: [], solids: [], roundedBoxes: [{ ...shape, center: to }] });
      if (!moved) return;
      box = hull(box, moved[0]);
    }
    return {
      shape,
      i,
      to,
      box,
      opaque: !shape.emission && (shape.material?.kind ?? 'diffuse') === 'diffuse',
    };
  });
  if (owners.some((x) => !x)) return;
  // Find the widest family separated from every remaining object.
  // All terminal depths must follow every shutter on this side.
  let best;
  for (const axis of axes)
    for (const sign of [-1, 1]) {
      const low = (b) => sign * b[axis][sign < 0 ? 1 : 0],
        high = (b) => sign * b[axis][sign < 0 ? 0 : 1];
      const far = Math.min(...[...terminals.values()].map(low));
      const ordered = owners.slice().sort((a, b) => low(b.box) - low(a.box));
      let depth = -Infinity;
      for (let k = 0; k < ordered.length; k++) {
        const o = ordered[k];
        depth = Math.max(depth, high(o.box));
        if (!o.opaque || depth >= far) break;
        const rest = ordered.slice(k + 1);
        if (rest.some((x) => changed.has(x.i))) continue;
        const left = Math.max(...fixed.map(high), ...rest.map((x) => high(x.box)));
        const right = low(o.box),
          cut = left / 2 + right / 2;
        if (left < cut && cut < right && (!best || k + 1 > best.rows.length))
          best = { axis, sign, plane: sign * cut, rows: ordered.slice(0, k + 1) };
      }
    }
  if (!best) return;
  const { axis, sign, plane, rows } = best;
  const shutters = rows.map(({ shape, to, box }) => ({ box, time: roundedLineTime(shape, to) }));
  const family = shutterFamily(rows);
  let projected;
  const domain = (points, t) =>
    Array.isArray(points) &&
    points.length &&
    points.every((p) => vector(p) && sign * (p[axis] - plane) <= 0) &&
    Number.isFinite(t) &&
    t >= 0 &&
    t <= 1;
  const valid = (p, d) => vector(p) && vector(d) && p[axis] === plane && sign * d[axis] > 0;
  return {
    axis,
    sign,
    plane,
    owners: rows.map((x) => x.i),
    families: family.sizes,
    // Incident irradiance from the moving terminal alone on the cut.
    projected(p, n, t) {
      if (!vector(p) || p[axis] !== plane || !vector(n) || !Number.isFinite(t) || t < 0 || t > 1) return;
      if (projected === undefined) projected = projectedSource(rows, axis, sign, terminals, source) ?? null;
      return projected?.(p, n, t);
    },
    // Shutter support only. Interior materials, other terminals and
    // onward light can independently affect a physical observation.
    sourceSupport(points, t, stats) {
      if (!domain(points, t)) return;
      const time = exact(t);
      return family.support(
        points.map((p) => p.map(exact)),
        corners(time),
        time,
        stats,
      );
    },
    prepareSupport(points, t, stats) {
      if (!domain(points, t)) return;
      const time = exact(t),
        certificate = { planes: [] };
      const state = family.support(
        points.map((p) => p.map(exact)),
        corners(time),
        time,
        stats,
        certificate,
      );
      const proof = family.reuse(state, certificate, corners);
      return {
        state,
        terms: proof?.terms ?? 0,
        at(vertices, l, h = l) {
          if (!domain(vertices, l) || !Number.isFinite(h) || h < l || h > 1) return;
          return proof?.covers(vertices, l, h) ? state : 'unresolved';
        },
      };
    },
    direct(p, d, t, stats) {
      if (!valid(p, d) || !Number.isFinite(t) || t < 0 || t > 1) return;
      return family.blocked(p, d, t, stats) ? [...zero] : instant(p, d, t);
    },
    ray(p, d) {
      if (!valid(p, d)) return;
      return read(p, d, (pulse, front, back, point, direction) => {
        const blocks = [];
        for (const s of shutters)
          if (possible(s.box, point, direction)) {
            const span = s.time(point, direction);
            if (span) blocks.push(span);
          }
        return combine(blocks, pulse, front, back);
      });
    },
  };
}

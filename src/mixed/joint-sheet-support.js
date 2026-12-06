import { distributedMoments } from './distributed-landing.js';
import { parallelLanding } from './spatial-landing.js';
// A certificate on both ends of a flight. For each obstacle retain
// the union of the open half spaces outside its enclosing faces.
// A chord needs one common half space per obstacle. Different obstacles
// can use different axes. Missing certificates make no darkness claim.
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
import { inserted } from './opening-collisions.js';

const axes = [0, 1, 2];
const inside = (a, b) => a.every(([l, h], j) => l >= b[j][0] && h <= b[j][1]);
const intersect = (a, b) => a.map(([l, h], j) => [Math.max(l, b[j][0]), Math.min(h, b[j][1])]);
function maximal(boxes, box) {
  for (let i = boxes.length - 1; i >= 0; i--) {
    if (inside(box, boxes[i])) return;
    if (inside(boxes[i], box)) boxes.splice(i, 1);
  }
  boxes.push(box);
}
export function jointSheetSupport(g, donor, target) {
  const { a, b, sign, donorSign } = g;
  if (a !== b) {
    const clip = (box, j, s, p) =>
      box.map((r, k) => (k !== j ? r : s > 0 ? [Math.max(r[0], p[1]), r[1]] : [r[0], Math.min(r[1], p[0])]));
    donor = clip(donor, b, sign, g.targetBox[b]);
    target = clip(target, a, donorSign, g.plane);
    if (donor[b][0] >= donor[b][1] || target[a][0] >= target[a][1])
      return { trials: 0, volumes: 0, rows: [], open: [] };
  }
  const hull = donor.map(([l, h], j) => [Math.min(l, target[j][0]), Math.max(h, target[j][1])]);
  const faces = (box, p, axis) =>
    box.every(([l, h], j) =>
      j === axis ? l <= p[j][0] && h >= p[j][1] : Math.max(l, p[j][0]) < Math.min(h, p[j][1]),
    );
  const valid = (box) => box.every(([l, h]) => l < h) && faces(box, donor, a) && faces(box, target, b);
  let volumes = [hull],
    trials = 0;
  for (const o of g.blocks) {
    const next = [];
    for (const box of volumes) {
      if (box.some(([l, h], j) => h < o[j][0] || l > o[j][1])) {
        maximal(next, box);
        continue;
      }
      for (const j of axes)
        for (const e of [0, 1]) {
          trials++;
          const cut = box.map((r) => r.slice());
          cut[j][e] = add(I(o[j][1 - e]), I(0))[1 - e];
          if (cut[j][0] < cut[j][1] && valid(cut)) maximal(next, cut);
        }
    }
    volumes = next;
  }
  const open = volumes.map((box) => ({ source: intersect(box, donor), target: intersect(box, target) }));
  let signed;
  return {
    trials,
    volumes: volumes.length,
    open,
    get rows() {
      return (signed ??= signedUnion(volumes, valid, donor, target));
    },
  };
}
function signedUnion(volumes, valid, donor, target) {
  // Signed union. Intersections sharing the same six limits cancel
  // before any physical moment is evaluated.
  const union = new Map();
  function retain(box, sign) {
    const key = box.join(',');
    const weight = (union.get(key)?.weight ?? 0) + sign;
    if (!Number.isSafeInteger(weight)) throw new RangeError('Visibility multiplicity');
    if (weight) union.set(key, { box, weight });
    else union.delete(key);
  }
  for (const v of volumes) {
    for (const { box, weight } of [...union.values()]) {
      const overlap = intersect(box, v);
      if (valid(overlap)) retain(overlap, -weight);
    }
    retain(v, 1);
  }
  const rows = [...union.values()].map(({ box, weight }) => ({
    source: intersect(box, donor),
    target: intersect(box, target),
    weight,
  }));
  return rows;
}

// Positive transport on the union above. Each term keeps its last landing
// density (a plane height), and the conditional mean squared distance of
// every preceding flight. Inclusion/exclusion signs must survive the next
// aperture, including its cosine, before applying convexity to the union.
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const square = (x) => mul(x, x);
const zero = I(0),
  one = I(1);
function coordinate(range, heights) {
  const mid = mul(I(0.5), add(I(range[0]), I(range[1])));
  const width = sub(I(range[1]), I(range[0]));
  const second = div(square(width), I(12)),
    fourth = div(square(square(width)), I(80));
  // At most two plane heights multiply at a landing. Integrate about
  // the interval centre to keep very thin surviving apertures usable.
  let a = one,
    b = zero,
    c = zero;
  for (const h of heights) {
    const u = mul(I(h.sign), sub(mid, h.plane)),
      v = I(h.sign);
    c = mul(b, v);
    b = add(mul(a, v), mul(b, u));
    a = mul(a, u);
  }
  const mass = add(a, mul(c, second));
  if (mass[0] <= 0) return;
  const shift = div(mul(b, second), mass);
  return {
    mass: mul(width, mass),
    mean: add(mid, shift),
    variance: sub(div(add(mul(a, second), mul(c, fourth)), mass), square(shift)),
  };
}
function lastMoment(v, mean, norm) {
  let m = add(v[v.length - 4], mul(v[0], norm));
  for (const j of axes) m = sub(m, mul(I(2), mul(mean[j], v[v.length - 3 + j])));
  return m;
}
function landingMoments(box, g, factors) {
  let mass = one,
    spread = zero;
  const mean = box.slice();
  // On parallel sheets the projection height is constant over the
  // entire donor. Both incident and outgoing cosines still contribute.
  for (const h of factors) if (h.axis === g.a) mass = mul(mass, mul(I(h.sign), sub(box[g.a], h.plane)));
  for (const j of g.uv) {
    const m = coordinate(
      box[j],
      factors.filter((h) => h.axis === j),
    );
    // Never discard just a negative overlap if arithmetic loses its mass.
    if (!m) return false;
    mass = mul(mass, m.mass);
    mean[j] = m.mean;
    spread = add(spread, m.variance);
  }
  const norm = mean.reduce((v, x) => add(v, square(x)), spread);
  return { mass, mean, norm };
}
// Keep one generation of stationary intersections. A changed first
// footprint is shared within this preparation only. Neither cache
// contains source intensities, material response or earlier distances.
const previousLanding = new WeakMap();
function advance(row, window, g, color, groups, cache, parts) {
  const box = intersect(row.box, window.source);
  if (g.uv.some((j) => box[j][0] >= box[j][1])) return true;
  const height = { axis: g.b, sign: g.sign, plane: g.targetBox[g.b] };
  const factors = [row.height, height].filter(Boolean);
  let moments;
  if (row.exposure) {
    // Only the single positive support product uses this operation.
    // Dropping an unresolved signed subtraction would be unsafe.
    if (window.weight !== 1 || !cache?.cuts) return false;
    const t = performance.now(),
      stats = cache.work.distributed;
    stats.trials++;
    moments = distributedMoments(row.exposure, box, g, cache.cuts, stats);
    stats.ms += performance.now() - t;
    if (!moments) return true;
  } else if (cache) {
    const address = JSON.stringify([g.a, box, factors]);
    moments = cache.current.get(address);
    if (moments) cache.work.sharedMoments++;
    else {
      const prior = row.height && previousLanding.get(window.source);
      if (prior?.address === address) {
        moments = prior.moments;
        cache.work.retainedMoments++;
      } else {
        moments = landingMoments(box, g, factors);
        cache.work.newMoments++;
      }
      if (row.height) previousLanding.set(window.source, { address, moments });
      cache.current.set(address, moments);
    }
  } else moments = landingMoments(box, g, factors);
  if (!moments) return false;
  const { mean, norm } = moments;
  const mass = mul(I(window.weight), moments.mass);
  const key = window.target.join(',');
  if (!groups.has(key))
    groups.set(key, {
      box: window.target,
      height: { axis: g.a, sign: g.donorSign, plane: g.plane },
      channels: axes.map(() => []),
    });
  const group = groups.get(key),
    channels = group.channels;
  const part = parts && { mean, norm, power: [] };
  if (part) parts.push(part);
  if (cache?.air && !row.height) {
    const address = g.a + ':' + box.join(',');
    let raw = moments.air ?? cache.air.get(address);
    if (!raw) {
      const mean = box.slice();
      let area = one,
        spread = zero;
      for (const j of g.uv) {
        const r = box[j],
          width = sub(I(r[1]), I(r[0]));
        area = mul(area, width);
        mean[j] = mul(I(0.5), add(I(r[0]), I(r[1])));
        spread = add(spread, div(square(width), I(12)));
      }
      raw = { area, vector: [one, mean.reduce((s, v) => add(s, square(v)), spread), ...mean] };
      cache.air.set(address, raw);
      cache.work.airBoxes = (cache.work.airBoxes ?? 0) + 1;
    }
    group.air ??= axes.map(() => [zero, zero, zero, zero, zero]);
    for (const c of axes) {
      const w = mul(raw.area, row.channels[c][0]);
      group.air[c] = group.air[c].map((x, j) => add(x, mul(w, raw.vector[j])));
    }
  }
  for (const c of axes) {
    const prior = row.channels[c],
      m = prior[0];
    const earlier = row.height ? [...prior.slice(1, -4), lastMoment(prior, mean, norm)] : [];
    const next = [m, ...earlier, mul(m, norm), ...mean.map((x) => mul(m, x))];
    const gain = div(mul(mass, I(color[c])), pi);
    if (part) part.power.push(mul(gain, m));
    for (const [i, x] of next.entries()) {
      const v = mul(gain, x);
      channels[c][i] = channels[c][i] ? add(channels[c][i], v) : v;
    }
  }
  return true;
}
const contains = (p, q, j) => p.every(([l, h], k) => k === j || (l >= q[k][0] && h < q[k][1]));
const disjoint = (p, q, j) => p.some(([l, h], k) => k !== j && (h < q[k][0] || l >= q[k][1]));
const dark = () => [0, 0, 0];
// Unit lower rectangles are disjoint physical illumination domains.
// Retain a single lamp tag throughout a chain of straight diffuse flights.
export function jointSheetDrive(lower) {
  return {
    lower,
    rows: lower.map(({ box, unit }) => ({ box, channels: unit.map((x) => [I(x)]) })),
    order: 0,
  };
}
export function jointSheetFlight(input, g, support, color, sigma, cache) {
  if (!input) return;
  const groups = new Map(),
    order = input.order + 1;
  let products = 0;
  const single = support.rows.length === 1 && support.rows[0].weight === 1;
  const parts = cache && order === 1 && g.a === g.b && single ? [] : undefined;
  for (const window of support.rows)
    for (const row of input.rows) {
      products++;
      if (!advance(row, window, g, color, groups, cache, parts)) return;
    }
  function lower(cell, work) {
    const H = g.height(cell);
    if (H[0] <= 0) return dark();
    const sum = axes.map(() => Array(order + 4).fill(zero));
    for (const { box, channels } of groups.values()) {
      if (work) work.tests = (work.tests ?? 0) + 1;
      if (disjoint(cell, box, g.b)) continue;
      // At a crossing an interval cannot select only some signed terms.
      if (!contains(cell, box, g.b)) return dark();
      if (work) work.active = (work.active ?? 0) + 1;
      for (const c of axes)
        for (let i = 0; i < sum[c].length; i++) sum[c][i] = add(sum[c][i], channels[c][i]);
    }
    return sum.map((v, c) => {
      const mass = v[0];
      if (mass[0] <= 0) return 0;
      let last = v[order];
      for (const j of axes)
        last = add(last, mul(cell[j], sub(mul(cell[j], mass), mul(I(2), v[order + 1 + j]))));
      let distance = zero,
        den = one;
      for (const moment of [...v.slice(1, order), last]) {
        const m = div(moment, mass)[1];
        if (!(m > 0)) return 0;
        distance = add(distance, sqrt(I(m)));
        den = mul(den, square(I(m)));
      }
      if (den[0] <= 0) return 0;
      const beer = beerEnclosure(mul(distance, sigma[c])[1]);
      return Math.max(0, div(mul(mul(H, mass), beer), den)[0]);
    });
  }
  const rows = [...groups.values()];
  const parallel = parts?.length > 1 ? parallelLanding(parts, rows[0].box, rows[0].height, sigma) : undefined;
  return { rows, order, products, groups: groups.size, lower, parallel };
}

// Only the physical sides and their enclosing obstacles enter the support.
// The geometry object survives verified exterior edits. Include the inner
// extents because two exact authored limits may share an outer enclosure.
const supports = new WeakMap();
export function sharedSheetSupport(g, donor, target, work) {
  const inner = (d) => d.qbox.map(([l, h], j) => (j === d.axis ? d.box[j] : [I(l)[1], I(h)[0]]));
  const a = inner(donor),
    b = inner(target),
    key = JSON.stringify([a, b]);
  const old = supports.get(g);
  if (old?.key === key) {
    if (work) work.retainedSupports++;
    return old.support;
  }
  const support = jointSheetSupport(g, a, b);
  if (work) {
    work.newSupports++;
    work.halfSpaceTrials += support.trials;
  }
  supports.set(g, { key, support });
  return support;
}

// When a positive witness has just one receiving window, its earlier
// flight moments are constant. Prepare them and the tangent of the last
// Beer factor in squared distance. Only a quadratic and one division per
// channel still depend on the observer inside the window.
export function singleWindowLower(field, g, sigma, collisions = []) {
  if (field.rows.length !== 1) return;
  const { box, channels } = field.rows[0];
  const laws = channels.map((v, c) => {
    const m = v[0];
    if (!(m[0] > 0)) return;
    let gain = m,
      earlier = zero;
    let extra = 0,
      leg = 0;
    for (const moment of v.slice(1, -4)) {
      const t = I(div(moment, m)[1]);
      if (!(t[0] > 0)) return;
      extra = inserted(extra, collisions[leg++]?.[c], t);
      gain = div(gain, square(t));
      earlier = add(earlier, sqrt(t));
    }
    const norm = div(v.at(-4), m);
    const linear = v.slice(-3).map((x) => div(mul(I(-2), x), m));
    // A convex quadratic reaches its maximum on a box at a vertex.
    const term = (x, j) => mul(x, add(x, linear[j]));
    const far = box.reduce((s, r, j) => add(s, I(Math.max(...r.map((x) => term(I(x), j)[1])))), norm);
    if (!(far[1] > 0)) return;
    const t = I(far[1]),
      d = sqrt(t);
    const beer = beerEnclosure(mul(sigma[c], add(earlier, d))[1]);
    const scale = mul(gain, beer);
    const slope = mul(scale, div(sigma[c], mul(I(2), d)));
    return { norm, linear, base: add(scale, mul(t, slope)), slope, extra, last: collisions[leg]?.[c] };
  });
  return (cell, work, scattered) => {
    if (work) work.tests = (work.tests ?? 0) + 1;
    if (!contains(cell, box, g.b)) return dark();
    const h = g.height(cell);
    if (h[0] <= 0) return dark();
    if (work) work.active = (work.active ?? 0) + 1;
    return laws.map((law, c) => {
      if (!law) return 0;
      const t = I(cell.reduce((s, x, j) => add(s, mul(x, add(x, law.linear[j]))), law.norm)[1]);
      if (!(t[0] > 0)) return 0;
      const value = mul(h, sub(law.base, mul(t, law.slope)));
      const straight = Math.max(0, div(value, square(t))[0]);
      if (scattered && straight) {
        const last = inserted(0, law.last, t);
        const gains = [law.extra, last, Math.max(0, mul(I(law.extra), I(last))[0])];
        for (const [j, gain] of gains.entries()) {
          if (gain) scattered[j][c] = Math.max(0, mul(I(straight), I(gain))[0]);
        }
      }
      return straight;
    });
  };
}

// The same illuminated first landing drives the interior of a clear
// cone. Its incident radiance has no second projection height until
// the first volume encounter. Keep this measure separate.
export function coneMoments(drive, g, window, work, base) {
  const projected = landingMoments(base, g, [{ axis: g.b, sign: g.sign, plane: g.targetBox[g.b] }]);
  const rows = axes.map(() => [zero, zero, zero, zero, zero]);
  for (const { box, unit } of drive.lower) {
    const cut = intersect(box, window.source);
    if (g.uv.some((j) => cut[j][0] >= cut[j][1])) continue;
    const m = landingMoments(cut, g, []);
    work.coneMoments = (work.coneMoments ?? 0) + 1;
    if (!m) continue;
    for (const c of axes)
      if (unit[c]) {
        const weight = mul(m.mass, I(unit[c]));
        const vector = [one, m.norm, ...m.mean];
        rows[c] = rows[c].map((x, j) => add(x, mul(weight, vector[j])));
      }
  }
  const launch = rows.map(([mass, norm, ...mean]) =>
    mass[0] > 0 ? { mass, norm: div(norm, mass), mean: mean.map((v) => div(v, mass)) } : undefined,
  );
  return { projected, launch };
}

export function sharedConeMoments(field, g, base) {
  const projected = landingMoments(base, g, [{ axis: g.b, sign: g.sign, plane: g.targetBox[g.b] }]);
  const launch = field.rows[0].air?.map(([mass, norm, ...mean]) =>
    mass[0] > 0 ? { mass, norm: div(norm, mass), mean: mean.map((v) => div(v, mass)) } : undefined,
  );
  return { projected, launch };
}

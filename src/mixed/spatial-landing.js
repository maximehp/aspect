import { readAlternatives } from './landing-envelope.js';
// Positive continuous transport through a common clear product. The
// field on its landing is H(x) A / (V + |x-m|²)². V includes the
// incoming spatial variance. Never interpret a missing proof as black.
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
import { blockedFraction, survivingLaunch } from './visible-fraction.js';
import { contractedLaunch } from './contracted-launch.js';
import { openIntervals } from './illuminated-diffuse-transfer.js';
const axes = [0, 1, 2],
  zero = I(0),
  one = I(1),
  sub = (a, b) => add(a, [-b[1], -b[0]]);
const sq = ([l, h]) => mul([Math.max(0, l, -h), Math.max(-l, h)], [Math.max(0, l, -h), Math.max(-l, h)]);
const scale = (a, t) => mul(a, I(t));
const dot = (a, b) => a.reduce((s, v, i) => add(s, mul(v, b[i])), zero);
const height = (h, x) => scale(sub(x, h.plane), h.sign);
const clip = (a, b) => a.map(([l, h], j) => [Math.max(l, b[j][0]), Math.min(h, b[j][1])]);
const far = (v, m, box) => box.reduce((s, r, j) => add(s, sq(sub(r, m[j]))), v)[1];
export function landingTransmission(law, box, sigma) {
  return beerEnclosure(mul(sigma, sqrt(I(far(law.v, law.center, box))))[1]);
}
// For d=min(V+|x-m|²) on the receiving box, a=7d/4.
// Bernoulli and the nonnegative cross term give
// (d+sum delta_j)^(-2) >= d^-2 product (1+delta_j/a)^(-7/2),
// delta_j=(x_j-m_j)^2-min (x_j-m_j)^2. This minorant retains
// continuous support and has algebraic moments through degree four.
function endpoint(x, h) {
  // Integrals of x^k/(h+x²)^(7/2). Substitute z=x/sqrt(h+x²)
  // for even powers and r=1/sqrt(h+x²) for odd powers.
  const r = div(one, sqrt(add(h, sq(x)))),
    z = mul(x, r),
    z2 = sq(z),
    r2 = sq(r);
  const z3 = mul(z, z2),
    z5 = mul(z3, z2),
    r3 = mul(r, r2),
    r5 = mul(r3, r2);
  const third = (t) => div(t, I(3)),
    fifth = (t) => div(t, I(5));
  return [
    div(add(sub(z, scale(third(z3), 2)), fifth(z5)), mul(h, sq(h))),
    sub(zero, fifth(r5)),
    div(sub(third(z3), fifth(z5)), sq(h)),
    sub(mul(h, fifth(r5)), third(r3)),
    div(fifth(z5), h),
  ];
}
function axisMoments(range, origin, heights, primitive) {
  const [l, r] = range.map(primitive);
  const moments = r.map((v, i) => sub(v, l[i]));
  for (const f of heights) {
    const a = height(f, origin);
    for (let i = 0; i + 1 < moments.length; i++)
      moments[i] = add(mul(a, moments[i]), scale(moments[i + 1], f.sign));
    moments.pop();
  }
  return moments;
}
// Temporary endpoint primitives belong to one projection. They depend
// only on the translated coordinate and the radial offset. Different
// lamps, projected heights and receiving openings can reuse them.
const projectionEnds = new WeakMap();
function projectedAxis(range, origin, h, heights, work) {
  const table = projectionEnds.get(work);
  if (!table || h[0] !== h[1] || origin[0] !== origin[1]) {
    work.endpoints = (work.endpoints ?? 0) + 2;
    return landingAxis(range, origin, h, heights);
  }
  function at(x) {
    if (!table.has(h[0])) table.set(h[0], new Map());
    const centres = table.get(h[0]);
    if (!centres.has(origin[0])) centres.set(origin[0], new Map());
    const ends = centres.get(origin[0]);
    if (ends.has(x)) {
      work.sharedEnds = (work.sharedEnds ?? 0) + 1;
      return ends.get(x);
    }
    work.endpoints++;
    const value = endpoint(sub(I(x), origin), h);
    ends.set(x, value);
    return value;
  }
  return normalizedAxis(axisMoments(range, origin, heights, at), origin);
}
export function landingAxis(range, origin, h, heights) {
  const moments = axisMoments(range, origin, heights, (x) => endpoint(sub(I(x), origin), h));
  return normalizedAxis(moments, origin);
}
// One continuous cumulative distribution on the physical launch.
// A stop can move either end without changing the interior primitive.
// Reuse both fixed ends and the full mass, including at later apertures.
function landingProfile(range, origin, h, heights) {
  const at = (x) => endpoint(sub(I(x), origin), h);
  const ends = range.map(at);
  let whole;
  function read([l, r], work) {
    if (whole && l === range[0] && r === range[1]) return whole;
    const moments = axisMoments([l, r], origin, heights, (x) => {
      if (x === range[0]) return ends[0];
      if (x === range[1]) return ends[1];
      if (work) work.movingEnds = (work.movingEnds ?? 0) + 1;
      return at(x);
    });
    return normalizedAxis(moments, origin);
  }
  whole = read(range);
  return { read, whole };
}
function normalizedAxis(moments, origin) {
  const mass = moments[0];
  if (!(mass[0] > 0)) return;
  const shift = div(moments[1], mass);
  return { mass, mean: add(origin, shift), variance: sub(div(moments[2], mass), sq(shift)) };
}
// Contract a union of projected exclusions before forming the distance
// expectation. Each physical endpoint needs its primitive only once.
function visibleMoments(box, uv, masks, center, offset, factors, work) {
  const [x, z] = uv;
  const cuts = new Set(box[x]);
  for (const m of masks) for (const t of m[0]) if (t > box[x][0] && t < box[x][1]) cuts.add(t);
  const events = [...cuts].sort((a, b) => a - b);
  const axes = uv.map((j, k) => {
    const cache = new Map(),
      heights = factors.filter((f) => f.axis === j);
    function at(t) {
      if (!cache.has(t)) {
        cache.set(t, endpoint(sub(I(t), center[j]), offset[k]));
        work.endpoints = (work.endpoints ?? 0) + 1;
      }
      return cache.get(t);
    }
    return (range) => axisMoments(range, center[j], heights, at);
  });
  let mass = zero,
    first = zero,
    second = zero,
    radius = zero;
  for (let i = 1; i < events.length; i++) {
    const l = events[i - 1],
      h = events[i];
    const holes = masks.filter((m) => m[0][0] < h && m[0][1] > l).map((m) => m[1]);
    const spans = openIntervals(...box[z], holes);
    if (!spans.length) continue;
    const u = axes[0]([l, h]);
    for (const range of spans) {
      const v = axes[1](range);
      mass = add(mass, mul(u[0], v[0]));
      first = add(first, mul(u[1], v[0]));
      second = add(second, mul(u[0], v[1]));
      radius = add(radius, add(mul(u[2], v[0]), mul(u[0], v[2])));
    }
  }
  if (!(mass[0] > 0)) return;
  const dx = div(first, mass),
    dz = div(second, mass),
    mean = box.slice();
  mean[x] = add(center[x], dx);
  mean[z] = add(center[z], dz);
  return { mass, mean, variance: sub(div(radius, mass), add(sq(dx), sq(dz))) };
}
export function finish(box, height, mean, variance, mass, sigma) {
  if (!(variance[1] >= 0 && Number.isFinite(variance[1]) && mass[0] > 0)) return;
  // Replace uncertain centres with binary centres. Expand the constant
  // so the denominator majorizes the true quadratic everywhere on box.
  const center = mean.map(([l, h]) => I(l / 2 + h / 2));
  let v = I(variance[1]);
  for (const j of axes)
    v = add(v, mul(sub(mean[j], center[j]), sub(add(mean[j], center[j]), scale(box[j], 2))));
  if (!(v[1] >= 0 && Number.isFinite(v[1]))) return;
  v = I(v[1]);
  const t = far(v, center, box);
  const gain = mul(mass, beerEnclosure(mul(sigma, sqrt(I(t)))[1]))[0];
  if (!(gain > 0 && Number.isFinite(gain))) return;
  return { box, height, center, v, gain };
}
// The first flight has already integrated disjoint illuminated operands.
export function initialLanding(field, sigma) {
  if (field?.order !== 1 || field.rows.length !== 1) return;
  const { box, height, channels } = field.rows[0];
  return channels.map((v, c) => {
    if (!(v[0][0] > 0)) return;
    const mean = v.slice(-3).map((x) => div(x, v[0]));
    return finish(box, height, mean, sub(div(v[1], v[0]), dot(mean, mean)), v[0], sigma[c]);
  });
}
export function weightedLanding(prior, g, window, color, sigma, work = {}, retain) {
  if (!prior) return;
  return prior.map((law, c) => {
    if (!law || !color[c]) return;
    const box = clip(law.box, window.source);
    if (g.uv.some((j) => !(box[j][0] < box[j][1]))) return;
    const { center, v, gain } = law;
    const min = box.map((r, j) => Math.max(0, sq(sub(r, center[j]))[0]));
    // Use a lower tangent offset d. Round each h UP and the common
    // numerator DOWN. On the fixed axis keep the farthest plane value.
    const fixed = sq(sub(box[g.a], center[g.a]))[1];
    const base = add(v, I(fixed));
    const d = g.uv.reduce((s, j) => add(s, I(min[j])), base);
    if (!(d[0] > 0)) return;
    const a = scale(d, 1.75);
    let mass = div(mul(I(gain), mul(mul(sq(sq(a)), sq(a)), a)), sq(d));
    const factors = [law.height, { axis: g.b, sign: g.sign, plane: g.targetBox[g.b] }];
    for (const f of factors) if (f.axis === g.a) mass = mul(mass, height(f, box[g.a]));
    if (window.exclusions?.length) {
      const offsets = g.uv.map((j) => I(sub(a, I(min[j]))[1]));
      if (offsets.some((h) => !(h[0] > 0))) return;
      const m = visibleMoments(box, g.uv, window.exclusions, center, offsets, factors, work);
      if (!m) return;
      return finish(
        window.target,
        { axis: g.a, sign: g.donorSign, plane: g.plane },
        m.mean,
        m.variance,
        div(scale(mul(mass, m.mass), color[c]), pi),
        sigma[c],
      );
    }
    let variance = zero;
    const mean = box.slice();
    const axes = retain && [];
    for (const j of g.uv) {
      const h = I(sub(a, I(min[j]))[1]);
      if (!(h[0] > 0)) return;
      if (retain) work.endpoints = (work.endpoints ?? 0) + 2;
      const heights = factors.filter((f) => f.axis === j);
      const profile = retain && landingProfile(box[j], center[j], h, heights);
      const m = profile ? profile.read(box[j]) : projectedAxis(box[j], center[j], h, heights, work);
      if (profile) axes[j] = profile;
      if (!m) return;
      mass = mul(mass, m.mass);
      mean[j] = m.mean;
      variance = add(variance, m.variance);
    }
    retain?.(axes);
    return finish(
      window.target,
      { axis: g.a, sign: g.donorSign, plane: g.plane },
      mean,
      variance,
      div(scale(mass, color[c]), pi),
      sigma[c],
    );
  });
}
export function readLanding(law, cell) {
  if (!law || !cell.every(([l, h], j) => l >= law.box[j][0] && h <= law.box[j][1])) return 0;
  if (law.windows && !law.windows.some((box) => covers(box, cell))) return 0;
  const H = height(law.height, cell[law.height.axis]);
  const t = far(law.v, law.center, cell);
  if (!(H[0] > 0 && t > 0)) return 0;
  return Math.max(0, div(scale(H, law.gain), sq(I(t)))[0]);
}
// Positive first-return comparison on one reciprocal product. For the
// complete operator T from target to source and back, T F >= G >= r F.
// The first inequality is pointwise on the whole landing. Both share
// the same projected height, including its zero. T^k F >= r^(k-1) G.
// The relative denominator bound uses the affine difference of the two
// quadratics. Independent upper and lower ranges lose their cancellation.
export function dominance(f, g) {
  if (!f || !g) return;
  if (
    f.height.axis !== g.height.axis ||
    f.height.sign !== g.height.sign ||
    f.height.plane.some((x, i) => x !== g.height.plane[i]) ||
    f.box.some((r, j) => r.some((x, i) => x !== g.box[j][i]))
  )
    return;
  let delta = sub(g.v, f.v),
    min = f.v;
  for (const j of axes) {
    delta = add(
      delta,
      mul(sub(g.center[j], f.center[j]), sub(add(g.center[j], f.center[j]), scale(f.box[j], 2))),
    );
    min = add(min, sq(sub(f.box[j], f.center[j])));
  }
  const ratio = min[0] > 0 ? add(one, div(I(Math.max(0, delta[1])), min)) : null;
  const r = ratio ? Math.max(0, div(I(g.gain), scale(sq(ratio), f.gain))[0]) : 0;
  return r;
}

// A common spatial profile may carry different lower amplitudes. Project
// each colour onto one actual positive shape by the global ratio above.
// Only the common shape is integrated at later openings.
const unitShape = (law) => ({ ...law, gain: 1 });
// Combine disjoint positive supplies with the same projected height on
// the same physical domain. Holder gives
// sum(a_i/q_i^2) >= sum(cbrt(a_i*w_i^2))^3 / sum(w_i*q_i)^2.
// The weighted sum of translated squared distances is another translated
// squared distance. A single geometry therefore serves every wavelength.
export function mergeLandings(rows, box, height, weight = (r) => Math.max(...r.power)) {
  if (!rows.length) return;
  if (rows.length === 1) return rows[0];
  const weights = rows.map((r) => I(weight(r)));
  const total = weights.reduce(add, zero);
  if (!(total[0] > 0)) return;
  const average = (f) =>
    div(
      rows.reduce((s, r, i) => add(s, mul(weights[i], f(r))), zero),
      total,
    );
  const mean = axes.map((j) => average((r) => r.center[j]));
  const variance = average((r) => r.center.reduce((s, x, j) => add(s, sq(sub(x, mean[j]))), r.v));
  const shape = finish(box, height, mean, variance, one, zero);
  if (!shape) return;
  const power = axes.map((c) => {
    let sum = zero;
    for (const [i, r] of rows.entries()) {
      const product = mul(I(r.power[c]), sq(weights[i]));
      if (!(product[0] > 0)) continue;
      // The candidate is used only after its cube is verified.
      const root = I(Math.cbrt(product[0]) * (1 - 2 ** -45));
      if (mul(sq(root), root)[1] <= product[0]) sum = add(sum, root);
    }
    return Math.max(0, div(mul(sq(sum), sum), sq(total))[0]);
  });
  if (power.some((v) => v > 0)) return { ...unitShape(shape), power };
}
export function commonLanding(field, sigma) {
  const channels = initialLanding(field, sigma);
  const shape = channels?.find(Boolean);
  if (!shape) return;
  const base = unitShape(shape);
  return { ...base, power: channels.map((law) => (law === shape ? law.gain : (dominance(base, law) ?? 0))) };
}
// Allocate the reciprocal-square comparison over the complete receiving
// opening. For a fixed set of distances q the sharp Holder weights are
// proportional to power/q^3. The area mean of each quadratic selects
// one common allocation. The bound holds at every position for any
// positive allocation, including on hidden portions of the opening.
export function parallelLanding(parts, box, height, sigma) {
  if (parts.length < 2) return;
  const rows = [];
  for (const { mean, norm, power } of parts) {
    const shape = finish(box, height, mean, sub(norm, dot(mean, mean)), one, zero);
    if (!shape) continue;
    const distance = sqrt(I(far(shape.v, shape.center, box)));
    const gain = power.map((p, c) => Math.max(0, mul(p, beerEnclosure(mul(sigma[c], distance)[1]))[0]));
    if (gain.some(Boolean)) rows.push({ ...unitShape(shape), power: gain });
  }
  if (rows.length < 2) return;
  return mergeLandings(rows, box, height, (r) => {
    let q = r.v[1];
    for (const j of axes) {
      const [l, h] = box[j];
      q += ((l + h) / 2 - r.center[j][0]) ** 2 + (h - l) ** 2 / 12;
    }
    return Math.max(...r.power) / q ** 3;
  });
}
export function transportLanding(prior, g, window, color, sigma, work, retain) {
  if (!prior) return;
  const [shape] = weightedLanding([prior], g, window, [1], [zero], work, retain);
  if (!shape) return;
  const d = sqrt(I(far(shape.v, shape.center, shape.box)));
  const power = prior.power.map((x, c) => {
    if (!x || !color[c]) return 0;
    const beer = beerEnclosure(mul(sigma[c], d)[1]);
    return Math.max(0, mul(scale(scale(beer, color[c]), x), I(shape.gain))[0]);
  });
  return { ...unitShape(shape), power };
}
export function returningLanding(first, g, window, a, b, sigma, work, retain) {
  const back = {
    a: g.b,
    b: g.a,
    sign: g.donorSign,
    donorSign: g.sign,
    plane: g.targetBox[g.b],
    targetBox: window.source,
    uv: axes.filter((j) => j !== g.b),
  };
  const reverse = transportLanding(
    first,
    back,
    { source: window.target, target: window.source },
    a,
    sigma,
    work,
  );
  const echo = transportLanding(reverse, g, window, b, sigma, work);
  if (!echo) return;
  retain?.({ first, reverse, back, g, window, echo });
  const ratio = dominance(first, echo) ?? 0;
  const rates = echo.power.map((x, c) =>
    first.power[c] ? Math.max(0, div(scale(I(x), ratio), I(first.power[c]))[0]) : 0,
  );
  const power = rates.map((r, c) =>
    r > 0 && r < 1 ? div(I(echo.power[c]), sub(one, I(r)))[0] : echo.power[c],
  );
  return { ...echo, power, rates, unsettled: echo.power };
}
export function readCommon(law, cell, work) {
  if (law?.restrict) {
    if (!covers(law.box, cell)) return [0, 0, 0];
    if (law.pointLower && cell.every(([l,h]) => l === h)) return law.pointLower(cell,work);
    law = law.restrict(cell, work);
    if (!law) return [0, 0, 0];
  }
  const value = readLanding(law, cell);
  if (value && work) work.spatialReads = (work.spatialReads ?? 0) + 1;
  return value ? law.power.map((x) => (x ? Math.max(0, scale(I(value), x)[0]) : 0)) : [0, 0, 0];
}

// First and recurring light have disjoint histories after any shared
// continuation. Within either family take a maximum over overlapping
// proofs. Drop a function only on whole-domain domination in every colour.
const covers = (box, cell) => box.every(([l, h], j) => l <= cell[j][0] && h >= cell[j][1]);
const hull = (boxes) =>
  axes.map((j) =>
    boxes.reduce(([l, h], b) => [Math.min(l, b[j][0]), Math.max(h, b[j][1])], [Infinity, -Infinity]),
  );
function include(boxes, box) {
  if (boxes.some((old) => covers(old, box))) return;
  for (let i = boxes.length - 1; i >= 0; i--) if (covers(box, boxes[i])) boxes.splice(i, 1);
  boxes.push(box);
}
function dominates(a, b, work) {
  if (a.send || b.send || a.restrict || b.restrict) return false;
  if (!(b.windows ?? [b.box]).every((box) => (a.windows ?? [a.box]).some((old) => covers(old, box))))
    return false;
  work.comparisons++;
  // This particular comparison only ever discounts a unit radial
  // gain. A missing channel amplitude rules it out on every aperture.
  // Keep both laws in that case, including for later redistribution.
  if (a.gain === 1 && b.gain === 1 && a.power.some((x, c) => x < b.power[c])) {
    work.powerDeclines = (work.powerDeclines ?? 0) + 1;
    return false;
  }
  const ratio = dominance(b, { ...a, box: b.box });
  return ratio !== undefined && b.power.every((v, c) => !v || scale(I(a.power[c]), ratio)[0] >= v);
}
// One physical launch per channel can prove positive transfer even
// across an ownership change. Compare the unrestricted family only for
// verification. A missed launch is never evidence of darkness.
export function contracted(rows, next, ranges, sigma, stats, all) {
  const { g, receiver } = next,
    result = [],
    uv = axes.filter((j) => j !== g.b);
  const best = axes.map(() => null),
    options = [];
  const target = g.targetBox.slice();
  if (g.a !== g.b) {
    const r = target[g.a],
      p = g.plane;
    target[g.a] = g.donorSign > 0 ? [Math.max(r[0], p[1]), r[1]] : [r[0], Math.min(r[1], p[0])];
  }
  if (uv.some((j) => target[j][0] >= target[j][1])) return result;
  for (const prior of rows) {
    if (prior.send) continue;
    for (const initial of prior.windows ?? [prior.box]) {
      const source = initial.slice();
      if (ranges)
        g.uv.forEach(
          (j, k) =>
            (source[j] = [Math.max(source[j][0], ranges[k][0]), Math.min(source[j][1], ranges[k][1])]),
        );
      if (g.a !== g.b) {
        const r = source[g.b],
          p = g.targetBox[g.b];
        source[g.b] = g.sign > 0 ? [Math.max(r[0], p[1]), r[1]] : [r[0], Math.min(r[1], p[0])];
      }
      if (g.uv.some((j) => source[j][0] >= source[j][1])) continue;
      if (prior.restrict) continue;
      const option = { prior, source };
      options.push(option);
      // Selection affects coverage only. Rank by a common projected
      // launch strength using the whole aperture, without sampling it.
      const h = (f) => (f.sign * (source[f.axis][0] + source[f.axis][1] - f.plane[0] - f.plane[1])) / 2;
      const area = g.uv.reduce((v, j) => v * (source[j][1] - source[j][0]), 1);
      const d = source.reduce(
        (v, r, j) => v + Math.max(...r.map((x) => (x - prior.center[j][0]) ** 2)),
        prior.v[1],
      );
      const weight =
        (area * h(prior.height) * h({ axis: g.b, sign: g.sign, plane: g.targetBox[g.b] })) / (d * d);
      for (const c of axes) {
        const score = weight * prior.power[c];
        if (score > (best[c]?.score ?? 0)) best[c] = { score, option };
      }
    }
  }
  stats.candidates = (stats.candidates ?? 0) + options.length;
  for (const { prior, source } of all ? options : new Set(best.filter(Boolean).map((b) => b.option))) {
    stats.integrals++;
    const law = contractedLaunch(prior, source, g, target, receiver.color, sigma, stats, transportLanding);
    if (law) result.push(law);
  }
  return result;
}
// A missing common product can still expose an entire finite donor
// from a moving subset of the next receiver. Integrate once on the
// donor. Carry the eliminated obstacle inequalities on every later use.
// In particular restrict() may return a larger radial domain than the
// cell on which its conditional proof holds. Never launch that excess.
const certifiedFlight = Symbol("common departure visibility");
function exposedDeparture(rows, { g, receiver, inner }, ranges, sigma, work) {
  if (!g.blocks || !inner) return [];
  const target = g.targetBox.slice();
  if (g.a !== g.b) {
    const [l, h] = target[g.a];
    target[g.a] = g.donorSign > 0 ? [Math.max(l, g.plane[1]), h] : [l, Math.min(h, g.plane[0])];
    if (!(target[g.a][0] < target[g.a][1])) return [];
  } else if (!(scale(sub(g.plane, target[g.b]), g.sign)[0] > 0 &&
               scale(sub(target[g.b], g.plane), g.donorSign)[0] > 0)) return [];
  const result = [], masks = new Map();
  for (const prior of rows) {
    if (!prior.restrict || prior.windows) continue;
    const source = clip(inner, prior.box);
    g.uv.forEach((j, k) => {
      const [l, h] = source[j];
      source[j] = [Math.max(l, ranges[k][0]), Math.min(h, ranges[k][1])];
    });
    if (g.a !== g.b) {
      const [l, h] = source[g.b], p = target[g.b];
      source[g.b] = g.sign > 0 ? [Math.max(l, p[1]), h] : [l, Math.min(h, p[0])];
    }
    if (source[g.a][0] > source[g.a][1] || g.uv.some(j => source[j][0] >= source[j][1])) continue;
    work.departureTests = (work.departureTests ?? 0) + 1;
    const q = prior.departure ? prior.departure(source, work) : prior.restrict(source, work);
    if (!q || q.restrict || q.windows || !q.power) continue;
    const admitted = clip(source, q.box);
    if (g.uv.some(j => admitted[j][0] >= admitted[j][1])) continue;
    const key = admitted.join(',');
    if (!masks.has(key)) {
      work.obstacleEliminations = (work.obstacleEliminations ?? 0) + g.blocks.length;
      masks.set(key, blockedFraction(admitted, target, g, work));
    }
    const loss = masks.get(key);
    work.integrals++;
    const law = transportLanding(q, g, { source: admitted, target }, receiver.color, sigma, work);
    if (!law) continue;
    const partial = survivingLaunch(q, law, admitted, target, g, sigma);
    const retained = (cell, lost) => lost === 0 ? { ...law, box: cell } : partial?.(cell, lost);
    result.push({
      box: target,
      [certifiedFlight]: { loss, retained, law },
      restrict: (cell, counts) => retained(cell, loss(cell, counts)),
    });
  }
  return result;
}
// A common clipped launch integrates once even when several different
// clear products expose it. A hull bounds Beer and roundoff only. Keep
// the true disconnected union on the response and on all later flights.
function project(rows, next, ranges, sigma, stats) {
  const { g } = next,
    launches = new Map();
  for (const prior of rows) {
    const restrictions = new Map();
    for (const box of prior.windows ?? [prior.box]) {
      const stop = box.slice();
      if (ranges)
        g.uv.forEach((j, k) => {
          stop[j] = [Math.max(stop[j][0], ranges[k][0]), Math.min(stop[j][1], ranges[k][1])];
        });
      if (g.uv.some((j) => stop[j][0] >= stop[j][1])) {
        stats.empty++;
        continue;
      }
      for (const edge of next.support.open) {
        stats.trials++;
        const source = clip(stop, edge.source);
        if (g.uv.some((j) => source[j][0] >= source[j][1])) {
          stats.empty++;
          continue;
        }
        const key = source.join(',');
        if (!restrictions.has(key)) restrictions.set(key, { source, windows: [] });
        include(restrictions.get(key).windows, edge.target);
      }
    }
    for (const [key, { source, windows }] of restrictions) {
      if (!launches.has(key)) launches.set(key, []);
      const options = launches.get(key),
        law = { ...prior, box: source, windows: undefined };
      const better = (x, y) =>
        y.windows.every((b) => x.windows.some((a) => covers(a, b))) && dominates(x.law, y.law, stats);
      const option = { law, windows };
      if (options.some((x) => better(x, option))) {
        stats.removed++;
        continue;
      }
      for (let i = options.length - 1; i >= 0; i--)
        if (better(option, options[i])) {
          options.splice(i, 1);
          stats.removed++;
        }
      options.push(option);
    }
  }
  const kept = [];
  for (const options of launches.values())
    for (const { law: prior, windows } of options) {
      stats.integrals++;
      const law = prior.restrict
        ? transportLanding(
            prior.departure ? prior.departure(prior.box, stats) : prior.restrict(prior.box, stats),
            g,
            { source: prior.box, target: hull(windows) },
            next.receiver.color,
            sigma,
            stats,
          )
        : prior.send
          ? prior.send(prior.box, g, hull(windows), next.receiver.color, sigma, stats)
          : transportLanding(
              prior,
              g,
              { source: prior.box, target: hull(windows) },
              next.receiver.color,
              sigma,
              stats,
            );
      if (!law) {
        stats.rejected++;
        continue;
      }
      law.windows = windows;
      if (kept.some((old) => dominates(old, law, stats))) {
        stats.removed++;
        continue;
      }
      for (let j = kept.length - 1; j >= 0; j--)
        if (dominates(law, kept[j], stats)) {
          kept.splice(j, 1);
          stats.removed++;
        }
      kept.push(law);
    }
  return kept;
}
const validReceivingBox = box => Array.isArray(box) && box.length === 3 &&
  box.every(r => Array.isArray(r) && r.length === 2 && r.every(Number.isFinite) && r[0] <= r[1]);
export function spatialSupply(target, groups, flight, sigma, work = {}, joint) {
  const count = groups.reduce((s, r) => s + r.length, 0);
  return {
    count,
    work,
    lower(cell, counts) {
      if (
        !Array.isArray(cell) ||
        cell.length !== 3 ||
        !cell.every((r) => Array.isArray(r) && r.length === 2 && r.every(Number.isFinite) && r[0] <= r[1])
      )
        return;
      const [first, later, singleAir = [0, 0, 0], repeatedAir = [0, 0, 0]] = groups.map((rows) => {
        const result = [0, 0, 0];
        // Identical physical launches share the shadow test on this
        // observation. A later transport still needs every radial law.
        let lastLoss, lost;
        for (const law of readAlternatives(rows)) {
          if (counts) counts.tests = (counts.tests ?? 0) + 1;
          const flight = law[certifiedFlight];
          if (flight && lastLoss !== flight.loss) {
            lastLoss = flight.loss;
            lost = covers(law.box, cell) ? lastLoss(cell, counts) : 1;
          }
          if (flight && !(lost < 1)) continue;
          const value = law.send
            ? covers(law.box, cell)
              ? law.read(cell)
              : [0, 0, 0]
            : readCommon(flight ? (lost ? flight.retained(cell, lost) : flight.law) : law, cell, counts);
          for (const c of axes) result[c] = Math.max(result[c], value[c]);
        }
        return result;
      });
      return { first, later, singleAir, repeatedAir };
    },
    // A donor aperture alone determines the four positive measures.
    // Each subsequent material supplies its own projected height and
    // obstacles. No receiving surface enters the prefix calculation.
    sharedLaunch(ranges) {
      if (ranges !== undefined && (!Array.isArray(ranges) || ranges.length !== 2 ||
          !ranges.every(r => Array.isArray(r) && r.length === 2 && r.every(Number.isFinite) && r[0] < r[1]))) return;
      const work = {};
      const launches = groups.map(rows => rows.flatMap(law => {
        const q = law.send?.launch?.(ranges, work, true);
        return q ? [q] : [];
      }));
      if (!launches.some(rows => rows.length)) return;
      return { work, onto(id, side) {
        const next = flight(target, id, side);
        if (!next) return;
        const stats = {};
        const result = launches.map(rows => rows.flatMap(q =>
          q.bind(next.g, next.receiver.color, stats) ?? []));
        if (result.some(rows => rows.length)) return spatialSupply(next.receiver, result, flight, sigma, stats);
      }};
    },
    // Isolate just this family for a later physical receiving aperture.
    // Its absence says nothing about total light. Keep the same grouped
    // field for the next transfer without preparing unrelated launches.
    throughAperture(id, side, receiving) {
      if (!validReceivingBox(receiving)) return;
      const next = flight(target, id, side);
      if (!next) return;
      const stats = {};
      const launches = groups.map(rows => rows.flatMap(law => {
        const q = law.send?.aperture?.(next.g, undefined, receiving, next.receiver.color, stats);
        return q ? [q] : [];
      }));
      if (!launches.some(rows => rows.length)) return;
      const field = spatialSupply(next.receiver, launches.map(rows => rows.flat()), flight, sigma, stats);
      // Observe the original donor from a different side. In contrast,
      // onto transports the received light through one more material.
      field.fromSameLaunch = (id, side) => {
        const other = flight(target, id, side);
        if (!other) return;
        const work = { weightedCuts: 0 };
        const result = launches.map(rows => rows.flatMap(q =>
          q.reuse(other.g, other.receiver.color, work) ?? []));
        if (result.some(rows => rows.length)) return spatialSupply(other.receiver, result, flight, sigma, work);
      };
      return field;
    },
    onto(id, side, ranges, { contract = false, receiving } = {}) {
      // A physical receiving rectangle can also admit a displaced
      // launch. Keep the old comparisons and compete on shared support.
      if (receiving !== undefined && !validReceivingBox(receiving)) return;
      const next = flight(target, id, side);
      if (!next) return;
      if (
        ranges !== undefined &&
        (!Array.isArray(ranges) ||
          ranges.length !== 2 ||
          !ranges.every((r) => Array.isArray(r) && r.length === 2 && r.every(Number.isFinite) && r[0] < r[1]))
      )
        return;
      const stats = {
        trials: 0,
        empty: 0,
        integrals: 0,
        comparisons: 0,
        endpoints: 0,
        rejected: 0,
        removed: 0,
      };
      projectionEnds.set(stats, new Map());
      const result = groups.map((rows) => {
        const localized = receiving ? rows.flatMap(law =>
          law.send?.aperture?.(next.g, ranges, receiving, next.receiver.color, stats) ?? []) : [];
        if (!contract) {
          const result=project(rows, next, ranges, sigma, stats);
          if (!result.length && ranges) result.push(...exposedDeparture(rows, next, ranges, sigma, stats));
          const extra=joint?.(rows,next,ranges,sigma,stats);
          if(extra)result.push(extra);
          result.push(...localized);
          return result;
        }
        // A conditional or custom launch must first be restricted on
        // the next common opening. Its bare radial envelope is unsafe.
        const conditional = rows.filter((law) => law.send || law.restrict);
        stats.commonLaunches = (stats.commonLaunches ?? 0) + conditional.length;
        return contracted(rows, next, ranges, sigma, stats, contract === 'all').concat(
          project(conditional, next, ranges, sigma, stats), localized,
        );
      });
      projectionEnds.delete(stats);
      return spatialSupply(next.receiver, result, flight, sigma, stats,joint);
    },
  };
}

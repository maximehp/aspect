// Straight launch and collection can use DIFFERENT clear hulls.
// Their common air is a finite scattering volume, even around a corner.
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
import { polynomialLanding as moments } from './clear-cone-redistribution.js';
import { skyVolumeLaunch } from './sky-volume-launch.js';
import { finish } from './spatial-landing.js';
import { flightLogDistance } from './flight-log-distance.js';
import { stationaryAirExchange } from './stationary-air-exchange.js';
import { parallelGasTransfer, onwardBridge } from './poisson-flight.js';
import { sameBox, snapshot } from './extent-snapshot.js';
const axes = [0, 1, 2],
  zero = I(0),
  one = I(1),
  sub = (a, b) => add(a, [-b[1], -b[0]]);
const clip = (a, b) => a.map(([l, h], j) => [Math.max(l, b[j][0]), Math.min(h, b[j][1])]);
const inside = (a, b) => a.every(([l, h], j) => l >= b[j][0] && h <= b[j][1]);
const positive = (x, fixed) => x.every(([l, h], j) => j === fixed || h > l);
const scale = (x, k) => mul(x, I(k));
const norm = (x, y) =>
  x.reduce((s, a, j) => {
    const d = sub(a, y[j]);
    return add(s, mul(d, d));
  }, zero);
const height = (d) => ({ axis: d.axis, sign: d.sign, plane: d.box[d.axis] });
// Only share axes of detached boxes. A cut changes one coordinate.
const intersectDetached = (a, b) => a.map((r, j) => {
  const t = b[j];
  if (r[0] >= t[0] && r[1] <= t[1]) return r;
  if (t[0] >= r[0] && t[1] <= r[1]) return t;
  return [Math.max(r[0], t[0]), Math.min(r[1], t[1])];
});
const priorHulls = new WeakMap();
export function openAir(d, air, obstacles, owner, work = {}, sharedOwner) {
  const j = d.axis,
    e = Number(d.sign < 0);
  const face = d.innerBox.map((r) => r.slice());
  face[j] = d.box[j].slice();
  const root = air.map((x) => x.slice());
  root[j][e] = d.box[j][e];
  const relevant = obstacles.filter(
    (o) =>
      !(o.receiver !== undefined && o.receiver === d.receiver) &&
      !root.some(([l, h], k) => h < o[k][0] || l > o[k][1]) &&
      !(o.planeAxis === j && o.onPlane(d.qbox[j][0])),
  );
  work.obstacleChecks = (work.obstacleChecks ?? 0) + obstacles.length;
  const key = [d.receiver, j, e].join(',');
  let cache, signature;
  if (owner) {
    if (!priorHulls.has(owner)) priorHulls.set(owner, new Map());
    cache = priorHulls.get(owner);
    signature = [face, snapshot(air), ...relevant.map(snapshot)];
    const matches = (old) => old && old.signature.length === signature.length &&
      signature.every((box, i) => sameBox(box, old.signature[i]));
    if (sharedOwner && !priorHulls.has(sharedOwner)) priorHulls.set(sharedOwner, new Map());
    const local = cache.get(key);
    const old = matches(local) ? local : priorHulls.get(sharedOwner)?.get(key);
    if (matches(old)) {
      cache.set(key, old);
      priorHulls.get(sharedOwner)?.set(key, old);
      work.reusedHulls = (work.reusedHulls ?? 0) + 1;
      return old.region;
    }
  }
  const touches = (b) => inside([d.box[j]], [b[j]]) && positive(clip(b, face), j) && positive(b);
  let volumes = touches(root) ? [root] : [],
    tests = 0,
    cuts = 0;
  for (const o of relevant) {
    const next = [];
    for (const b of volumes) {
      tests++;
      if (b.some(([l, h], k) => h < o[k][0] || l > o[k][1])) {
        retain(b);
        continue;
      }
      for (const k of axes)
        for (const end of [0, 1]) {
          cuts++;
          const t = b.slice();
          t[k] = b[k].slice();
          t[k][end] = add(I(o[k][1 - end]), zero)[1 - end];
          if (touches(t)) retain(t);
        }
    }
    function retain(t) {
      if (next.some((q) => inside(t, q))) return;
      for (let i = next.length - 1; i >= 0; i--) if (inside(next[i], t)) next.splice(i, 1);
      next.push(t);
    }
    volumes = next;
  }
  const interior = air.map((x) => x.slice());
  interior[j][e] = e ? Math.min(interior[j][e], d.box[j][0]) : Math.max(interior[j][e], d.box[j][1]);
  const region = { volumes: volumes.map((b) => ({ air: intersectDetached(b, interior), face: intersectDetached(b, face) })) };
  work.tests = (work.tests ?? 0) + tests;
  work.cuts = (work.cuts ?? 0) + cuts;
  work.newHulls = (work.newHulls ?? 0) + 1;
  if (cache) {
    const record = { signature, region };
    cache.set(key, record);
    priorHulls.get(sharedOwner)?.set(key, record);
  }
  return region;
}
const sep = (a, b) => add(add(a.variance, b.variance), norm(a.mean, b.mean));
function kernel(v, sigma, power) {
  const r = sqrt(I(v[1]));
  if (!(r[0] > 0)) return zero;
  return div(beerEnclosure(mul(sigma, r)[1]), power === 3 ? mul(I(v[1]), r) : I(v[1]));
}
// Cache physical launch measures by unit drive and clear hull. No
// observer, spectrum or selected aperture enters these moments.
// Launch ranking is transient. Retain only selected physical terms in the field.
const launchCaches = new WeakMap();

const size = (box, fixed) => box.reduce((v, [l, h], j) => (j === fixed ? v : v * (h - l)), 1);
function illuminated(a, source, drive, work, depthCache, generation) {
  if (generation && !launchCaches.has(generation)) launchCaches.set(generation, new WeakMap());
  const launches = launchCaches.get(generation);
  if (launches && !launches.has(drive)) launches.set(drive, new WeakMap());
  const cache = launches?.get(drive) ?? new WeakMap();
  if (cache.has(source)) return cache.get(source);
  const result = [];
  const sky = drive[0]?.sky ? skyVolumeLaunch(a, work, depthCache) : undefined;
  for (const left of source.volumes) {
    const launch = sky ? sky(left.face) : [];
    work.launches += launch.length;
    for (const t of sky ? [] : drive) {
      work.clips++;
      const part = clip(t.box, left.face);
      if (!positive(part, a.axis)) continue;
      const unit = t.unit;
      if (!unit?.some((x) => x > 0)) continue;
      const p = moments(part, a.axis, []);
      if (p) {
        launch.push({ p, unit, support: part });
        work.launches++;
      }
    }
    if (!launch.length) continue;
    const mass = launch.reduce((s, t) => s + t.p.mass[0] * Math.max(...t.unit), 0);
    const mean = axes.map(
      (j) =>
        launch.reduce(
          (v, t) => v + (t.p.mass[0] * Math.max(...t.unit) * (t.p.mean[j][0] + t.p.mean[j][1])) / 2,
          0,
        ) / mass,
    );
    const spread =
      launch.reduce(
        (v, t) =>
          v +
          t.p.mass[0] *
            Math.max(...t.unit) *
            (t.p.variance[1] +
              axes.reduce((q, j) => q + Math.max(...t.p.mean[j].map((x) => (x - mean[j]) ** 2)), 0)),
        0,
      ) / mass;
    result.push({ ...left, launch, mass, mean, spread });
  }
  cache.set(source, result);
  return result;
}
const lastGeneration = new WeakMap();

// Selected launches contain only numerical intervals, support and moments.
// Compare those operands directly so the retained law needs no serialized
// copy of either the launch or the discarded competitors.
function sameOperands(a, b) {
  if (Object.is(a, b)) return true;
  if (!a || !b || typeof a !== 'object' || typeof b !== 'object') return false;
  if (Array.isArray(a)) {
    return Array.isArray(b) && a.length === b.length && a.every((v, j) => sameOperands(v, b[j]));
  }
  if (Array.isArray(b)) return false;
  const keys = Object.keys(a);
  return (
    keys.length === Object.keys(b).length &&
    keys.every((k) => Object.hasOwn(b, k) && sameOperands(a[k], b[k]))
  );
}
// The ordinary room and a nested unit drive can have different emitter
// indices but share its authored centre. Use that identity only to locate
// the last candidate. Every physical operand still has to agree. Replace
// each lamp's directory on preparation so edits cannot accumulate poses.
const byLamp = new WeakMap();
export function airPeers(center) {
  const previous = byLamp.get(center),
    current = new Map();
  byLamp.set(center, current);
  return { previous, current };
}
export function airGeneration(owner) {
  if (!owner) return;
  const previous = lastGeneration.get(owner),
    current = new Map();
  current.volumes = new Map();
  lastGeneration.set(owner, current);
  return { previous, current };
}
// Ranking only. It cannot create light or prove darkness. The selected
// witness still has to pass every interval test. Keep exhaustive mode
// for comparison, never sum overlapping proofs.
export function intersectionLaws(
  a,
  b,
  source,
  target,
  drive,
  stop,
  rho,
  sigma,
  scatter,
  exhaustive = false,
  depthCache,
  reuse,
) {
  const groups = [[], []],
    work = { pairs: 0, overlaps: 0, clips: 0, launches: 0, laws: 0 };
  const lit = illuminated(a, source, drive, work, depthCache, reuse?.generation);
  // Always reselect over all current physical competitors. Different
  // openings and even different emitters may yield the identical ordered
  // transfers. Reuse only after checking every operand of build().
  const selected = select(
    a,
    b,
    lit,
    target,
    stop,
    exhaustive,
    work,
    exhaustive ? undefined : reuse?.openings,
  );
  if (!reuse || exhaustive) return build(a, b, rho, sigma, scatter, groups, work, selected);
  const physical = [height(a), height(b), rho, sigma, scatter];
  const local = reuse.generation.previous?.get(reuse.key);
  const peer = reuse.peers?.previous?.get(reuse.pair);
  const prior = [local, peer].find(
    (p) => p && sameOperands(physical, p.physical) && sameOperands(selected, p.selected),
  );
  let record = prior,
    result;
  if (prior) {
    for (const [key, response] of prior.volumes) reuse.generation.current.volumes.set(key, response);
    if (prior !== local) work.sharedComparisons = 1;
    work.retainedComparisons = 1;
    work.retainedLaws = prior.groups.reduce((s, g) => s + g.length, 0);
    result = { groups: prior.groups, witness: prior.witness, work };
  } else {
    result = build(a, b, rho, sigma, scatter, groups, work, selected, reuse.generation);
    record = {
      physical,
      groups,
      selected,
      volumes: result.shapeKeys.map((key) => [key, reuse.generation.current.volumes.get(key)]),
      witness: result.witness,
    };
  }
  reuse.generation.current.set(reuse.key, record);
  reuse.peers?.current.set(reuse.pair, record);
  return result;
}

function select(a, b, lit, target, stop, exhaustive, work, openings) {
  const candidates = [],
    front = [];
  const axis = b.axis;
  for (const right of target.volumes) {
    const box = clip(stop, right.face);
    if (!positive(box, b.axis)) continue;
    const area = size(box, b.axis);
    let best;
    for (const left of lit) {
      work.pairs++;
      let r = left.spread,
        s = 0,
        volume = 1,
        ha = 0,
        hb = 0;
      for (let j = 0; j < 3; j++) {
        const l = Math.max(left.air[j][0], right.air[j][0]),
          h = Math.min(left.air[j][1], right.air[j][1]);
        if (l >= h) {
          volume = 0;
          break;
        }
        volume *= h - l;
        const mid = (l + h) / 2,
          v = (h - l) ** 2 / 12;
        r += v + (mid - left.mean[j]) ** 2;
        s += v + (box[j][1] - box[j][0]) ** 2 / 12 + (mid - (box[j][0] + box[j][1]) / 2) ** 2;
        if (j === a.axis) ha = Math.abs((l + h) / 2 - a.box[j][0]);
        if (j === b.axis) hb = Math.abs((l + h) / 2 - b.box[j][0]);
      }
      if (!volume) continue;
      work.overlaps++;
      const score = (volume * area * left.mass * ha * hb) ** 2 / (r * s) ** 3;
      const choice = { left, right, box, score };
      if (openings && (!best || score > best.score)) best = choice;
      if (exhaustive) candidates.push(choice);
      else if (!candidates.length || score > candidates[0].score) candidates[0] = choice;
    }
    if (best) front.push(best);
  }
  // A strong global landing can stop precisely at the edge of every
  // opening to another side. Reuse the best launch for each actual air
  // hull and cover missed owners before compiling any volume response.
  // Alternative proofs overlap and must compete, never add.
  if (candidates.length && openings) {
    const overlaps = (p, q) => {
      work.openingTests = (work.openingTests ?? 0) + 1;
      const ok = p.every(([l, h], j) => j === axis || (l < q[j][1] && q[j][0] < h));
      if (!ok) work.openingMisses = (work.openingMisses ?? 0) + 1;
      return ok;
    };
    for (const stops of openings) {
      if (candidates.some((c) => stops.some((s) => overlaps(c.box, s)))) continue;
      let winner;
      for (const c of front) {
        work.ownerTests = (work.ownerTests ?? 0) + 1;
        if ((!winner || c.score > winner.score) && stops.some((s) => overlaps(c.box, s))) winner = c;
      }
      if (winner) {
        candidates.push(winner);
        work.complements = (work.complements ?? 0) + 1;
      }
    }
  }
  return candidates.map(({ left, right, box }) => ({
    air: clip(left.air, right.air),
    box,
    launch: left.launch,
  }));
}

// Keep the closures independent of the generation and room objects.
function build(a, b, rho, sigma, scatter, groups, work, candidates, generation) {
  const shapeKeys = [];
  const axis = b.axis;
  for (const { air, box, launch } of candidates) {
    const shapeKey = JSON.stringify([height(a), height(b), air, box, sigma, scatter]);
    shapeKeys.push(shapeKey);
    let response = generation?.current.volumes.get(shapeKey) ?? generation?.previous?.volumes.get(shapeKey);
    if (response) work.reusedVolumes = (work.reusedVolumes ?? 0) + 1;
    else {
      response = volumeResponse(height(a), height(b), air, box, sigma, scatter);
      work.builtVolumes = (work.builtVolumes ?? 0) + 1;
    }
    generation?.current.volumes.set(shapeKey, response);
    const firstPlane = height(a),
      lastPlane = height(b);
    const transfer = parallelGasTransfer(firstPlane, lastPlane, air, launch, rho, sigma, scatter);
    const full = transfer?.(box);
    if (transfer) work.bridgeTests = (work.bridgeTests ?? 0) + 1;
    for (const { first, last, later, channels, stationary } of response) {
      // Admit only relationships with a positive whole-opening certificate.
      // Competing laws cover overlapping histories, so take their maximum.
      const joint = full?.[later].some(Boolean);
      if (joint) work.bridgeLaws = (work.bridgeLaws ?? 0) + 1;
      const integrated = (part) =>
        inside(box, part) && inside(part, box) ? full[later] : transfer(part)[later];
      const best = (x, y) => x.map((v, c) => Math.max(v, y[c]));
      function supply(site, c) {
        let total = zero;
        for (const { p, unit } of launch)
          if (unit[c]) {
            work.launchKernels = (work.launchKernels ?? 0) + 1;
            total = add(total, scale(mul(p.mass, kernel(sep(p, site), sigma[c], 3)), unit[c]));
          }
        return total;
      }
      const laws = channels.map((l, c) => {
        if (!l || !rho[c]) return;
        let gain = mul(div(I(rho[c]), pi), l.entry);
        if (later) gain = mul(gain, l.returned);
        let f = Math.max(0, mul(supply(first, c), gain)[0]);
        if (stationary?.channels[c]) {
          const other = mul(div(I(rho[c]), pi), I(stationary.channels[c]));
          const candidate = mul(supply(stationary.first, c), other)[0];
          work.stationaryCompared = (work.stationaryCompared ?? 0) + 1;
          if (candidate > f) {
            work.stationaryUsed = (work.stationaryUsed ?? 0) + 1;
            f = candidate;
          }
        }
        if (f) return { power: scale(l.T, f), constant: l.constant, slope: l.slope };
      });
      if (!laws.some(Boolean)) continue;
      const at = (p) => {
        const s = I(sep(p, last)[1]);
        return laws.map((l) =>
          l && s[0] > 0 ? Math.max(0, div(l.power, mul(s, add(l.constant, mul(l.slope, s))))[0]) : 0,
        );
      };
      const mean = (part) => {
        const p = moments(part, axis, []);
        const prior = p ? at(p).map((v) => (v ? Math.max(0, scale(p.mass, v)[0]) : 0)) : [0, 0, 0];
        return joint && p ? best(prior, integrated(part)) : prior;
      };
      groups[later].push({
        box,
        // Physical operands for inspecting the installed continuous function.
        expression: (withSupport = false) =>
          structuredClone({
            axis,
            box,
            last,
            laws,
            ...(joint && {
              bridge: {
                a: firstPlane,
                b: lastPlane,
                air,
                launch: launch.filter((t) => t.support).map(({ support, unit }) => ({ support, unit })),
                rho,
                sigma,
                scatter,
                later,
              },
            }),
            ...(withSupport && { witness: { air, box, launch: launch.map((t) => t.support ?? t.p.mean) } }),
          }),
        mean,
        read(cell) {
          const prior = at({ mean: cell, variance: zero });
          return joint ? best(prior, transfer(cell, true)[later]) : prior;
        },
        send(part, g, dest, color, extinction, stats) {
          stats.airMoments = (stats.airMoments ?? 0) + 1;
          const p = moments(part, g.a, [{ axis: g.b, sign: g.sign, plane: g.targetBox[g.b] }]);
          if (!p) return;
          const shape = finish(
            dest,
            { axis: g.a, sign: g.donorSign, plane: g.plane },
            p.mean,
            p.variance,
            one,
            zero,
          );
          if (!shape) return;
          const D = sqrt(sep(p, { mean: dest, variance: zero }));
          const power = at(p).map((v, c) =>
            v && color[c]
              ? Math.max(
                  0,
                  div(scale(scale(mul(p.mass, beerEnclosure(mul(extinction[c], D)[1])), v), color[c]), pi)[0],
                )
              : 0,
          );
          if (joint) {
            const sent = onwardBridge(integrated(part), part, g, dest, shape, color, extinction);
            if (sent.some((v, c) => v > power[c])) stats.bridgeWins = (stats.bridgeWins ?? 0) + 1;
            return { ...shape, gain: 1, power: best(power, sent) };
          }
          return { ...shape, gain: 1, power };
        },
      });
      work.laws++;
    }
  }
  function witness() {
    const q = candidates[0];
    if (!q || !work.laws) return;
    const copy = (b) => b.map((r) => r.slice());
    return {
      air: copy(q.air),
      box: copy(q.box),
      launch: q.launch.map((t) => copy(t.support ?? t.p.mean)),
    };
  }
  return { groups, work, witness, shapeKeys };
}

// Once the clear intersection is proved, its continuous response depends
// only on the two height laws, gas, intersection and stop. A different
// aperture may supply an entirely different distribution on entry.
function volumeResponse(a, b, air, box, sigma, scatter) {
  const x = moments(air, -1, [a]),
    y = moments(air, -1, [b]),
    both = moments(air, -1, [a, b]),
    u = moments(air, -1, []);
  const typical = moments(box, b.axis, []);
  if (!x || !y || !both || !u || !typical) return [];
  // Keep the RMS distance for Beer. Only the inverse square uses the
  // geometric mean. Every link with a uniform end has the same law.
  const uniform = flightLogDistance(air),
    paired = flightLogDistance(air, a, b);
  const distances = (v, w, limit) => {
    const square = sep(v, w)[1];
    return { r: sqrt(I(square)), den: I(Math.min(square, limit)) };
  };
  const xy = distances(x, y, paired),
    xu = distances(x, u, uniform),
    uy = distances(u, y, uniform),
    uu = distances(u, u, uniform);
  const rows = [];
  for (const later of [0, 1]) {
    const first = later ? x : both,
      last = later ? y : both;
    // The chord of exp(k r) on [0,D] and 2dr <= d²+r² give
    // a reciprocal log-convex minorant in squared distance. It can
    // be passed to Jensen again at a subsequent physical opening.
    const D = I(sqrt(sep({ mean: box, variance: zero }, last))[1]),
      d = I(sqrt(sep(typical, last))[1]);
    if (!(D[0] > 0 && d[0] > 0)) continue;
    const channels = axes.map((c) => {
      if (!scatter[c]) return;
      const T = I(beerEnclosure(mul(sigma[c], D)[1])[0]);
      if (!(T[0] > 0)) return;
      const k = div(I(scatter[c]), scale(pi, 4)),
        K = ({ r, den }) => div(beerEnclosure(mul(sigma[c], r)[1]), den);
      let returned;
      if (later) {
        // The end sites have their own projected measures. Sum any
        // number of uniform intervening sites in this same clear body.
        const step = mul(k, u.mass),
          gap = sub(one, I(Math.max(0, mul(step, K(uu))[0])));
        const extra = gap[0] > 0 ? div(mul(step, mul(K(xu), K(uy))), gap) : zero;
        returned = mul(mul(k, last.mass), add(K(xy), extra));
      }
      return {
        entry: mul(k, first.mass),
        returned,
        T,
        constant: scale(mul(T, d), 0.5),
        slope: add(div(T, scale(d, 2)), div(sub(one, T), D)),
      };
    });
    const stationary = later ? stationaryAirExchange(air, a, b, u, last, box, sigma, scatter) : undefined;
    rows.push({ first, last, later, channels, stationary });
  }
  return rows;
}

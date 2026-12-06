import { seamCap } from './seam-cap.js';
import { parallelSweep } from './parallel-sweep.js';
import { stripCollection } from './strip-collection.js';
import { transferStrip } from './strip-transfer.js';
import { longitudinalOpening } from './longitudinal-opening.js';
import { openingUnion } from './opening-union.js';
import { transverseIrradiance, separateSources } from './transverse-irradiance.js';
import { renewedAir as prepareRenewedAir } from './renewed-air.js';
// Positive support of all repeated diffuse exchange on the common clear
// products. A positive-area overlap on the SAME physical side admits a
// further flight. No spectral gain or pointwise brightness is inferred
// from absence of a certificate.
import {
  sharedConeMoments,
  jointSheetDrive,
  jointSheetFlight,
  sharedSheetSupport,
  singleWindowLower,
} from './joint-sheet-support.js';
import { interval as I, add, mul, div } from '../elementary-interval.js';
import {
  contracted,
  commonLanding,
  transportLanding,
  readCommon,
  returningLanding,
} from './spatial-landing.js';
import { commonRenewal, crossingReturns } from './common-renewal.js';
import { apertureSupply, projectedSupply } from './landing-measure.js';
import { coneResponse, insideCone } from './clear-cone-redistribution.js';
import { openingCollisions } from './opening-collisions.js';
const axes = [0, 1, 2];
const contains = (outer, inner, axis) =>
  outer.every(([l, h], j) => j === axis || (l <= inner[j][0] && h >= inner[j][1]));
const overlaps = (a, b, axis) =>
  a.every(([l, h], j) => j === axis || Math.max(l, b[j][0]) < Math.min(h, b[j][1]));
const diff = (x, y) => add(I(x), I(-y));
// Sweep exact physical aperture endpoints to measure the union, including
// disconnected positive regions and overlaps between different donors.
function measure(boxes, axis) {
  const [x, y] = axes.filter((j) => j !== axis);
  const ends = [...new Set(boxes.flatMap((b) => b[x]))].sort((a, b) => a - b);
  let total = I(0);
  for (let i = 1; i < ends.length; i++) {
    const l = ends[i - 1],
      h = ends[i];
    const spans = boxes
      .filter((b) => b[x][0] < h && b[x][1] > l)
      .map((b) => b[y])
      .sort((a, b) => a[0] - b[0]);
    let last = -Infinity;
    for (const [a, b] of spans) {
      const lo = Math.max(last, a);
      if (b > lo) total = add(total, mul(diff(h, l), diff(b, lo)));
      last = Math.max(last, b);
    }
  }
  return Math.max(0, total[0]);
}
// The same physical launch and opening can occur in the ordinary mixture
// and its individual drives. Share the immutable transported moments,
// collision laws and reciprocal response. Each consumer owns its labels.
const advances = new WeakMap();
function flightGeometry(a, b) {
  const axis = a.axis, sign = a.sign, plane = a.box[axis];
  return {
    a: axis, b: b.axis, sign: b.sign, donorSign: sign, plane, targetBox: b.box,
    uv: axes.filter((j) => j !== axis),
    height: (p) => mul(I(sign), add(p[axis], [-plane[1], -plane[0]])),
  };
}
export function matteReach(sides, emitter, sigma, scattering = [0, 0, 0], insideAir, ports, stripMeasures) {
  const start = performance.now();
  const byKey = new Map(sides.map((s) => [[s.id, s.side].join(','), s]));
  const flights = new Map();
  const edges = new Map(),
    seeds = new Map(),
    relations = new Set();
  const work = {
    relationships: 0,
    products: 0,
    overlaps: 0,
    activated: 0,
    fields: 0,
    contractions: 0,
    coefficients: 0,
  };
  Object.assign(work, {
    retainedSupports: 0,
    newSupports: 0,
    halfSpaceTrials: 0,
    newMoments: 0,
    sharedMoments: 0,
    retainedMoments: 0,
  });
  const cache = { work, current: new Map(), air: scattering.some(Boolean) ? new Map() : undefined };
  const domain = (s) => s.lamps[emitter]?.t.d;
  const distributed = new Map(),
    cuts = new WeakMap();
  const stats = (work.distributed = { trials: 0, cuts: 0, positive: 0, enriched: 0, ms: 0 });
  cache.cuts = cuts;
  const addEdge = (a, b, source, target) => {
    if (!edges.has(a)) edges.set(a, []);
    edges.get(a).push({ source, target, b, fields: new WeakMap() });
  };
  // Share the previously discovered physical relationships of all lamps.
  // Either direction can carry a new emitter through the same aperture.
  for (const b of sides) {
    if (!b.within || b.law) continue;
    for (const [i, { t }] of b.lamps.entries())
      for (const link of t.sheetDonors) {
        const a = byKey.get([link.id, link.side].join(','));
        if (!a?.within || a.law || !domain(a) || !domain(b)) continue;
        if (i === emitter && link.op.operands?.foot.lower.length) seeds.set(a, link.op.operands.foot.lower);
        if (i === emitter && link.op.operands?.foot.swept && !distributed.has(a)) {
          const start = performance.now();
          const rows = link.op.operands.foot.swept();
          stats.rows = (stats.rows ?? 0) + rows.length;
          stats.ms += performance.now() - start;
          distributed.set(a, rows);
          if (rows.length && !seeds.has(a)) seeds.set(a, []);
        }
        const key = [a.id, a.side, b.id, b.side].join(',');
        if (relations.has(key)) continue;
        relations.add(key);
        for (const [from, to] of [
          [a, b],
          [b, a],
        ]) {
          if (!flights.has(from)) flights.set(from, new Map());
          flights.get(from).set(to, link.op.geometry.blocks);
        }
        const support = sharedSheetSupport(link.op.geometry, domain(a), domain(b), work);
        work.relationships++;
        for (const { source, target } of support.open) {
          addEdge(a, b, source, target);
          addEdge(b, a, target, source);
          work.products++;
        }
      }
  }
  // A proof of reachability supplies a continuous witness. At a first
  // crossing include the full disjoint incident drive. On later crossings
  // carry the preceding landing and its squared flight moments. Several
  // proofs can cover the same histories. Only distinct lengths or distinct
  // last owners may add. Missing witnesses leave the room upper in force.
  const drives = new Map([...seeds].map(([s, rows]) => [s, jointSheetDrive(rows)]));
  // A transverse shadow has zero visible source area exactly where
  // the entire translated interval lies inside one connected mask.
  // Understate the shift radius to avoid claiming reach at a dark edge.
  const supports = new Map();
  for (const [s, rows] of distributed) {
    const drive = drives.get(s);
    if (!drive) continue;
    const positive = [];
    for (const r of rows) {
      let spans = [r.box[r.x]];
      for (const [lo, hi] of r.law.cores) {
        if (lo > hi) continue;
        spans = spans.flatMap(([x, y]) =>
          [
            [x, Math.min(y, lo)],
            [Math.max(x, hi), y],
          ].filter(([u, v]) => u < v),
        );
      }
      for (const span of spans)
        positive.push({ box: r.box.map((q, j) => (j === r.x ? span : q)), unit: r.unit });
      drive.rows.push({ box: r.box, exposure: r, channels: r.unit.map((x) => [I(x)]) });
    }
    supports.set(s, positive);
  }
  const seedRows = (s) => [...seeds.get(s), ...(supports.get(s) ?? [])];
  const transverseKernels = new Map();
  const reciprocal = [];
  const origins = new WeakMap();
  for (const [s, drive] of drives) {
    const pupil = domain(s).unitPupil;
    if (pupil) origins.set(drive, pupil);
  }
  function completeFlight(field, prior, s, edge, g, support, before) {
    const landing =
      field.order === 1
        ? commonLanding(field, sigma)
        : transportLanding(prior.landing, g, support.rows[0], edge.b.color, sigma, work);
    field.landing = landing;
    if (field.order === 1) {
      if (landing && stats.positive > before) stats.enriched++;
      const cone = field.rows.length && cache.air && insideCone(g, support.rows[0], insideAir);
      if (cone) {
        const { launch, projected } = sharedConeMoments(field, g, cone.base);
        field.cone = coneResponse(
          g,
          support.rows[0],
          launch,
          projected,
          edge.b.color,
          sigma,
          scattering,
          work,
          cone,
          true,
        );
      }
      const echo = returningLanding(
        landing,
        g,
        support.rows[0],
        s.color,
        edge.b.color,
        sigma,
        work,
        (row) => {
          field.reciprocal = row;
        },
      );
      if (echo) {
        work.renewals = (work.renewals ?? 0) + 1;
        work.maxRatio = Math.max(work.maxRatio ?? 0, ...echo.rates);
        field.echo = echo;
      }
    }
    if (!('collision' in edge)) {
      edge.collision = openingCollisions(edge.source, g.a, edge.target, g.b, insideAir, sigma, scattering);
      if (edge.collision) work.collisionOpenings = (work.collisionOpenings ?? 0) + 1;
    }
    field.collisions = [...(prior.collisions ?? []), edge.collision];
    field.read = singleWindowLower(field, g, sigma, field.collisions);
  }
  function propagate(s, edge, prior) {
    if (!prior) return;
    if (edge.fields.has(prior)) return edge.fields.get(prior);
    const g = flightGeometry(domain(s), domain(edge.b));
    const support = { rows: [{ source: edge.source, target: edge.target, weight: 1 }] };
    const origin = origins.get(prior);
    function build() {
      const before = stats.positive;
      const core = jointSheetFlight(prior, g, support, edge.b.color, sigma, cache);
      if (core) {
        const start = performance.now();
        completeFlight(core, prior, s, edge, g, support, before);
        work.landingMs = (work.landingMs ?? 0) + performance.now() - start;
      }
      return core;
    }
    let field;
    if (origin) {
      if (!advances.has(origin)) advances.set(origin, new WeakMap());
      const sources = advances.get(origin);
      if (!sources.has(edge.source)) sources.set(edge.source, new WeakMap());
      const targets = sources.get(edge.source);
      // The predecessor identity carries all earlier collision and coating
      // operands. Rebind owner identities and exposure alternatives below.
      const key = JSON.stringify([g, s.color, edge.b.color, sigma, scattering, insideAir]);
      let record = targets.get(edge.target);
      if (record?.key !== key) {
        record = { key, core: build() };
        targets.set(edge.target, record);
      } else work.sharedFlights = (work.sharedFlights ?? 0) + 1;
      if (record.core) {
        field = { ...record.core };
        origins.set(field, record.core);
      }
    } else field = build();
    edge.fields.set(prior, field);
    if (field) {
      const t = performance.now();
      if (field.reciprocal) reciprocal.push({ ...field.reciprocal, from: s, to: edge.b });
      // A second comparison for the same first history. Preserve the
      // spatial exposure until the receiving cosine has been integrated.
      // Never add it to another proof of these same arrivals.
      if (field.order === 1 && prior === drives.get(s)) {
        field.longitudinal = longitudinalOpening(
          g,
          edge,
          distributed.get(s) ?? [],
          edge.b.color,
          sigma,
          work,
          seeds.get(s),
        );
        field.transverse = transverseIrradiance(
          g,
          edge,
          [...seeds.get(s), ...(distributed.get(s) ?? [])],
          edge.b.color,
          sigma,
          work,
          transverseKernels,
        );
      }

      work.landingMs = (work.landingMs ?? 0) + performance.now() - t;
      if (field.order > 1 && field.landing) work.laterLaws = (work.laterLaws ?? 0) + 1;
      work.fields++;
      work.contractions += field.products;
      work.coefficients += field.groups * 3 * (field.order + 4);
    }
    return field;
  }
  const patterns = new Map();
  const channels = axes.map((c) => {
    const pattern = [
      ...sides.map((s) => s.color[c] > 0),
      ...[...seeds.keys()].flatMap((s) => seedRows(s).map((r) => r.unit[c] > 0)),
    ].join(',');
    if (patterns.has(pattern)) return patterns.get(pattern);
    const reached = new Map(),
      pending = [],
      used = new Set();
    const arrivals = new Map();
    function enter(s, box, depth, field) {
      let rows = reached.get(s);
      if (!rows) reached.set(s, (rows = []));
      if (rows.some((r) => contains(r.box, box, domain(s).axis))) return;
      const r = { s, box, depth, field };
      rows.push(r);
      pending.push(r);
    }
    for (const s of seeds.keys())
      for (const r of seedRows(s)) if (r.unit[c] > 0) enter(s, r.box, 0, drives.get(s));
    for (let k = 0; k < pending.length; k++) {
      const { s, box, depth, field } = pending[k];
      for (const edge of edges.get(s) ?? []) {
        if (used.has(edge) || !edge.b.color[c]) continue;
        work.overlaps++;
        if (!overlaps(box, edge.source, domain(s).axis)) continue;
        used.add(edge);
        work.activated++;
        const next = propagate(s, edge, field);
        if (next?.read) {
          if (!arrivals.has(edge.b)) arrivals.set(edge.b, new Map());
          const groups = arrivals.get(edge.b),
            key = [s.id, s.side, depth + 1].join(',');
          if (!groups.has(key)) groups.set(key, []);
          groups.get(key).push({
            read: next.read,
            transverse: next.transverse,
            longitudinal: next.longitudinal,
            parallel: next.parallel,
            first: next.order === 1 ? next.landing : undefined,
            cone: next.cone,
            echo: next.echo,
            box: edge.target,
            landing: next.order > 1 ? next.landing : undefined,
            order: next.order,
            owner: s.id + ',' + s.side,
          });
        }
        enter(edge.b, edge.target, depth + 1, next);
      }
    }
    for (const r of pending) delete r.field;
    const result = { reached, arrivals };
    patterns.set(pattern, result);
    return result;
  });
  let summary;
  const describe = () =>
    sides.flatMap((s) => {
      const d = domain(s);
      if (!s.within || s.law || d?.axis === undefined) return [];
      const area = axes.reduce((v, j) => (j === d.axis ? v : mul(v, diff(d.box[j][1], d.box[j][0]))), I(1));
      const fractions = channels.map(({ reached }) => {
        const list = reached.get(s) ?? [];
        const fraction = (boxes) => Math.max(0, div(I(measure(boxes, d.axis)), area)[0]);
        return {
          first: fraction(list.filter((r) => r.depth <= 1).map((r) => r.box)),
          all: fraction(list.map((r) => r.box)),
          depth: list.at(-1)?.depth,
          windows: list.length,
        };
      });
      return [{ id: s.id, side: s.side, area: area[1], sealedInterior: d.sealed?.openArea === 0, fractions }];
    });
  work.discoveryMs = performance.now() - start;
  function receiver(id, side, cell) {
    const s = byKey.get([id, side].join(','));
    if (
      !s ||
      !domain(s) ||
      !Array.isArray(cell) ||
      cell.length !== 3 ||
      !cell.every(
        (r, j) =>
          Array.isArray(r) &&
          r.length === 2 &&
          r.every(Number.isFinite) &&
          domain(s).box[j][0] <= r[0] &&
          r[0] <= r[1] &&
          r[1] <= domain(s).box[j][1],
      )
    )
      return;
    return s;
  }
  // Compile owner and parity once. A first-return proof can overlap
  // only an odd length >=3 with the same final owner. Even lengths
  // remain disjoint. Identical channel support shares every box test.
  // Each ordered pair has a single projected obstacle union. Claims
  // from the ordinary products for this same history compete with it.
  const sweeps = new Map();
  function sharedSweep(source, target) {
    const drive = drives.get(source), blocks = flights.get(source)?.get(target);
    const a = source && domain(source), b = domain(target);
    if (!drive || !blocks?.length || !a?.qbox || !b?.qbox || a.axis !== b.axis) return;
    if (!sweeps.has(source)) sweeps.set(source, new Map());
    const map = sweeps.get(source);
    if (!map.has(target)) {
      const stats = work.parallelSweep ??= {
        tests: 0, pairs: 0, events: 0, spans: 0, sharedSpans: 0, roots: 0,
        unbounded: 0, gaps: 0, flights: 0, relations: 0, ms: 0,
      };
      const start = performance.now();
      map.set(target, parallelSweep(
        a, b, flightGeometry(a, b), blocks, drive, target.color, sigma, stats, stripMeasures,
      ));
      stats.ms += performance.now() - start;
    }
    return map.get(target);
  }
  const strips = new Map();
  const inside = (d) => d.qbox.map(([l, h], j) => (j === d.axis ? d.box[j] : [I(l)[1], I(h)[0]]));
  function sharedStrip(source, target) {
    const blocks = flights.get(source)?.get(target);
    if (!blocks?.length) return;
    if (!strips.has(source)) strips.set(source, new Map());
    const map = strips.get(source);
    if (!map.has(target)) {
      const a = domain(source), b = domain(target), start = performance.now();
      if (!a?.qbox || !b?.qbox || a.axis === undefined || b.axis === undefined) return;
      const field = stripCollection(
        flightGeometry(a, b), inside(a), inside(b), blocks, distributed.get(source) ?? [],
        seeds.get(source) ?? [], target.color, sigma, work, stripMeasures,
      );
      map.set(target, field && transferStrip(field, stripMeasures));
      work.stripMs = (work.stripMs ?? 0) + performance.now() - start;
    }
    return map.get(target);
  }
  const plans = new Map();
  for (const pattern of new Set(channels)) {
    const active = axes.filter((c) => channels[c] === pattern);
    for (const [s, groups] of pattern.arrivals) {
      if (!plans.has(s)) plans.set(s, []);
      const owners = new Map();
      for (const group of groups.values()) {
        if (group[0].order === 1) group.union = openingUnion(group, work);
        const key = group[0].owner;
        if (group[0].order === 1) {
          group.strip = sharedStrip(byKey.get(key), s);
          group.sweep = sharedSweep(byKey.get(key), s);
          if (group.sweep) group.strip = { ...group.sweep, profile: group.sweep };
        }
        if (!owners.has(key)) owners.set(key, []);
        owners.get(key).push(group);
      }
      plans.get(s).push({ active, owners });
    }
  }
  // A second matte flight need not keep both endpoints on the same
  // side of every obstacle. Keep the variable visible launch attached
  // to its last owner. Competing proofs of these histories cannot add.
  const cs = (work.contracted = { trials: 0, integrals: 0, relationships: 0, retained: 0 });
  const started = performance.now();
  for (const [from, links] of flights) {
    const rows = new Set();
    const parallel = new Set();
    for (const plan of plans.get(from) ?? [])
      for (const groups of plan.owners.values())
        for (const group of groups) for (const f of group) {
          if (f.first) rows.add(f.first);
          if (f.parallel) parallel.add(f.parallel);
        }
    if (!rows.size && !parallel.size) continue;
    const a = domain(from);
    for (const [to, blocks] of links) {
      const b = domain(to);
      const g = {
        a: a.axis,
        b: b.axis,
        sign: b.sign,
        donorSign: a.sign,
        plane: a.box[a.axis],
        targetBox: b.box,
        uv: axes.filter((j) => j !== a.axis),
        blocks,
      };
      cs.relationships++;
      const laws = contracted(rows, { g, receiver: to }, undefined, sigma, cs, false);
      // Ranking the combined set can discard an earlier launch with
      // different spatial support. Compare both on the actual receipt.
      if (parallel.size) laws.push(...contracted(parallel, { g, receiver: to }, undefined, sigma, cs, false));
      if (!laws.length) continue;
      cs.retained += laws.length;
      // These histories have exactly two matte flights. They compete
      // only with the same final owner at that length. Keep the laws
      // in that group for point, area, absorption and subsequent reads.
      if (!plans.has(to)) plans.set(to, []);
      const list = plans.get(to);
      const missing = axes.filter((c) => !list.some((plan) => plan.active.includes(c)));
      if (missing.length) list.push({ active: missing, owners: new Map() });
      const owner = from.id + ',' + from.side;
      for (const { owners } of list) {
        if (!owners.has(owner)) owners.set(owner, []);
        const groups = owners.get(owner);
        let pair = groups.find((group) => group[0].order === 2);
        if (!pair) groups.push((pair = []));
        for (const landing of laws) pair.push({ owner, order: 2, landing, conditional: true, secondFlight: true });
      }
    }
  }
  cs.ms = performance.now() - started;
  const collective = commonRenewal(reciprocal, sigma, (work.collective = {}));
  for (const { from, to, first, odd, even } of collective) {
    for (const plan of plans.get(to) ?? [])
      for (const group of plan.owners.get(from.id + ',' + from.side) ?? [])
        for (const f of group) if (f.first === first) f.collective = odd;
    // Compare the whole even renewal against the existing two-flight
    // proof. Never add it to a separately counted longer even history.
    for (const { owners } of plans.get(from) ?? []) {
      const owner = to.id + ',' + to.side;
      if (!owners.has(owner)) owners.set(owner, []);
      const groups = owners.get(owner);
      if (groups.some((g) => g[0].order > 2 && g[0].order % 2 === 0)) continue;
      let group = groups.find((g) => g[0].order === 2);
      if (!group) groups.push((group = []));
      group.push({ owner, order: 2, landing: even, conditional: true, collectiveEven: true });
    }
  }
  const cross = crossingReturns(collective, ports, sigma, (work.crossing = {}), sides);
  for (const { from, to, law, mixed } of cross) {
    if (!plans.has(to)) plans.set(to, []);
    const list = plans.get(to);
    const missing = axes.filter((c) => !list.some((p) => p.active.includes(c)));
    if (missing.length) list.push({ active: missing, owners: new Map() });
    for (const { owners } of list) {
      const owner = from.id + ',' + from.side;
      if (!owners.has(owner)) owners.set(owner, []);
      const groups = owners.get(owner);
      // This comparison spans all even lengths >=2. Keep it out
      // when another even order would also be added independently.
      if (groups.some((g) => g[0].order > 2 && g[0].order % 2 === 0)) continue;
      let group = groups.find((g) => g[0].order === 2);
      if (!group) groups.push((group = []));
      const other = groups.some((g) => g.length && g[0].order !== 2);
      group.push({
        owner,
        order: 2,
        landing: !other && mixed ? mixed : law,
        conditional: true,
        crossing: true,
      });
    }
  }
  // A supplied parallel landing followed by any odd number of seam
  // crossings belongs to the even class with this last owner. Compete
  // with that entire class, including the already contracted returns.
  const caps = new WeakMap();
  const seamStart = performance.now();
  const seam = work.seams = { perpendicular: 0, contact: 0, clear: 0, positive: 0 };
  for (const links of sweeps.values()) for (const [from, source] of links) {
    if (!source) continue;
    for (const [to, blocks] of flights.get(from) ?? []) {
      const cap = seamCap(domain(from), domain(to), blocks, source, from.color, to.color, sigma, seam);
      const g = { ...flightGeometry(domain(from), domain(to)), blocks };
      const sliding = source.send.sliding(g, undefined, g.targetBox, to.color, seam);
      if (!cap && !sliding) continue;
      // The enclosing rectangle also carries the nonuniform incident
      // sweep. Price its actual shadows separately from the clear disk.
      const launch = cap && source.send.launch(cap.patch, seam);
      const affine = launch?.bind(g, to.color, seam);
      if (!plans.has(to)) plans.set(to, []);
      const list = plans.get(to);
      const missing = axes.filter(c => !list.some(p => p.active.includes(c)));
      if (missing.length) list.push({ active: missing, owners: new Map() });
      const owner = from.id + ',' + from.side;
      for (const { owners } of list) {
        if (!owners.has(owner)) owners.set(owner, []);
        const groups = owners.get(owner);
        if (!caps.has(groups)) caps.set(groups, []);
        if (cap) caps.get(groups).push(cap);
        if (sliding) caps.get(groups).push(sliding);
        if (affine) caps.get(groups).push(affine);
      }
    }
  }
  seam.ms = performance.now() - seamStart;
  const airRenewal = prepareRenewedAir(ports?.volumes, collective, insideAir, sigma, scattering);
  work.renewedAir = airRenewal.work;
  // Plans own the retained fields. The public opening visitor needs
  // only the two domains. Release the discovery graph before another
  // edited scene is prepared alongside this immutable response.
  for (const list of edges.values()) for (const edge of list) {
    edge.fields = undefined;
    edge.collision = undefined;
  }
  cache.current.clear();
  cache.air?.clear();
  transverseKernels.clear();
  drives.clear();
  supports.clear();
  // Includes all per-emitter construction. Shared port discovery has its
  // own timer and is charged once before the first emitter.
  work.ms = performance.now() - start;
  const plus = (a, b) => (a && b ? Math.max(0, add(I(a), I(b))[0]) : a || b);
  function contributions(id, side, cell, counts, owners) {
    const s = receiver(id, side, cell);
    if (!s) return;
    const result = {
      first: [0, 0, 0],
      later: [0, 0, 0],
      air: [0, 0, 0],
      before: [0, 0, 0],
      after: [0, 0, 0],
      additional: [0, 0, 0],
    };
    const fixed = domain(s).axis;
    for (const plan of plans.get(s) ?? [])
      for (const [owner, groups] of plan.owners) {
        if (owners && !owners.has(owner)) continue;
        const alternatives = !counts?.priorOnly && caps.get(groups);
        const paid = alternatives && [0, 0, 0];
        const air = [0, 0, 0],
          odd = [0, 0, 0],
          renewal = [0, 0, 0];
        for (const group of groups) {
          const order = group[0].order,
            best = [0, 0, 0],
            exposed = order === 1 && !counts?.priorOnly ? separateSources(counts, group.union, cell) : undefined,
            inserted = axes.map(() => [0, 0, 0]);
          for (const f of group) {
            if (f.conditional) {
              if (counts?.priorOnly) continue;
              if (counts) counts.contractTests = (counts.contractTests ?? 0) + 1;
              const value = readCommon(f.landing, cell, counts);
              for (const c of plan.active) best[c] = Math.max(best[c], value[c]);
              continue;
            }
            if (counts) counts.tests = (counts.tests ?? 0) + 1;
            if (!f.box.every(([l, h], j) => j === fixed || (cell[j][0] >= l && cell[j][1] < h))) continue;
            if (counts) counts.active = (counts.active ?? 0) + 1;
            const scattered = !owners && !counts?.priorOnly && f.cone ? f.cone(cell, counts) : undefined;
            const extra = !owners && !counts?.priorOnly && axes.map(() => [0, 0, 0]);
            const prior = f.read(cell, undefined, extra);
            if (exposed) f.longitudinal?.read(cell, counts, exposed);
            const transverse = !counts?.priorOnly && f.transverse?.read(cell, counts, exposed);
            const parallel = !counts?.priorOnly && f.parallel && readCommon(f.parallel,cell,counts);
            const weighted =
              f.landing && !counts?.priorOnly ? readCommon(f.landing, cell, counts) : undefined;
            const joint =
              f.collective && !counts?.priorOnly ? readCommon(f.collective, cell, counts) : undefined;
            const echo = f.echo && !counts?.priorOnly ? readCommon(f.echo, cell, counts) : undefined;
            for (const c of plan.active) {
              air[c] = Math.max(air[c], scattered?.[c] ?? 0);
              if (extra) for (const j of axes) inserted[j][c] = Math.max(inserted[j][c], extra[j][c]);
              best[c] = Math.max(best[c], prior[c], weighted?.[c] ?? 0, transverse?.[c] ?? 0, parallel?.[c] ?? 0);
              if (echo || joint) renewal[c] = Math.max(renewal[c], echo?.[c] ?? 0, joint?.[c] ?? 0);
            }
          }
          if (exposed) {
            const strip = group.strip?.read(cell, counts);
            if (strip) for (const c of plan.active) best[c] = Math.max(best[c], strip[c]);
            const joint = exposed.total();
            for (const c of plan.active) best[c] = Math.max(best[c],joint[c]);
          }
          const out = order === 1 ? result.first : order % 2 ? odd : result.later;
          for (const c of plan.active) {
            out[c] = plus(out[c], best[c]);
            if (paid && !(order % 2)) paid[c] = add(I(paid[c]), I(best[c]))[1];
            const [before, after, both] = inserted.map((v) => v[c]);
            if (order === 1) air[c] = Math.max(air[c], after);
            else {
              // Two crossings can duplicate a scattered departure or
              // a landing followed by gas. Compare those classes in
              // the room. Inserting on both crossings is disjoint.
              const early = order === 2 ? result.before : result.additional;
              const late = order === 2 ? result.after : result.additional;
              early[c] = plus(early[c], before);
              late[c] = plus(late[c], after);
              result.additional[c] = plus(result.additional[c], both);
            }
          }
        }
        if (alternatives) {
          const best = [0, 0, 0];
          for (const cap of alternatives) {
            if (!contains(cap.box, cell, fixed)) continue;
            const value = cap.restrict ? readCommon(cap, cell, counts) : cap.read(cell, counts);
            for (const c of plan.active) best[c] = Math.max(best[c], value[c]);
          }
          for (const c of plan.active) if (best[c] > paid[c]) {
            result.later[c] = plus(result.later[c], Math.max(0, diff(best[c], paid[c])[0]));
            if (counts) counts.capGains = (counts.capGains ?? 0) + 1;
          }
        }
        for (const c of plan.active) {
          if (counts) {
            counts.renewal ??= [0, 0, 0];
            counts.renewal[c] = plus(counts.renewal[c], renewal[c]);
          }
          result.air[c] = plus(result.air[c], air[c]);
          if (counts) {
            counts.air ??= [0, 0, 0];
            counts.air[c] = plus(counts.air[c], air[c]);
          }
          result.later[c] = plus(result.later[c], Math.max(odd[c], renewal[c]));
        }
      }
    return result;
  }
  const collected = new WeakMap();
  function material(s, cell, owners) {
    const d = domain(s);
    if (!d) return;
    // Known material points can have a padded normal coordinate outside
    // the exact plane, including at an exactly representable depth.
    return contributions(
      s.id,
      s.side,
      cell.map(([l, h], j) => [Math.max(l, d.box[j][0]), Math.min(h, d.box[j][1])]),
      undefined,
      owners,
    );
  }
  return {
    get rows() {
      return (summary ??= describe());
    },
    work,
    renewedAir() {
      return airRenewal;
    },
    crossingReturns() {
      return cross.map(({ source, from, to, law, mixed }) => ({
        source: source.id,
        from: from.id,
        fromSide: from.side,
        to: to.id,
        toSide: to.side,
        law,
        mixed,
      }));
    },
    collectiveReturns() {
      return collective.map(({ from, to, odd, even }) => ({
        from: from.id,
        fromSide: from.side,
        to: to.id,
        toSide: to.side,
        odd,
        even,
      }));
    },
    forEachOpening(visit) {
      for (const [from, list] of edges)
        for (const edge of list) visit(from, edge.b, edge.source, edge.target);
    },
    firstProfiles(target, source) {
      const cones = new Set();
      const first = new Set(),
        later = new Set();
      for (const plan of plans.get(target) ?? [])
        for (const group of plan.owners.get(source.id + ',' + source.side) ?? [])
          for (const f of group) {
            if (f.cone) cones.add(f.cone);
            if (f.first) first.add(f.first);
            if (f.parallel) first.add(f.parallel);
            // A subsequent observer can consume the same two-flight
            // response. It competes in the later group. Mixed crossing
            // proofs can contain first light and must stay separate.
            if (f.secondFlight) later.add(f.landing);
            if (f.echo) later.add(f.echo);
            if (f.collective) later.add(f.collective);
          }
      for (const plan of plans.get(target) ?? [])
        for (const cap of caps.get(plan.owners.get(source.id + ',' + source.side)) ?? []) later.add(cap);
      const strip = strips.get(source)?.get(target);
      if (strip) first.add(strip.profile);
      const sweep = sweeps.get(source)?.get(target);
      if (sweep) first.add(sweep);
      return [[...first], [...later], [...cones].map((f) => f.part(0)), [...cones].map((f) => f.part(1))];
    },
    material,
    project(s, box, owners, next, work) {
      return projectedSupply(plans.get(s), box, owners, next, sigma, work);
    },
    aperture(s, box, area, owners, work, whole = false, transverse = false) {
      const axis = domain(s)?.axis;
      if (axis === undefined || !box) return;
      const key = JSON.stringify([box, area, [...owners].sort(), transverse]);
      const retain = whole || transverse;
      const prior = retain && collected.get(s);
      if (prior?.key === key) {
        work.reused = (work.reused ?? 0) + 1;
        return prior.value;
      }
      // Keep a single physical integral per receiver. Its endpoint
      // workspace is temporary and independent of spectral binding.
      const stats = {};
      const value = apertureSupply(plans.get(s), axis, box, area, owners, stats, undefined, transverse);
      for (const [name, count] of Object.entries(stats)) work[name] = (work[name] ?? 0) + count;
      if (retain) collected.set(s, { key, value });
      return value;
    },
    lower(id, side, cell, counts) {
      const value = contributions(id, side, cell, counts);
      return (
        value &&
        value.first.map((v, c) =>
          plus(
            plus(plus(v, value.later[c]), value.air[c]),
            plus(plus(value.before[c], value.after[c]), value.additional[c]),
          ),
        )
      );
    },
    through(id, side, cell) {
      const s = receiver(id, side, cell);
      if (!s) return;
      // At an exact physical edge leave ownership to the full field.
      return channels.map(
        ({ reached }) =>
          reached
            .get(s)
            ?.find(({ box }) =>
              box.every(([l, h], j) => j === domain(s).axis || (l < cell[j][0] && h > cell[j][1])),
            )?.depth,
      );
    },
  };
}

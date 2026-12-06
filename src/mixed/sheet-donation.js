// Transfer from the certified bright and possible footprints of a finite
// emitter on one axial Lambertian sheet to a second material. The two
// cosines are integrated together on the actual donor extent.
import { interval as I, add, mul, div, sqrt, beerEnclosure } from '../elementary-interval.js';
import { rectanglePupil } from './sheet-pupil.js';
import { subQ } from '../authored-scalar.js';
import { clippedSheetPower, sheetAirLower } from './sheet-clipped-power.js';
import { regionSheetDonation } from './sheet-donation-region.js';
import { sheetChart } from '../sheet-geometry.js';
import { clearBoxFlight } from './convex-flight-clearance.js';
import { flightFrames, retainFrames, sameFrames } from './flight-frames.js';
import { sameRange, sameBox, snapshot } from './extent-snapshot.js';
const axes = [0, 1, 2],
  zero = () => [0, 0, 0];
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const sq = (q) => [
  Math.max(0, mul(I(Math.max(0, q[0], -q[1])), I(Math.max(0, q[0], -q[1])))[0]),
  mul(I(Math.max(-q[0], q[1])), I(Math.max(-q[0], q[1])))[1],
];
function candidates(room, donor, target, obstacles, work, charts) {
  if (work) work.boxesExamined += obstacles.length;
  return obstacles.filter((o) => {
    if (o.receiver === donor.receiver || o.receiver === target.receiver) return false;
    if (o.receiver !== undefined) {
      const f = charts?.[o.receiver]?.chart ?? sheetChart(room.rectangles[o.receiver]);
      if (
        axes.some((j) => {
          if (f.axisU[j].n || f.axisV[j].n) return false;
          return [-1, 1].some((s) => {
            const k = Number(s < 0);
            const a = BigInt(s) * subQ(donor.qbox[j][k], f.center[j]).n;
            const b = BigInt(s) * subQ(target.qbox[j][k], f.center[j]).n;
            return a >= 0n && b >= 0n && (a > 0n || b > 0n);
          });
        })
      )
        return false;
    }
    if (work) work.hullTests++;
    return !clearBoxFlight(donor.box, target.box, [o]);
  });
}
// Every connector between two contained sheets remains inside their
// common hull. Certify the entire obstacle family once per immutable room
// preparation. Exterior motion then needs no per-pair visibility search.
const families = new WeakMap();
export function prepareExchangeFamily(room, charts, obstacles, resident) {
  if (!resident) return;
  const panels = obstacles.filter((o) => o.receiver !== undefined && !room.rectangles[o.receiver].emission);
  if (!panels.length) return;
  const hull = axes.map((j) => [
    Math.min(...panels.map((o) => o[j][0])),
    Math.max(...panels.map((o) => o[j][1])),
  ]);
  const owners = new Map(),
    signature = [],
    endpoints = new WeakMap();
  for (const o of obstacles) {
    // Use only world separation here. A local frame can exclude the hull
    // even when the original pair test would retain its enclosing box.
    if (clearBoxFlight(hull, hull, [o.slice()])) continue;
    const id = o.receiver;
    if (id !== undefined) owners.set(id, signature.length);
    signature.push([o, o.local, id === undefined ? null : charts[id].chart]);
  }
  const encode = (value) => JSON.stringify(value, (_, v) => (typeof v === 'bigint' ? String(v) : v));
  const key = encode(signature);
  if (resident.key !== key) {
    resident.key = key;
    resident.laws = new Map();
  }
  function endpoint(d) {
    if (endpoints.has(d)) return endpoints.get(d);
    if (
      !owners.has(d.receiver) ||
      !axes.every(
        (j) =>
          hull[j][0] <= d.box[j][0] &&
          d.box[j][1] <= hull[j][1] &&
          d.qbox[j].every((q, k) => !subQ(q, charts[d.receiver].range[j][k]).n),
      )
    )
      return;
    const value = owners.get(d.receiver) + ',' + d.sign;
    endpoints.set(d, value);
    return value;
  }
  families.set(charts, { obstacles, laws: resident.laws, endpoint });
}
export function exchangeScope(charts, obstacles, donor, target) {
  const family = families.get(charts);
  if (!family || family.obstacles !== obstacles) return;
  const source = family.endpoint(donor),
    destination = family.endpoint(target);
  if (source && destination) return { laws: family.laws, address: source + '/' + destination };
}
// Identity locates a candidate only. Recheck the complete family or
// both extents and every surviving stop before sharing the exchange.
const exchanges = new WeakMap();
export function sheetExchangeGeometry(room, donor, target, obstacles, previous, work, charts) {
  const a = donor.axis,
    b = target.axis;
  if (
    a === undefined ||
    b === undefined ||
    donor.receiver === target.receiver ||
    (a === b && donor.sign === target.sign)
  )
    return;
  const donorSign = donor.sign,
    targetSign = target.sign;
  const faceGap = (from, to, axis, side) =>
    BigInt(side) * subQ(to.qbox[axis][Number(side > 0)], from.qbox[axis][0]).n;
  if (faceGap(donor, target, a, donorSign) <= 0n || faceGap(target, donor, b, targetSign) <= 0n) return;
  const family = exchangeScope(charts, obstacles, donor, target);
  const address = family?.address;
  // Every retained operand is a detached geometrical enclosure. This law
  // only uses enclosing obstacle boxes, irrespective of their material.
  const plane = I(donor.qbox[a][0]);
  const fits = (previous) =>
    Boolean(
      previous?.donorBox &&
        previous.a === a &&
        previous.b === b &&
        previous.donorSign === donorSign &&
        previous.sign === targetSign &&
        sameRange(previous.plane, plane) &&
        sameBox(previous.donorBox, donor.box) &&
        sameBox(previous.targetBox, target.box),
    );
  const known = address && family.laws.get(address);
  if (fits(known)) {
    if (work) {
      work.reused++;
      work.familyReuse = (work.familyReuse ?? 0) + 1;
      if (previous !== known) work.sharedGeometry = (work.sharedGeometry ?? 0) + 1;
    }
    return known;
  }
  const walls = candidates(room, donor, target, obstacles, work, charts);
  function matches(g) {
    if (!fits(g)) return false;
    if (g.blocks.length !== walls.length || !walls.every((o, j) => sameBox(o, g.blocks[j]))) return false;
    if (!sameFrames(g.blocks, walls)) return false;
    if (address) family.laws.set(address, g);
    return true;
  }
  if (matches(previous)) {
    if (work) work.reused++;
    return previous;
  }
  const from = room.rectangles?.[donor.receiver],
    to = room.rectangles?.[target.receiver];
  let sides;
  const orientation = donorSign * 2 + targetSign;
  if (from && to) {
    if (!exchanges.has(from)) exchanges.set(from, new WeakMap());
    const targets = exchanges.get(from);
    if (!targets.has(to)) targets.set(to, new Map());
    sides = targets.get(to);
    const shared = sides.get(orientation);
    if (matches(shared)) {
      if (work) {
        work.sharedGeometry = (work.sharedGeometry ?? 0) + 1;
        work.reused++;
      }
      return shared;
    }
  }
  const result = exchangeLaw(a, b, donorSign, targetSign, plane, walls, donor.box, target.box);
  if (address) family.laws.set(address, result);
  if (work) work.built++;
  sides?.set(orientation, result);
  return result;
}

function exchangeLaw(a, b, donorSign, targetSign, plane, walls, source, target) {
  const blocks = walls.map(snapshot),
    donorBox = snapshot(source),
    targetBox = snapshot(target),
    uv = axes.filter((j) => j !== a);
  retainFrames(blocks, walls);
  const height = (cell) => mul(I(donorSign), sub(cell[a], plane));
  // Receiver P to floor Y: X=P+t(Y-P). Possible t must satisfy all three
  // coordinates at once. The projection back to Y is restricted to the
  // finite luminous footprint even for an obstacle at receiver height.
  function shadow(o, P, H, extent) {
    const z = height(o);
    if (z[1] <= 0 || z[0] >= H[1]) return;
    // On a wall touching the donor, retain all positive heights on the
    // wall. A point below the blocker cannot send a blocked segment.
    let t = H[0] > 0 ? sub(I(1), div(z, H)) : [0, sub(I(1), div(I(Math.max(0, z[0])), I(H[1])))[1]];
    t = [Math.max(0, t[0]), Math.min(1, t[1])];
    for (const j of uv) {
      const off = sub(extent[j], P[j]),
        xi = sub(o[j], P[j]);
      const ratio =
        off[0] > 0
          ? div(xi, off)
          : off[1] < 0
            ? div(xi.map((x) => -x).reverse(), off.map((x) => -x).reverse())
            : undefined;
      if (ratio) t = [Math.max(t[0], ratio[0]), Math.min(t[1], ratio[1])];
    }
    if (t[1] < t[0] || t[1] <= 0) return;
    return extent.map((v, j) => {
      if (j === a) return v;
      // In Y = B + (1/t - 1)(B-P) the two occurrences of B
      // increase together. Use the same B extremum in both places.
      const scaleLo = Math.max(0, sub(div(I(1), I(t[1])), I(1))[0]);
      const scaleHi = t[0] > 0 ? sub(div(I(1), I(t[0])), I(1))[1] : Infinity;
      const q = [0, 1].map((e) => {
        const base = I(o[j][e]),
          delta = sub(base, I(P[j][1 - e]));
        const outward = e ? delta[1] > 0 : delta[0] < 0;
        const factor = outward ? scaleHi : scaleLo;
        return Number.isFinite(factor) ? add(base, mul(I(factor), delta))[e] : e ? Infinity : -Infinity;
      });
      return [Math.max(v[0], q[0]), Math.min(v[1], q[1])];
    });
  }
  return {
    get signature() {
      const operands = [a, b, donorSign, targetSign, plane, donorBox, targetBox, blocks];
      const oriented = flightFrames(blocks);
      if (oriented !== blocks) operands.push(oriented.map(o => o.local));
      return JSON.stringify(operands);
    },
    donorBox,
    blocks,
    uv,
    plane,
    a,
    b,
    sign: targetSign,
    donorSign,
    height,
    shadow,
    targetBox,
  };
}
export function bindSheetDonation(g, foot, sigma, color, measures) {
  if (!g || !foot?.lower || !foot.upper) return;
  const { a, b, uv, sign } = g;
  const rows = [foot.lower, foot.upper];
  if (!rows[1].length) return;
  const support = [...rows[1], ...(foot.partial ?? foot.penumbrae ?? [])];
  const extent = axes.map((j) => [
    Math.min(...support.map((t) => t.box[j][0])),
    Math.max(...support.map((t) => t.box[j][1])),
  ]);
  const blocks = g.blocks.filter((o) => !clearBoxFlight(extent, g.targetBox, [o]));
  const work = { lowerRegions: rows[0].length, upperRegions: rows[1].length, shadows: blocks.length };
  function shadows(cell, H, counts) {
    if (counts) counts.shadowProjections = (counts.shadowProjections ?? 0) + blocks.length;
    const masks = blocks
      .map((o) => g.shadow(o, cell, H, extent))
      .filter((m) => m && uv.every((j) => m[j][1] > m[j][0]));
    // Nested projected shadows (e.g. the smaller faces of a closed leg)
    // charge one physical occlusion. Sum partial losses conservatively.
    if (counts) {
      counts.projectedMasks = masks.length;
      counts.maskPairTests = 0;
    }
    return masks.filter(
      (m, i) =>
        !masks.some((n, k) => {
          if (k === i) return false;
          if (counts) counts.maskPairTests++;
          return (
            uv.every((j) => n[j][0] <= m[j][0] && n[j][1] >= m[j][1]) &&
            (k < i || uv.some((j) => n[j][0] < m[j][0] || n[j][1] > m[j][1]))
          );
        }),
    );
  }
  function read(cell, counts) {
    const H = g.height(cell);
    if (H[1] <= 0) return [zero(), zero()];
    if (H[0] <= 0)
      return [zero(), color.map((x, c) => mul(I(x), I(Math.max(...rows[1].map((t) => t.unit[c]))))[1])];
    const unique = shadows(cell, H, counts);
    const pupil = (box) => {
      if (counts) counts.rectangleMeasures = (counts.rectangleMeasures ?? 0) + 1;
      return rectanglePupil(box, a, b, sign, cell, H);
    };
    const out = rows.map((terms, e) => {
      const value = zero();
      for (const t of terms) {
        let mass = pupil(t.box)[e];
        if (!e && mass)
          for (const m of unique) {
            const cut = t.box.map((r, j) =>
              j === a ? r : [Math.max(r[0], m[j][0]), Math.min(r[1], m[j][1])],
            );
            if (!uv.every((j) => cut[j][0] < cut[j][1])) continue;
            if (uv.every((j) => cut[j][0] === t.box[j][0] && cut[j][1] === t.box[j][1])) {
              mass = 0;
              break;
            }
            mass = Math.max(0, sub(I(mass), I(pupil(cut)[1]))[0]);
            if (!mass) break;
          }
        if (!mass) continue;
        const far = !e ? sqrt(t.box.reduce((s, r, j) => add(s, sq(sub(r, cell[j]))), I(0)))[1] : 0;
        for (let c = 0; c < 3; c++) {
          const gain = mul(I(t.unit[c]), I(mass));
          // Displaced room air can only increase transmission. Its longest
          // possible length is the geometric distance to the farthest corner.
          const w = e ? gain : mul(gain, beerEnclosure(mul(I(far), sigma[c])[1]));
          value[c] = Math.max(0, add(I(value[c]), w)[e]);
        }
      }
      return value.map((v, c) => (v && color[c] ? Math.max(0, mul(I(v), I(color[c]))[e]) : 0));
    });
    return out;
  }
  const airLower = sheetAirLower(extent, g.targetBox, sigma);
  const clipped = clippedSheetPower(g, foot, airLower, color, shadows, measures);
  const region = regionSheetDonation(g, foot, blocks, extent, airLower, color, g.targetBox, false);
  const lower = (cell, counts) => {
    const first = clipped.lower(cell, counts);
    if (!region?.active) return first;
    const clean = region.lower(cell);
    return first.map((v, c) => Math.max(v, clean[c]));
  };
  // A downstream optical aperture can provide its continuous material
  // footprint once. Only the returned quadratic moments are read thereafter.
  function onReceiver(box) {
    if (
      !Array.isArray(box) ||
      box.length !== 3 ||
      box.some(
        (r, k) =>
          !Array.isArray(r) ||
          r.length !== 2 ||
          !r.every(Number.isFinite) ||
          r[0] > r[1] ||
          r[0] < g.targetBox[k][0] ||
          r[1] > g.targetBox[k][1],
      )
    )
      return;
    const bound = box.map((r) => r.slice());
    const scoped = regionSheetDonation(
      g,
      foot,
      blocks,
      extent,
      sheetAirLower(extent, bound, sigma),
      color,
      bound,
      true,
    );
    if (!scoped) return;
    return {
      ...scoped,
      range(P) {
        if (P.length !== 3 || P.some((r, k) => r[0] < bound[k][0] || r[1] > bound[k][1] || !(r[0] <= r[1])))
          return;
        return scoped.range(P);
      },
      lower(P) {
        if (P.length !== 3 || P.some((r, k) => r[0] < bound[k][0] || r[1] > bound[k][1] || !(r[0] <= r[1])))
          return;
        return scoped.lower(P);
      },
    };
  }
  return {
    read,
    profile: clipped.landing && {
      box: g.targetBox,
      read: lower,
      landing: clipped.landing,
      send: clipped.send,
    },
    onReceiver,
    work: { ...work, sourceMoments: clipped.entries, region: region?.work },
    lower,
    geometry: g,
    region,
    operands: { foot, blocks, extent, sigma, color },
  };
}

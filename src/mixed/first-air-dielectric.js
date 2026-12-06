// First isotropic scattering from a finite physical aperture. Both the
// directional field and its integrals consume the same illuminated volume.
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
import { finiteAirSheetPower } from './air-sheet-pairs.js';
import { depositedChord } from './air-corridor.js';
import { visibleDeposition } from './visible-deposition.js';
import { sphereSupportDisk } from './sphere-support-disk.js';
import { illuminatedAirCollectors, restrictIlluminatedBeam, visibleVolumes } from './illuminated-air-collector.js';
import { cubeRootUpper } from './volume-collision-response.js';
import { matteMeanLength } from './shared-scattering-budget.js';
import {
  intersectRayHalfspaces as positive,
} from './convex-flight-clearance.js';
import { openIntervals } from './illuminated-diffuse-transfer.js';
const axes = [0, 1, 2],
  one = I(1),
  zero = I(0),
  blank = () => [0, 0, 0];
const neg = (a) => [-a[1], -a[0]],
  sub = (a, b) => add(a, neg(b));
const sq = (a) => {
  const q = [Math.max(0, a[0], -a[1]), Math.max(-a[0], a[1])];
  return mul(q, q);
};
const dot = (a, b) => a.reduce((s, v, j) => add(s, mul(v, b[j])), zero);
const norm2 = (a) => a.reduce((s, v) => add(s, sq(v)), zero);
const plus = (a, b, upper = false) => (a && b ? Math.max(0, add(I(a), I(b))[upper ? 1 : 0]) : a || b || 0);
const times = (a, b, upper = false) => (a && b ? Math.max(0, mul(I(a), I(b))[upper ? 1 : 0]) : 0);
const sumRGB = (a, b, upper = false) => a.map((v, i) => plus(v, b[i], upper));

// Intersect the half-lines a + b*t >= 0 using one endpoint throughout
// t >= 0. An inner span holds for every ray in the family. An outer span
// contains every possible obstacle encounter.
function span(initial, coordinates, limits, outer) {
  return positive(
    initial,
    coordinates.flatMap(([A, B], j) => [
      [sub(A, I(limits[j][0])), B],
      [sub(I(limits[j][1]), A), neg(B)],
    ]),
    outer,
  );
}
function divisor(a, b) {
  return b[0] > 0 ? div(a, b) : b[1] < 0 ? div(neg(a), neg(b)) : undefined;
}

export function flightEnds(P, d, blocks) {
  const ray = P.map((q, j) => [q, d[j]]);
  let possible = Infinity,
    certain = Infinity;
  for (const b of blocks) {
    const hull = span([0, certain], ray, b, true);
    if (!hull) continue;
    if (b.sphere) {
      const delta = b.sphere.centre.map((v, j) => sub(v, P[j]));
      const along = dot(delta, d),
        disc = sub(sq(b.sphere.radius), sub(norm2(delta), sq(along)));
      if (disc[1] < 0) continue;
      const root = sqrt(disc),
        near = sub(along, root),
        far = add(along, root);
      if (far[1] < 0) continue;
      possible = Math.min(possible, Math.max(0, near[0]));
      if (disc[0] > 0 && near[0] > 0) certain = Math.min(certain, near[1]);
      continue;
    }
    const j = b.planeAxis,
      local = b.local;
    if (j !== undefined || local) {
      const coord = local
        ? local.rows.map((row) => [
            dot(
              row,
              P.map((v, k) => sub(v, local.origin[k])),
            ),
            dot(row, d),
          ])
        : ray;
      const axis = local ? 2 : j,
        range = local ? local.limits : b,
        inner = local ? range : b.inner;
      const t = divisor(sub(range[axis], coord[axis][0]), coord[axis][1]);
      if (t) {
        if (t[1] < 0) continue;
        const uv = coord.map(([v, h]) => add(v, mul(t, h)));
        if (uv.some((v, k) => k !== axis && (v[1] < range[k][0] || v[0] > range[k][1]))) continue;
        if (t[0] >= 0 && uv.every((v, k) => k === axis || (v[0] >= inner[k][0] && v[1] <= inner[k][1])))
          certain = Math.min(certain, t[1]);
        possible = Math.min(possible, Math.max(0, t[0]));
        continue;
      }
    }
    possible = Math.min(possible, hull[0]);
  }
  return [possible, certain];
}

function chordUpper(entry, P, d, until, sigma, cap) {
  const { k, polarity, gate, box, end, beam, umbra } = entry.firstScatterSupport;
  const x = mul(I(polarity), sub(P[k], gate)),
    v = mul(I(polarity), d[k]);
  const ray = P.map((q, j) => [q, d[j]]);
  const air = span([0, until], ray, box, true);
  if (!air) return blank();
  const half = span(air, [[x, v]], [[0, end]], true);
  if (!half) return blank();
  const form = ({ sense, slope, base, j }) => [
    mul(I(sense), sub(P[j], add(base, mul(slope, x)))),
    mul(I(sense), sub(d[j], mul(slope, v))),
  ];
  const inside = positive(half, beam.map(form), true);
  if (!inside || !inside.every(Number.isFinite)) return blank();
  const holes = umbra.map((u) => positive(inside, u.map(form), false)).filter(Boolean);
  const hi = blank();
  for (const [l, h] of openIntervals(...inside, holes)) {
    const length = sub(I(h), I(l));
    for (const c of axes) {
      const hit = sub(one, beerEnclosure(Math.max(0, mul(sigma[c], length)[1])))[1];
      // Only the actual segment in the medium is charged. All straight
      // first-arrival rays joining points of this convex medium stay in it.
      const T = entry.firstScatterSupport.inner.every(([lo, hi], j) => P[j][0] >= lo && P[j][1] <= hi)
        ? beerEnclosure(Math.max(0, mul(sigma[c], I(l))[0]))[1]
        : 1;
      hi[c] = plus(hi[c], times(entry.peak[c], times(hit, T, true), true), true);
    }
  }
  return hi.map((v, c) => Math.min(v, cap[c]));
}

function sourceChord(p, P, d, until, sigma) {
  const { k, sign, gate, transverse, domain, lo, hi, origin, slopes, masks } = p;
  const depth = mul(I(sign), sub(P[k], gate)),
    speed = mul(I(sign), d[k]);
  const ray = transverse.map((j) => [
    sub(P[j], mul(slopes[j], sub(depth, I(origin)))),
    sub(d[j], mul(slopes[j], speed)),
  ]);
  const inside = span([0, until], [[depth, speed], ...ray], [[lo, hi], ...domain], false);
  if (!inside) return blank();
  const holes = masks.map((m) => span(inside, ray, m, true)).filter(Boolean);
  const light = blank();
  for (const [a, b] of openIntervals(...inside, holes)) {
    const len = sub(I(b), I(a));
    for (const c of axes) {
      if (!p.floor[c]) continue;
      const hit = Math.max(0, sub(one, beerEnclosure(Math.max(0, mul(sigma[c], len)[0])))[0]);
      const trans = beerEnclosure(mul(sigma[c], I(a))[1])[0];
      light[c] = plus(light[c], times(p.floor[c], times(trans, hit)));
    }
  }
  return light;
}

// Integrate every certainly illuminated portion of the chord across the
// full room, including disconnected intervals after interior occlusion.
function fullBeamChord(beam, P, d, until, sigma) {
  const { k, sign, gate, metric, desired, shadows, airInner, airRange } = beam;
  const x = mul(I(sign), sub(P[k], gate)),
    v = mul(I(sign), d[k]);
  const air = span(
    [0, until],
    P.map((q, j) => [q, d[j]]),
    airInner,
    false,
  );
  if (!air) return blank();
  function edge(p) {
    return [
      sub(mul(I(p.side), P[p.j]), add(I(p.h), mul(I(p.m), x))),
      sub(mul(I(p.side), d[p.j]), mul(I(p.m), v)),
    ];
  }
  const inside = positive(air, [[x, v], ...desired.map(edge)], false);
  if (!inside || !inside.every(Number.isFinite)) return blank();
  const holes = [];
  for (const s of shadows) {
    const range = positive(
      inside,
      [[sub(x, I(s.depth)), v], [sub(I(s.end), x), neg(v)], ...s.edges.map((p) => edge(p).map(neg))],
      true,
    );
    if (range && !range.every(Number.isFinite)) return blank();
    if (range) holes.push({ range, shadow: s });
  }
  const lo = blank();
  function fullyLit(a, b) {
    if (b <= a) return;
    const duration = sub(I(b), I(a)),
      t = mul(I(0.5), add(I(a), I(b)));
    const incoming = mul(I(metric), sub(add(x, mul(v, t)), I(airRange[0])));
    const length = add(t, incoming);
    for (const c of axes) {
      const mass = mul(mul(sigma[c], duration), beerEnclosure(Math.max(0, mul(sigma[c], length)[1])));
      lo[c] = plus(lo[c], times(beam.floor[c], mass[0]));
    }
  }
  // Inside each connected possible shadow, charge each blocker at most
  // its mean blocked length. The source density floor holds pointwise.
  // The total Beer distance majorant is affine along this flight.
  const distance = (t) => add(I(t), mul(I(metric), sub(add(x, mul(v, I(t))), I(airRange[0]))))[1];
  holes.sort((a, b) => a.range[0] - b.range[0]);
  let cursor = inside[0];
  for (let i = 0; i < holes.length; ) {
    const start = holes[i].range[0];
    fullyLit(cursor, start);
    let end = start,
      blocked = zero;
    while (i < holes.length && holes[i].range[0] <= end) {
      const {
        range: [a, b],
        shadow,
      } = holes[i++];
      end = Math.max(end, b);
      const clear = shadow.clearLength?.(x, v, P, d, a, b) ?? 0;
      blocked = add(blocked, sub(sub(I(b), I(a)), I(clear)));
    }
    cursor = end;
    const duration = sub(sub(I(end), I(start)), blocked)[0];
    if (!(duration > 0)) continue;
    const far = I(Math.max(0, distance(start), distance(end)));
    for (const c of axes) {
      const mass = mul(mul(sigma[c], I(duration)), beerEnclosure(mul(sigma[c], far)[1]));
      lo[c] = plus(lo[c], times(beam.floor[c], mass[0]));
    }
  }
  fullyLit(cursor, inside[1]);
  return lo;
}

// Among first-scatter densities of a given mass and peak outside
// the sphere, a concentric shell maximizes its unattenuated collection.
function sphereMeanLength(R, volume) {
  if (!(volume > 0)) return 0;
  const rr = sq(R),
    delta = div(mul(I(3), I(volume)), mul(I(4), pi)),
    rhs = add(mul(rr, R), delta);
  const high = cubeRootUpper(rhs[1]),
    low = div(I(rhs[0]), sq(I(high)))[0];
  const gap = Math.max(0, sub(sq(I(Math.max(R[0], low))), rr)[0]);
  const missing = mul(I(gap), sqrt(I(gap)));
  return Math.max(0, div(mul(I(2), sub(delta, missing)), mul(I(3), rr))[1]);
}

// First-flight shadows and their physical depths depend only on geometry.
export function prepareFirstAirDomains(inputs) {
  return inputs.map(p=>{
    const beam=p.fullBeam && restrictIlluminatedBeam(p.fullBeam);
    const first=p.firstScatterDomain;
    const rows=beam ? illuminatedAirCollectors(beam,first?[first.lo,first.hi]:[]) : [];
    const common=r=>first && r.lo>=first.lo && r.hi<=first.hi;
    return {beam,inside:rows.filter(common),outside:rows.filter(r=>!common(r))};
  });
}
export function firstAirDielectric(inputs, obstacles, medium, domains=prepareFirstAirDomains(inputs)) {
  const entries=inputs.map((p,i)=>domains[i].beam ? {...p,fullBeam:{...domains[i].beam,floor:p.fullBeam.floor}} : p);
  const geometry=entries.map(p=>p.firstScatterDomain).filter(p=>p && p.floor.some(Boolean));
  const families=entries.map((p,i)=>{
    const first=p.firstScatterDomain, full=p.fullBeam;
    const supply=parts=>full?.floor.some(Boolean)?parts.map(row=>({...row,floor:full.floor})):[];
    return [first?.floor.some(Boolean)?[first]:[],supply(domains[i].inside),supply(domains[i].outside)];
  });
  const sigma = axes.map((c) => add(I(medium.scattering[c]), I(medium.absorption[c])));
  const diameter = mul(I(2), sqrt(norm2(medium.half.map(I))))[1];
  const ceiling = entries.reduce((a, p) => sumRGB(a, p.firstCollisionPower[1], true), blank());
  const peak = entries.reduce((a, p) => sumRGB(a, p.peak, true), blank());
  const cap = peak.map((v, c) => times(v, sub(one, beerEnclosure(mul(sigma[c], I(diameter))[1]))[1], true));
  function peakCollection(length) {
    return entries.reduce(
      (sum, entry) =>
        sumRGB(
          sum,
          entry.peak.map((v, c) => {
            if (!v) return 0;
            const L = Math.min(diameter, length(entry.equivalentVolume[c]));
            return times(v, sub(one, beerEnclosure(mul(sigma[c], I(L))[1]))[1], true);
          }),
          true,
        ),
      blank(),
    );
  }
  const projected = peakCollection((V) => matteMeanLength(I(V)));
  const charts = new WeakMap();
  function project(p, box) {
    let cache = charts.get(p.slopes);
    if (!cache) {
      cache = new WeakMap();
      charts.set(p.slopes, cache);
    }
    if (cache.has(box)) return cache.get(box);
    const depth = mul(I(p.sign), sub(box[p.k], p.gate)),
      travel = sub(depth, I(p.origin));
    const projected = axes.map((j) => (j === p.k ? depth : sub(box[j], mul(p.slopes[j], travel))));
    if (box.vertices) {
      for (const j of p.transverse) {
        const values = box.vertices.map((y) =>
          sub(y[j], mul(p.slopes[j], sub(mul(I(p.sign), sub(y[p.k], p.gate)), I(p.origin)))),
        );
        projected[j] = [Math.min(...values.map((x) => x[0])), Math.max(...values.map((x) => x[1]))];
      }
    }
    cache.set(box, projected);
    return projected;
  }
  // The caller certifies the whole open chord is free. Its endpoints can
  // be interval enclosures of exact authored material coordinates.
  function chordLower(P, direction, near, lit = entries.filter(p=>!p.excludesAirRay?.(P,direction))) {
    return lit.reduce((q, p) => {
      const slab = p.firstScatterDomain
        ? sourceChord(p.firstScatterDomain, P, direction, near, sigma)
        : blank();
      const whole = p.fullBeam ? fullBeamChord(p.fullBeam, P, direction, near, sigma) : blank();
      return sumRGB(q, slab.map((v, c) => Math.max(v, whole[c])));
    }, blank());
  }
  function forOwner(index) {
    const blocks = obstacles.filter((_, i) => i !== index);
    function read(P, d) {
      const length = sqrt(norm2(d));
      if (length[0] <= 0) return [blank(), cap];
      const lit=entries.filter(p=>p.power?.some(Boolean)!==false && !p.excludesAirRay?.(P,d));
      if(!lit.length)return [blank(),blank()];
      const direction = d.map((v) => div(v, length)),
        [near, far] = flightEnds(P, direction, blocks);
      const lo = chordLower(P, direction, near, lit);
      const hi = lit.reduce(
        (q, p) => sumRGB(q, chordUpper(p, P, direction, far, sigma, cap), true),
        blank(),
      );
      return [lo, hi.map((v, c) => Math.min(v, cap[c]))];
    }
    function faceFlux(parts, P, n, T) {
      let total = blank();
      for (const p of parts) {
        // A complete illuminated volume behind the interface cannot
        // supply this outward face through a straight gas flight.
        if (dot(n,p.footprint.map((q,j)=>sub(q,P[j])))[1] <= 0) continue;
        for (const v of visibleVolumes(p, P, blocks, project)) {
          const r = v.centre.map((q, j) => sub(q, P[j])),
            height = dot(n, r)[0];
          if (!(height > 0)) continue;
          const family = v.footprint.map((q, j) => sub(q, P[j])),
            h = dot(n, family)[0];
          const D2 = add(norm2(r), v.variance),
            max2 = norm2(family),
            D = sqrt(I(D2[1])),
            maxD = sqrt(max2);
          // T_s(mu)/mu decreases down to T_s(1) at normal incidence.
          // Cauchy on the common volume then bounds E[h_+²/r⁴]
          // by E[h_+]²/E[r⁴] even when the source crosses the horizon.
          const mixed = div(mul(I(T(1)), sq(I(height))), mul(I(D2[1]), I(max2[1])));
          const normal =
            h > 0
              ? div(mul(I(h), I(T(Math.min(1, Math.max(0, div(I(h), maxD)[0]))))), mul(I(D2[1]), D))
              : zero;
          total = sumRGB(
            total,
            p.floor.map((s, c) => {
              const kernel = Math.max(
                mul(mixed, beerEnclosure(mul(sigma[c], add(maxD, v.incomingMax))[1]))[0],
                mul(normal, beerEnclosure(mul(sigma[c], add(D, v.incoming))[1]))[0],
              );
              return times(s, mul(div(mul(v.volume, sigma[c]), pi), I(kernel))[0]);
            }),
          );
        }
      }
      return total;
    }
    function collect(P, n, T) {
      return families.reduce((sum, options) => {
        const [a, b, extra] = options.map((parts) => faceFlux(parts, P, n, T));
        return sumRGB(
          sum,
          sumRGB(
            extra,
            a.map((v, c) => Math.max(v, b[c])),
          ),
        );
      }, blank());
    }
    function atSheet(sheet,side){
      if(![1,-1].includes(side))return;
      const cuts=entries.map(p=>p.compartmentAtSheet?.(sheet,side));
      const sources=families.map((v,i)=>cuts[i]?.dark?[[],[],[]]:v);
      const result=finiteAirSheetPower(sheet,side,sources,sigma,blocks,project);
      if(!result)return;
      const high=entries.reduce((sum,p,i)=>sumRGB(sum,p.firstCollisionPower[1].map((m,c)=>
        Math.min(times(.5,m,true),cuts[i]?.power[c]??Infinity)),true),blank());
      return {...result,bounds:[result.power,high],cuts};
    }
    function sphere(C, R) {
      const box = C.map((x) => add(x, [-R[1], R[1]])),
        lo = blank(),
        projectedDisk = blank(),
        projectedAny = blank(),
        terms = [];
      const clipped = sphereSupportDisk(C, R, blocks),
        supportPower = blank();
      function sphereFlux(p) {
        let best = blank(),
          bestVolume = 0,
          support = blank(),
          disk = blank(),
          any = blank();
        // The plane through the centre perpendicular to the aperture normal
        // defines its near hemisphere. A tangent ball in that half admits
        // lines even when the full body's bounding box touches a screen.
        const rho = mul(I(0.5), I(R[0]))[0];
        const near = C.map((q, j) => (j === p.k ? sub(q, mul(I(p.sign), sub(I(R[0]), I(rho)))) : q));
        const candidates = [
          [C, R, box],
          [near, I(rho), near.map((q) => add(q, [-rho, rho]))],
        ];
        if (clipped) candidates.push([C, I(clipped.radius), clipped.target]);
        for (const [centre, radius, target] of candidates) {
          let total = blank(),
            flat = blank(),
            volume = 0;
          for (const v of visibleVolumes(p, target, blocks, project)) {
            const D2 = add(norm2(v.centre.map((q, j) => sub(q, centre[j]))), v.variance);
            if (!(D2[1] > sq(radius)[1])) continue;
            const D = sqrt(I(D2[1])),
              r = div(sq(radius), I(D2[1]));
            // The physical cap fraction and the Beer factor are positive,
            // decreasing and convex in the squared source distance.
            const fraction = div(r, mul(I(2), add(one, sqrt(sub(one, r)))));
            const mass = mul(mul(I(4), pi), mul(v.volume, fraction));
            const power = p.floor.map((s, c) =>
              times(s, mul(mul(sigma[c], mass), beerEnclosure(mul(sigma[c], add(D, v.incoming))[1]))[0]),
            );
            {
              const area = mul(pi, mul(v.volume, r));
              flat = sumRGB(
                flat,
                p.floor.map((s, c) =>
                  times(s, mul(mul(sigma[c], area), beerEnclosure(mul(sigma[c], add(D, v.incoming))[1]))[0]),
                ),
              );
            }
            total = sumRGB(total, power);
            volume = plus(volume, v.volume[0]);
          }
          if (target === clipped?.target) support = flat;
          else {
            if (centre === C) disk = flat;
            any = any.map((v, c) => Math.max(v, flat[c]));
          }
          if (total[0] > best[0]) bestVolume = volume;
          best = best.map((q, c) => Math.max(q, total[c]));
        }
        return { power: best, volume: bestVolume, disk, any, support };
      }
      for (const [i, options] of families.entries()) {
        const measures = options.map((parts) =>
          parts.reduce(
            (sum, p) => {
              const q = sphereFlux(p);
              return {
                power: sumRGB(sum.power, q.power),
                volume: plus(sum.volume, q.volume),
                disk: sumRGB(sum.disk, q.disk),
                any: sumRGB(sum.any, q.any),
                support: sumRGB(sum.support, q.support),
              };
            },
            { power: blank(), volume: 0, disk: blank(), any: blank(), support: blank() },
          ),
        );
        const power = sumRGB(
          measures[2].power,
          measures[0].power.map((v, c) => Math.max(v, measures[1].power[c])),
        );
        for (const c of axes) {
          lo[c] = plus(lo[c], power[c]);
          supportPower[c] = plus(
            supportPower[c],
            plus(measures[2].support[c], Math.max(measures[0].support[c], measures[1].support[c])),
          );
          projectedAny[c] = plus(
            projectedAny[c],
            plus(measures[2].any[c], Math.max(measures[0].any[c], measures[1].any[c])),
          );
          projectedDisk[c] = plus(
            projectedDisk[c],
            plus(measures[2].disk[c], Math.max(measures[0].disk[c], measures[1].disk[c])),
          );
        }
        terms.push({ source: i, power, measures });
      }
      const measure = mul(mul(I(4), sq(pi)), sq(R));
      const average = peakCollection((V) => sphereMeanLength(R, V));
      return {
        bounds: [lo, average.map((v, c) => Math.min(ceiling[c], times(v, measure[1], true)))],
        terms,
        projectedDisk,
        projectedAny,
        ...(clipped && { supportDisk: { radius: clipped.radius, power: supportPower } }),
      };
    }
    return { read, collect, atSheet, upper: () => projected, sphere };
  }
  const consumers=new Map();
  function receiver(owner=-1) {
    if(!consumers.has(owner)) consumers.set(owner,forOwner(owner));
    return consumers.get(owner);
  }
  function radiance(position,direction,owner=-1) {
    if(![position,direction].every(v=>v?.length===3 && v.every(Number.isFinite)))return;
    const scale=Math.max(...direction.map(Math.abs));
    if(!scale)return;
    const d=direction.map(v=>add(I(v/scale),zero));
    const length=sqrt(norm2(d));
    return receiver(owner).read(position.map(I),d.map(v=>div(v,length)));
  }
  return {
    forOwner:receiver,
    radiance,
    chordLower,
    outsideDepositions() {
      return geometry.filter(s=>s.redistribution).map(s=>visibleDeposition(s,obstacles,medium));
    },
    repeatedChord(p,q,length) {
      return geometry.reduce((sum,source)=>source.redistribution
        ? sumRGB(sum,depositedChord(source,p,q,length,medium.scattering,sigma))
        : sum,blank());
    },
    cap,
    donors: geometry.map((p) => ({ domain: p.domain, depth: [p.lo, p.hi], shadows: p.masks.length })),
    fullVolumes: families.map(([, inside, outside]) =>
      [...inside, ...outside].map((p) => ({
        depth: [p.lo, p.hi],
        shadows: p.masks.length,
        volume: p.volume,
      })),
    ),
  };
}

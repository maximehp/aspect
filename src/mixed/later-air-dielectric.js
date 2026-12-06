// Scattering in room air whose previous history contains a material,
// volume or specular event. Integrate the light from real lit sheets
// along the final air chord and into both finite dielectric bodies.
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
import { exact, addQ, subQ } from '../authored-scalar.js';
import { donorAirCone } from './donor-air-cone.js';
import { matteAirHeight } from './matte-air-height.js';
import { clearMoments } from './illuminated-air-mass.js';
import {
  possibleFlightOrigin,
  possibleFlightOrigins,
  intersectRayHalfspaces,
} from './convex-flight-clearance.js';
import { flightEnds } from './first-air-dielectric.js';
import { airCaptureBudget } from './radial-capture-budget.js';
import { sphereSupportDisk } from './sphere-support-disk.js';
const axes = [0, 1, 2],
  zero = I(0),
  one = I(1),
  neg = (q) => [-q[1], -q[0]],
  sub = (a, b) => add(a, neg(b));
const sq = (q) => {
  const v = [Math.max(0, q[0], -q[1]), Math.max(-q[0], q[1])];
  return mul(v, v);
};
const dot = (a, b) => axes.reduce((v, j) => add(v, mul(a[j], b[j])), zero),
  norm = (a) => a.reduce((v, q) => add(v, sq(q)), zero);
const blank = () => [0, 0, 0],
  plus = (a, b, e = 0) => (a && b ? Math.max(0, add(I(a), I(b))[e]) : a || b);
function intersection(P, d, box, limit, outer) {
  return intersectRayHalfspaces(
    [0, limit],
    axes.flatMap((j) => [
      [sub(P[j], I(box[j][0])), d[j]],
      [sub(I(box[j][1]), P[j]), neg(d[j])],
    ]),
    outer,
  );
}
function lowerBeer(sigma, length) {
  return beerEnclosure(Math.max(0, mul(sigma, length)[1]))[0];
}
// The first blocker along the material normal changes only at the
// transverse edges of an authored obstacle. Join neighbouring spans
// sharing the same ceiling before constructing the angular measure.
function freeColumns(domain, limits, l, h) {
  const active = limits.filter(
    (q) => q.h < h && q.uv.every(([a, b], j) => a < domain[j][1] && b > domain[j][0]),
  );
  const cuts = (span, ends) =>
    [...new Set([...span, ...ends.filter((x) => x > span[0] && x < span[1])])].sort((a, b) => a - b);
  const x = cuts(
      domain[0],
      active.flatMap((q) => q.uv[0]),
    ),
    result = [];
  let previous = new Map();
  for (let i = 1; i < x.length; i++) {
    const column = active.filter((q) => q.uv[0][0] < x[i] && q.uv[0][1] > x[i - 1]);
    const z = cuts(
        domain[1],
        column.flatMap((q) => q.uv[1]),
      ),
      spans = [];
    for (let j = 1; j < z.length; j++) {
      const roof = Math.min(
        h,
        ...column.filter((q) => q.uv[1][0] < z[j] && q.uv[1][1] > z[j - 1]).map((q) => q.h),
      );
      if (roof <= l) continue;
      const last = spans.at(-1);
      if (last && last.h === roof && last.z[1] === z[j - 1]) last.z[1] = z[j];
      else spans.push({ h: roof, z: [z[j - 1], z[j]] });
    }
    const next = new Map();
    for (const q of spans) {
      const key = q.z.toString() + ',' + q.h,
        old = previous.get(key);
      const part = old ?? { domain: [[x[i - 1], x[i]], q.z], h: q.h };
      if (old) old.domain[0][1] = x[i];
      else result.push(part);
      next.set(key, part);
    }
    previous = next;
  }
  return result;
}
export function laterAirDielectric(
  sides,
  weights,
  lamps,
  ingress,
  blocks,
  medium,
  shell,
  oblique,
  owner = {},
) {
  // Retain only the last preparation's physical material apertures.
  // Arbitrary subsequent observations never populate this store.
  const previous = owner.airCollections;
  const current = { ids: new Map(), next: previous?.next ?? 0, columns: new Map(), measures: new Map() };
  function identity(parts) {
    const key = JSON.stringify(parts);
    let id = current.ids.get(key);
    if (id === undefined) {
      id = previous?.ids.get(key) ?? current.next++;
      current.ids.set(key, id);
    }
    return id;
  }
  const work = { columnsBuilt: 0, columnsReused: 0, constructed: 0, reused: 0, terms: 0 };
  const sigma = axes.map((c) => add(I(medium.absorption[c]), I(medium.scattering[c])));
  const extinction = identity(sigma);
  const obstacleIds = new Map(blocks.map((b) => [b, identity([b, b.local])]));
  const air = medium.center.map((q, j) => [
    subQ(exact(q), exact(medium.half[j])),
    addQ(exact(q), exact(medium.half[j])),
  ]);
  const outer = air.map(([l, h], j) => [
    Math.max(I(l)[0], I(shell[j][0])[0]),
    Math.min(I(h)[1], I(shell[j][1])[1]),
  ]);
  const inner = air.map(([l, h], j) => [
    Math.max(I(l)[1], I(shell[j][0])[1]),
    Math.min(I(h)[0], I(shell[j][1])[0]),
  ]);
  const diameter = sqrt(norm(outer.map((q) => sub(I(q[1]), I(q[0])))));
  const peak = axes.map((c) =>
    lamps.reduce((v, l, i) => {
      if (!medium.scattering[c] || !weights[i][c]) return v;
      const M =
        ingress.perLamp[i].firstScatter?.coupledCommon[c] ??
        Math.max(l.peak[c].previousCommon, ingress.perLamp[i].common[c]);
      const q = l.mirroredVolume[c],
        bound = add(I(q), mul(sub(one, I(q)), I(M)));
      return plus(v, mul(mul(I(weights[i][c]), div(I(medium.scattering[c]), sigma[c])), bound)[1], 1);
    }, 0),
  );
  const ceiling = (length) =>
    peak.map((p, c) => (p ? mul(I(p), sub(one, I(lowerBeer(sigma[c], length))))[1] : 0));
  const cap = ceiling(diameter),
    columns = [],
    donors = [];
  for (const s of sides.filter((s) => s.within && !s.law)) {
    for (const [i, { t }] of s.lamps.entries()) {
      if (!weights[i].some(Boolean) || !t.lit.length) continue;
      const k = t.d.axis,
        sign = t.d.sign,
        plane = s.geom.origin[k],
        uv = axes.filter((j) => j !== k);
      const oriented = (v) => mul(I(sign), sub(v, plane));
      for (const row of t.lit) {
        const footprint = uv.map((j) => [
          Math.max(inner[j][0], row.box[j][0]),
          Math.min(inner[j][1], row.box[j][1]),
        ]);
        if (footprint.some((q) => q[1] <= q[0])) continue;
        const light = row.unit.map(
          (v, c) => mul(mul(I(v), I(weights[i][c])), div(I(medium.scattering[c]), mul(I(4), pi)))[0],
        );
        if (!light.some((v) => v > 0)) continue;
        if (oblique)
          donors.push({
            id: s.id,
            k,
            sign,
            uv,
            plane,
            planeQ: t.d.qbox[k][0],
            light,
            box: axes.map((j) => (j === k ? plane : footprint[uv.indexOf(j)])),
          });
        const range = oriented(inner[k]),
          l = Math.max(0, oriented(I(inner[k][sign > 0 ? 0 : 1]))[1]);
        const top = oriented(I(inner[k][sign > 0 ? 1 : 0]))[0];
        if (range[1] <= 0 || top <= l) continue;
        const limits = blocks.flatMap((b) => {
          if (b.receiver === s.id) return [];
          const depth = oriented(b[k]);
          return depth[1] > 0 && depth[0] < top ? [{ h: depth[0], uv: uv.map((j) => b[j]) }] : [];
        });
        for (const { domain, h } of freeColumns(footprint, limits, l, top)) {
          const shape = identity([k, sign, plane, domain, l, h]);
          let column = current.columns.get(shape) ?? previous?.columns.get(shape);
          if (column) work.columnsReused++;
          else {
            const widths = domain.map((q) => sub(I(q[1]), I(q[0]))),
              profile = matteAirHeight(...widths);
            const moments = profile?.heightRange(l, h);
            if (!moments) continue;
            const depth = (x) => add(plane, mul(I(sign), I(x)));
            const box = axes.map((j) =>
              j === k ? [depth(sign > 0 ? l : h)[0], depth(sign > 0 ? h : l)[1]] : domain[uv.indexOf(j)],
            );
            const core = box.map((q, j) =>
              j === k ? [depth(sign > 0 ? l : h)[1], depth(sign > 0 ? h : l)[0]] : q,
            );
            const diagonal = norm(widths);
            column = {
              shape,
              k,
              sign,
              plane,
              l,
              h,
              domain,
              uv,
              box,
              core,
              profile,
              moments,
              diagonal,
            };
            work.columnsBuilt++;
          }
          current.columns.set(shape, column);
          columns.push({ ...column, id: s.id, light });
        }
      }
    }
  }
  if (columns.length) owner.airCollections = current;
  const cone = oblique ? donorAirCone(donors, blocks, shell, inner, sigma) : undefined;
  const volume = outer.reduce((v, q) => mul(v, sub(I(q[1]), I(q[0]))), one)[1];
  const capture = (R, solid) =>
    airCaptureBudget(R, volume, peak, sigma, medium, ingress.afterPrimaryAbsorption ?? ingress.upper, solid);
  function forOwner(index) {
    const obstacles = blocks.filter((_, i) => i !== index);
    function read(P, d) {
      const len = sqrt(norm(d));
      if (len[0] <= 0) return [blank(), cap];
      const v = d.map((q) => div(q, len)),
        [near, far] = flightEnds(P, v, obstacles);
      const airSpan = intersection(P, v, outer, far, true);
      if (!airSpan) return [blank(), blank()];
      const hi = ceiling(sub(I(airSpan[1]), I(airSpan[0]))),
        lo = blank();
      for (const s of columns) {
        const interval = intersection(P, v, s.core, near, false);
        if (!interval) continue;
        const [a, b] = interval;
        if (!(b > a)) continue;
        const speed = mul(I(s.sign), v[s.k]),
          start = mul(I(s.sign), sub(P[s.k], s.plane));
        const h0 = add(start, mul(speed, I(a))),
          h1 = add(start, mul(speed, I(b)));
        const low = speed[0] > 0 ? h0 : h1,
          high = speed[0] > 0 ? h1 : h0;
        const highDepth = Math.min(s.h, Math.max(h0[1], h1[1]));
        let mass = mul(sub(I(b), I(a)), s.profile.omega(I(highDepth)))[0];
        if (speed[0] > 0 || speed[1] < 0) {
          const hMin = Math.max(s.l, low[1]),
            hMax = Math.min(s.h, high[0]);
          if (hMax > hMin)
            mass = Math.max(mass, div(s.profile.mass(hMin, hMax), speed[0] > 0 ? speed : neg(speed))[0]);
        }
        const distance = add(I(b), sqrt(add(s.diagonal, sq(I(highDepth)))));
        for (const c of axes)
          if (s.light[c] > 0)
            lo[c] = plus(lo[c], mul(I(s.light[c]), mul(I(mass), I(lowerBeer(sigma[c], distance))))[0]);
      }
      if (cone) {
        const light = cone.chord(P, v, intersection(P, v, inner, near, false));
        return [lo.map((x, c) => Math.max(x, light[c])), hi];
      }
      return [lo, hi];
    }
    function columnMeasure(s, target, centre, n, radius, receiver) {
      const terms = [];
      const oriented = (q) => mul(I(s.sign), sub(q, s.plane));
      const end = oriented(target[s.k]),
        admitted = obstacles.filter((b) => {
          if (b.receiver === s.id && end[0] > 0) return false;
          if (
            axes.some(
              (j) =>
                Math.max(s.box[j][1], target[j][1]) < b[j][0] ||
                Math.min(s.box[j][0], target[j][0]) > b[j][1],
            )
          )
            return false;
          for (const [i, j] of s.uv.entries()) {
            if (
              (s.domain[i][1] <= b[j][0] && target[j][1] < b[j][0]) ||
              (s.domain[i][0] >= b[j][1] && target[j][0] > b[j][1])
            )
              return false;
          }
          return true;
        });
      // Only geometry in the common hull can change this measure.
      // Keep incidence and attenuation separate from Fresnel and light.
      const key =
        receiver !== undefined &&
        JSON.stringify([
          s.shape,
          receiver,
          extinction,
          admitted.map((b) => [obstacleIds.get(b), target.ballSupports?.get(b)]).sort(([a], [b]) => a - b),
        ]);
      const saved = key && (current.measures.get(key) ?? previous?.measures.get(key));
      if (saved) {
        if (!current.measures.has(key)) work.terms += saved.length;
        current.measures.set(key, saved);
        work.reused++;
        return saved;
      }
      const candidates = admitted.flatMap((b) => {
        const q = possibleFlightOrigin(s.box, target, b, s.k);
        return q ? oriented(q) : [];
      });
      const levels = [...new Set([s.l, s.h, ...candidates.filter((v) => v > s.l && v < s.h)])].sort(
        (a, b) => a - b,
      );
      for (let i = 1; i < levels.length; i++) {
        const l = levels[i - 1],
          h = levels[i];
        const box = s.box.map((q, j) => (j === s.k ? add(s.plane, mul(I(s.sign), [l, h])) : q));
        const r = box.map((v, j) => sub(v, centre[j]));
        const H = radius ? 1 : dot(n, r)[0];
        if (H <= 0) continue;
        const masks = admitted.flatMap((b) => {
          const depth = oriented(b[s.k]);
          if ((h <= depth[0] && end[1] < depth[0]) || (l >= depth[1] && end[0] > depth[1])) return [];
          const r = possibleFlightOrigins(box, target, b, s.uv);
          return r ? [r] : [];
        });
        const m = clearMoments(s.domain, masks);
        if (m.area[0] <= 0) continue;
        const z = l === s.l && h === s.h ? s.moments : s.profile.heightRange(l, h);
        if (!z) continue;
        const delta = mul(I(s.sign), sub(s.plane, centre[s.k]));
        let d2 = add(sq(delta), add(z.second, mul(I(2), mul(delta, z.mean))));
        for (const [i, j] of s.uv.entries()) {
          const v = div(m.first[i], m.area),
            w = div(m.second[i], m.area);
          d2 = add(d2, sub(add(w, sq(centre[j])), mul(I(2), mul(centre[j], v))));
        }
        if (!(d2[1] > 0)) continue;
        const cosine = radius ? undefined : Math.min(1, div(I(H), sqrt(norm(r)))[0]);
        const weight = radius
          ? div(mul(pi, sq(I(radius))), I(d2[1]))
          : div(I(H), mul(pi, mul(I(d2[1]), sqrt(I(d2[1])))));
        const length = add(sqrt(add(s.diagonal, z.second)), sqrt(I(d2[1])));
        const mass = mul(weight, mul(m.area, z.mass));
        terms.push({ cosine, mass: sigma.map((v) => Math.max(0, mul(mass, I(lowerBeer(v, length)))[0])) });
      }
      if (key) {
        current.measures.set(key, terms);
        work.constructed++;
        work.terms += terms.length;
      }
      return terms;
    }
    function collectVolume(target, centre, n, T, radius, glassRadius, prepared = false) {
      const receiver = prepared ? identity([target, centre, n, radius]) : undefined;
      const power = blank();
      for (const s of columns) {
        for (const term of columnMeasure(s, target, centre, n, radius, receiver)) {
          const gain = radius ? 1 : T(term.cosine);
          for (const c of axes)
            if (s.light[c] > 0 && term.mass[c] > 0 && gain > 0)
              power[c] = plus(power[c], Math.max(0, mul(I(s.light[c]), mul(I(gain), I(term.mass[c])))[0]));
        }
      }
      if (cone) {
        const light = cone.collect(centre, target, n, T, radius, glassRadius, obstacles);
        return power.map((x, c) => Math.max(x, light[c]));
      }
      return power;
    }
    function sphere(C, R, prepared = false) {
      const whole = C.map((q) => add(q, [-R[1], R[1]])),
        disk = collectVolume(whole, C, undefined, undefined, R[0], R, prepared);
      const pupil = sphereSupportDisk(C, R, blocks),
        p = pupil ? collectVolume(pupil.target, C, undefined, undefined, pupil.radius, R, prepared) : blank();
      const measure = mul(I(4), mul(sq(pi), sq(R))),
        budget = capture(R, true);
      return {
        bounds: [
          disk.map((v, c) => Math.max(v, p[c])),
          cap.map((x, c) => Math.min(budget.upper[c], x ? mul(measure, I(x))[1] : 0)),
        ],
        budget,
        projectedDisk: disk,
        projectedAny: disk,
        ...(pupil && { supportDisk: { radius: pupil.radius, power: p } }),
      };
    }
    return {
      read,
      collect: (P, n, T) => collectVolume(P, P, n, T),
      upper: () => cap,
      sphere: (C, R) => sphere(C, R),
      captureBudget: (C, R) => capture(R, false),
      prepareFace: (P, n, T) => collectVolume(P, P, n, T, undefined, undefined, true),
      prepareSphere: (C, R) => sphere(C, R, true),
    };
  }
  return {
    forOwner,
    work,
    fullVolumes: cone && { donors: cone.donors, predicates: cone.predicates },
    cap,
    donors: columns.map((s) => ({
      id: s.id,
      heights: [s.l, s.h],
      area: s.domain,
      light: s.light,
      mass: s.moments.mass,
    })),
  };
}

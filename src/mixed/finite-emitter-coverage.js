import { parallelSheetUmbra } from './parallel-sheet-umbra.js';
import { interval as I, add, mul, div } from '../elementary-interval.js';
import { subQ } from '../authored-scalar.js';
import { exactBoxGeometry } from '../rounded-box.js';
import { halfplaneMass } from './finite-source-halfplane.js';
import { shadowMoments, jointShadowMoments, translatedExposure, unionSpans } from './penumbra-moments.js';
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const asInterval = (v) => (Array.isArray(v) ? v : I(v));
const zero = [0, 0],
  one = [1, 1],
  unknown = [0, 1];

// Point membership in the physical shadow inequalities, prepared once for
// the full finite emitter. Endpoints include every incident interval.
function shadowIndex(rectangles) {
  const edges = [...new Set(rectangles.flatMap((r) => r[0]))].sort((a, b) => a - b);
  function ranges(l, h) {
    const result = [];
    for (const [, v] of rectangles
      .filter(([u]) => u[0] <= l && u[1] >= h)
      .sort((a, b) => a[1][0] - b[1][0])) {
      const prev = result.at(-1);
      if (prev && prev[1] >= v[0]) prev[1] = Math.max(prev[1], v[1]);
      else result.push(v.slice());
    }
    return result;
  }
  const at = edges.map((x) => ranges(x, x)),
    between = edges.slice(1).map((x, i) => ranges(edges[i], x));
  return (x, w, entire) => {
    let l = 0,
      h = edges.length;
    while (l < h) {
      const k = (l + h) >> 1;
      if (edges[k] < x) l = k + 1;
      else h = k;
    }
    const row = edges[l] === x ? at[l] : between[l - 1];
    if (!row) return false;
    l = 0;
    h = row.length;
    while (l < h) {
      const k = (l + h) >> 1;
      if (row[k][1] < w[0]) l = k + 1;
      else h = k;
    }
    return l < row.length && (entire ? row[l][0] <= w[0] && row[l][1] >= w[1] : row[l][0] <= w[1]);
  };
}
// Project a physical vertex q into an affine inequality in the two source
// coordinates. All three coefficients are affine in the receiving depth.
function projectedSource(emitter, support, patch, gateSign, faceSign, size) {
  const { x, y, plane } = support,
    sk = I(gateSign),
    sy = I(faceSign),
    base = I(patch[x][0]);
  const h = mul(sy, sub(emitter.centre[y], plane));
  if (mul(sy, sub(emitter.box[y], plane))[0] <= 0) return;
  const E = [emitter.chart.axisU, emitter.chart.axisV].map((v) => v.map(I));
  const tilt = E.map((d) => div(mul(sy, d[y]), h));
  const cone = div(mul(sk, sub(patch[x], emitter.box[x])), mul(sy, sub(emitter.box[y], plane)));
  function site(q) {
    const height = mul(sy, sub(q[y], plane));
    if (height[0] <= 0) return;
    const d = mul(sk, sub(base, q[x]));
    const c = [
      sub(mul(d, h), mul(mul(sk, sub(base, emitter.centre[x])), height)),
      ...E.map((v) => add(mul(mul(sy, v[y]), d), mul(mul(sk, v[x]), height))),
    ];
    const m = [mul(sk, sub(h, height)), ...E.map((v) => mul(sk, mul(sy, v[y])))];
    const ends = patch[x].map((u) => div(mul(sk, sub(I(u), q[x])), height));
    return {
      ends,
      c,
      m,
      read(delta) {
        const [a, b, c2] = c.map((v, i) => add(v, mul(m[i], delta)));
        return halfplaneMass(a, [b, c2], tilt);
      },
    };
  }
  function edges(points) {
    const unique = new Map(points.map((p) => [[...p[x], ...p[y]].join(','), p]));
    const sites = [...unique.values()].map(site);
    if (!sites.every(Boolean)) return;
    return [0, 1].map((e) =>
      sites.filter(
        (a) =>
          !sites.some(
            (b) => a !== b && a.ends.every((v, i) => (e ? v[1] < b.ends[i][0] : v[0] > b.ends[i][1])),
          ),
      ),
    );
  }
  function band(points) {
    const sides = edges(points);
    if (!sides) return;
    size.slopedEdges += sides.reduce((v, group) => v + group.length, 0);
    const span = (u, outer) => {
      const delta = sub(asInterval(u), base);
      const [low, high] = sides.map((ss, k) => {
        const a = ss.map((v) => v.read(delta)),
          op = k ? Math.max : Math.min;
        return [op(...a.map((v) => v[0])), op(...a.map((v) => v[1]))];
      });
      return outer ? [low[0], high[1]] : [low[1], high[0]];
    };
    return { span, sides };
  }
  // Each authored straight edge pulls back to a linear form on the actual
  // emitter. Its coefficients are affine in two receiving coordinates.
  function sheetMass(sheet) {
    const k = sheet.normal;
    if (!sheet.axial || k === undefined) return;
    const g = sheet.centre[k],
      depth = sub(g, emitter.box[k]);
    if (depth[0] <= 0 && depth[1] >= 0) return;
    const s = I(depth[0] > 0 ? 1 : -1);
    size.rectangularScreens++;
    const dz = mul(s, sub(g, emitter.centre[k]));
    const pairs = [0, 1, 2]
      .filter((j) => j !== k)
      .map((j) =>
        sheet.qbox[j].map((q) => {
          const edge = I(q),
            offset = mul(s, sub(emitter.centre[j], edge)),
            along = E.map((v) => mul(s, v[j])),
            normal = E.map((v) => mul(s, v[k]));
          return (p, d) => {
            const a = sub(asInterval(p[j]), edge),
              intercept = add(mul(dz, a), mul(d, offset));
            return halfplaneMass(
              intercept,
              along.map((v, i) => sub(mul(d, v), mul(normal[i], a))),
              tilt,
            );
          };
        }),
      );
    return (p, rank) => {
      const d = sub(asInterval(p[k]), g),
        h = mul(s, d);
      if (h[1] < 0) return zero;
      if (h[0] <= 0) return unknown;
      let lower = 1,
        upper = 1;
      let transverse,
        fullLength = true;
      for (const [i, [start, end]] of pairs.entries()) {
        const l = start(p, d);
        if (l[1] === 0) return zero;
        const r = end(p, d);
        if (l[1] <= r[0]) return zero;
        if (l[0] === 1 && r[1] === 0) continue;
        const j = i < k ? i : i + 1;
        if (j === support.z) fullLength = false;
        else transverse = [l, r];
        const width = sub(l, r);
        upper = Math.min(upper, width[1]);
        lower = Math.max(0, sub(I(lower), sub(I(1), I(Math.max(0, width[0]))))[0]);
      }
      // On an x-plane the hit height varies as 1/slope. On a y-plane
      // its x coordinate varies linearly with slope. If the other axis
      // admits the entire source, both edges use the blade's same CDF.
      const aligned = k === x ? gateSign === s[0] : k === y && faceSign === -s[0];
      if (rank && aligned && fullLength && transverse) {
        const [l, r] = transverse;
        const complement = (q) => [Math.max(0, sub(one, q)[0]), Math.min(1, sub(one, q)[1])];
        rank.edges = (k === x ? faceSign : gateSign) > 0 ? [r, l] : [complement(l), complement(r)];
      }
      return [lower, upper];
    };
  }
  function moments(bands, joint, ...args) {
    return joint
      ? jointShadowMoments(
          bands.map((b) => b.sides),
          base,
          tilt,
          ...args,
        )
      : shadowMoments(bands[0].sides, base, tilt, ...args);
  }
  return { cone, band, sheetMass, moments, exposure: (groups) => translatedExposure(groups, base, tilt) };
}
// In world space, A is the emitter displacement from the
// centre and V the receiving displacement. The quadratic discriminant
// retains the small V coordinates even when the emitter is hundreds of
// metres away. The shadow of a convex body from a point is convex.
function sphereEclipse(shape, emitter) {
  if (!shape || shape.material?.kind !== 'dielectric' || !shape.halfSize.every((v) => v === shape.radius))
    return;
  const { center, halfSize, radius } = exactBoxGeometry(shape);
  if (halfSize.some((v) => subQ(v, radius).n)) return;
  const C = center.map(I),
    r = I(radius),
    r2 = mul(r, r);
  const dot = (a, b) => a.reduce((s, x, i) => add(s, mul(x, b[i])), I(0));
  const local = (p) => p.map((v, i) => sub(v, C[i]));
  const points = emitter.points.map(local);
  const all = [0, 1, 2].map((j) => [
    Math.min(...points.map((p) => p[j][0])),
    Math.max(...points.map((p) => p[j][1])),
  ]);
  const pencil = (a) => ({ a, a2: dot(a, a) });
  const full = pencil(all),
    tips = points.map(pencil);
  if (full.a2[0] <= r2[1]) return;
  return (p) => {
    const v = local(p.map(asInterval)),
      v2 = dot(v, v);
    if (v2[1] < r2[0]) return one;
    function classify({ a, a2 }) {
      const av = dot(a, v),
        first = sub(a2, av),
        last = sub(v2, av);
      if (v2[0] >= r2[1] && (first[1] < 0 || last[1] < 0)) return zero;
      const delta = add(mul(av, av), sub(mul(r2, sub(a2, mul(I(2), av))), mul(sub(a2, r2), v2)));
      if (delta[1] < 0) return zero;
      if (delta[0] > 0 && first[0] > 0 && last[0] > 0) return one;
      return unknown;
    }
    const test = classify(full);
    if (test !== unknown) return test;
    return tips.every((tip) => classify(tip) === one) ? one : unknown;
  };
}
export function finiteEmitterCoverage(support, bodies, patch, emitter, gateSign, faceSign, exactPlane) {
  if (!support) return;
  const { x, y, z, shear, common, outer, dark } = support;
  const distance = mul(I(gateSign), sub(patch[x], emitter.box[x]));
  const size = {
    slopedEdges: 0,
    rectangularScreens: 0,
    sphereScreens: 0,
    roundedBands: 0,
    maxSupportError: 0,
  };
  const source = projectedSource(emitter, support, patch, gateSign, faceSign, size);
  const gateBand = source?.sheetMass(support.gate),
    possible = [],
    bodiesInOpening = [],
    edges = [],
    opaque = shadowIndex(dark);
  for (const body of bodies) {
    const d = mul(I(gateSign), sub(patch[x], body.box[x]));
    if (d[1] <= 0 || d[0] >= distance[1]) continue;
    if (
      source &&
      body.sh &&
      BigInt(faceSign) * subQ(body.sh.qbox[y][faceSign > 0 ? 1 : 0], exactPlane).n <= 0n
    )
      continue;
    const r = support.cover(body);
    if (!r.every((v, i) => v[0] <= outer[i][1] && v[1] >= outer[i][0])) continue;
    bodiesInOpening.push({ r, body });
    const section = source && body.profile?.j === y && body.profile.pencilSection(source.cone, faceSign);
    const inner = section && source.band(section.inner),
      wide = section && source.band(section.outer);
    if (!inner || !wide) {
      const screen = body.sh ? source?.sheetMass(body.sh) : sphereEclipse(body.rounded, emitter);
      if (screen) {
        if (!body.sh) size.sphereScreens++;
        edges.push({ r, screen });
        continue;
      }
      possible.push(r);
      continue;
    }
    // At every transverse material point the complete axial core is solid.
    // Project both axial ends across the entire enclosing cross-section.
    const points = body.profile.outerPoints();
    const ends = section.axial.map((v) =>
      points.map((p) => support.project(p.map((q, i) => (i === z ? v : q)))),
    );
    const wSolid = ends.every((row) => row.every(Boolean))
      ? [Math.max(...ends[0].map((p) => p[1][1])), Math.min(...ends[1].map((p) => p[1][0]))]
      : [Infinity, -Infinity];
    size.roundedBands++;
    size.maxSupportError = Math.max(size.maxSupportError, section.err);
    edges.push({ r, wSolid, inner, wide, depth: body.box[x] });
  }
  const uncertain = shadowIndex(possible);
  const cuts = [...new Set(edges.flatMap((e) => e.r[0]))].sort((a, b) => a - b);
  const at = cuts.map((x) => edges.filter((e) => x >= e.r[0][0] && x <= e.r[0][1]));
  const between = cuts.slice(1).map((x, i) => edges.filter((e) => cuts[i] >= e.r[0][0] && x <= e.r[0][1]));
  function candidates(u) {
    let a = 0,
      b = cuts.length;
    while (a < b) {
      const i = (a + b) >> 1;
      if (cuts[i] < u) a = i + 1;
      else b = i;
    }
    return (cuts[a] === u ? at[a] : between[a - 1]) ?? [];
  }
  function read(p) {
    const u = p[x],
      w = sub(I(p[z]), mul(I(shear), I(u)));
    if (u < outer[0][0] || u > outer[0][1] || w[1] < outer[1][0] || w[0] > outer[1][1] || opaque(u, w, true))
      return zero;
    const longitudinal = w[0] >= common[1][0] && w[1] <= common[1][1];
    const open = longitudinal && u >= common[0][0] && u <= common[0][1];
    return evaluate(p, u, I(u), w, open, !uncertain(u, w, false), candidates(u));
  }
  function evaluate(p, u, uRange, w, open, clear, active) {
    const frame = {};
    const gate = open ? one : (gateBand?.(p, frame) ?? unknown);
    let lower = clear ? (frame.edges ? 1 : gate[0]) : 0,
      upper = gate[1];
    // Every transverse edge tests the same source slope. Its cumulative
    // cosine mass maps that edge to a coordinate on one unit interval.
    const possible = [],
      certain = [];
    if (frame.edges) {
      const [l, h] = frame.edges;
      possible.push([0, l[1]], [h[0], 1]);
      certain.push([0, l[0]], [h[1], 1]);
    }
    for (const { r, wSolid, inner, wide, screen } of active) {
      if (uRange[1] < r[0][0] || uRange[0] > r[0][1] || w[0] > r[1][1] || w[1] < r[1][0]) continue;
      if (screen) {
        const rank = {};
        const cover = screen(p, rank);
        if (cover[0] === 1) return zero;
        if (rank.edges) {
          const [l, h] = rank.edges;
          possible.push([l[0], h[1]]);
          certain.push([l[1], h[0]]);
          continue;
        }
        if (cover[1] > 0) lower = Math.max(0, sub(I(lower), I(cover[1]))[0]);
        upper = Math.min(upper, sub(I(1), I(cover[0]))[1]);
        continue;
      }
      if (lower > 0) possible.push(wide.span(u, true));
      if (uRange[0] >= r[0][0] && uRange[1] <= r[0][1] && w[0] >= wSolid[0] && w[1] <= wSolid[1]) {
        certain.push(inner.span(u, false));
      }
    }
    for (const span of unionSpans(possible))
      lower = Math.max(0, sub(I(lower), sub(I(span[1]), I(span[0])))[0]);
    let remaining = 1;
    for (const [l, h] of unionSpans(certain)) {
      if (l === 0 && h === 1) return zero;
      remaining = sub(I(remaining), sub(I(h), I(l)))[1];
    }
    return [lower, Math.min(upper, remaining)];
  }
  read.clearDomain = {
    // Every non-band owner is excluded separately in world and sheared
    // coordinates. A band only needs its outer section for this lower law.
    sweptStops: () =>
      bodiesInOpening
        .filter(({ r }) => !edges.some((e) => e.r === r && e.wide))
        .map(({ r, body }) => ({ r, world: support.cover(body, true)[1] })),
    sweptExposure: (range) => {
      const active = edges.filter((e) => e.wide && range[0] < e.r[0][1] && range[1] > e.r[0][0]);
      if (
        !active.length ||
        active.some(
          (e) =>
            mul(I(gateSign), sub(range, e.depth))[0] <= 0 ||
            mul(I(gateSign), sub(e.depth, emitter.box[x]))[0] <= 0,
        )
      )
        return;
      return source.exposure(active.map((e) => e.wide.sides));
    },
    roundedSupports: () => edges.filter((e) => e.inner).map((e) => ({ r: e.r, solid: e.wSolid })),
    illuminatedMoments(p) {
      const cell = [p[x], sub(p[z], mul(I(shear), p[x]))];
      const misses = (r) => cell.some(([l, h], j) => l > r[j][1] || h < r[j][0]);
      // dark is a sufficient eclipse test on the same blade cores.
      // Their complete shadow is already inside the two band inequalities,
      // including the fully covered interval between opposite penumbrae.
      if (!cell.every(([l, h], j) => l >= common[j][0] && h <= common[j][1]) || !possible.every(misses))
        return;
      const active = edges.filter((e) => !misses(e.r) && (!e.screen || e.screen(p)[1] > 0));
      if (
        !active.length ||
        active.some(
          (e) =>
            !e.inner ||
            cell[1][0] < e.wSolid[0] ||
            cell[1][1] > e.wSolid[1] ||
            mul(I(gateSign), sub(p[x], e.depth))[0] <= 0 ||
            mul(I(gateSign), sub(e.depth, emitter.box[x]))[0] <= 0,
        )
      )
        return;
      const joint = active.some((e, i) =>
        active.slice(i + 1).some((f) => e.r[0][0] <= f.r[0][1] && e.r[0][1] >= f.r[0][0]),
      );
      return (origin, whole, end) => {
        let visible = whole,
          tilt = 0;
        const bands = active.map((e) => (end ? e.inner : e.wide));
        for (const group of joint ? [bands] : bands.map((b) => [b])) {
          const q = source.moments(group, joint, p[x], origin, whole, !end);
          if (!q) return;
          visible = visible.map((v, i) => sub(v, q.blocked[i]));
          tilt = Math.max(tilt, q.tilt);
        }
        const weight = end ? add(one, I(tilt)) : sub(one, I(tilt));
        if (weight[0] < 0) return;
        return visible.map((v) => mul(v, weight));
      };
    },
    x,
    z,
    shear,
    longitudinalSlope:
      (emitter.centre[z][0] - support.gate.centre[z][0]) / (emitter.centre[y][0] - support.gate.centre[y][0]),
    common,
    parallelCores: () =>
      bodiesInOpening
        .map(({ body }) => parallelSheetUmbra(body.sh, emitter, y, exactPlane, faceSign, x, z))
        .filter(Boolean),
    physicalMasks: () => [
      ...bodiesInOpening.map(({ r, body }) => ({ r, world: support.cover(body, true)[1] })),
      ...dark.map((r) => ({ r })),
    ],
    masks: [...possible, ...edges.map((e) => e.r), ...dark],
  };
  // A receiver pulled back through another optical interface can have
  // nonrepresentable coordinates. Test its entire enclosing rectangle.
  read.range = (p) => {
    const cell = [p[x], sub(p[z], mul(I(shear), p[x]))];
    const misses = (r) => cell.some(([l, h], k) => h < r[k][0] || l > r[k][1]);
    const inside = (r) => cell.every(([l, h], k) => l >= r[k][0] && h <= r[k][1]);
    if (misses(outer) || dark.some(inside)) return zero;
    const open = inside(common),
      clear = possible.every(misses);
    if (open && clear && edges.every((e) => misses(e.r))) return one;
    return evaluate(p, cell[0], cell[0], cell[1], open, clear, edges);
  };
  read.size = { ...size, physicalEvents: cuts.length, unresolvedScreens: possible.length };
  return read;
}

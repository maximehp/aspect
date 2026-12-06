// Marginalize the two-plane cosine law across the real lit footprint.
// At fixed transverse position the second coordinate has a squared-Cauchy
// law. Its extrema are prepared over each physical visibility interval.
import { interval as I, add, mul, div, sqrt, angle, beerEnclosure, pi } from '../elementary-interval.js';
import { sheetChart } from '../sheet-geometry.js';
import { addQ, subQ, absQ, exact, roundedNumber } from '../authored-scalar.js';
import { openIntervals } from './illuminated-diffuse-transfer.js';
const axes = [0, 1, 2],
  zero = () => [0, 0, 0];
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const squared = (r) => {
  const l = Math.max(0, r[0], -r[1]),
    h = Math.max(r[1], -r[0]);
  return [Math.max(0, mul(I(l), I(l))[0]), mul(I(h), I(h))[1]];
};
const join = (a, b, e) => (a && b ? Math.max(0, add(I(a), I(b))[e]) : a || b);
const term = (a, b, e) => (a && b ? Math.max(0, mul(I(a), I(b))[e]) : 0);
const clip = (a, b) => [Math.max(a[0], b[0]), Math.min(a[1], b[1])];
function gaps(room, donor, target, obstacles) {
  const a = donor.axis,
    uv = axes.filter((k) => k !== a),
    order = donor.sign > 0 ? [donor, target] : [target, donor];
  const slabs = obstacles.filter((o) => {
    if (
      o.receiver === donor.receiver ||
      o.receiver === target.receiver ||
      o[a][1] <= order[0].box[a][0] ||
      o[a][0] >= order[1].box[a][1]
    )
      return false;
    if (o.receiver === undefined) return true;
    const c = sheetChart(room.rectangles[o.receiver]);
    const width = addQ(absQ(c.axisU[a]), absQ(c.axisV[a]));
    if (
      subQ(addQ(c.center[a], width), order[0].qbox[a][0]).n <= 0n ||
      subQ(subQ(c.center[a], width), order[1].qbox[a][0]).n >= 0n
    )
      return false;
    return !uv.some(
      (j) =>
        !c.axisU[j].n &&
        !c.axisV[j].n &&
        [-1, 1].some((sign) => {
          const t = sign > 0 ? 0 : 1;
          const s = [donor, target].map((d) => BigInt(sign) * subQ(d.qbox[j][t], c.center[j]).n);
          return s.every((n) => n >= 0n) && s.some((n) => n > 0n);
        }),
    );
  });
  const tight = (q) => {
    const v = roundedNumber(q);
    return subQ(q, exact(v)).n ? I(q) : I(v);
  };
  const shadows = slabs.map((o) => {
    if (o.receiver === undefined) return o;
    const c = sheetChart(room.rectangles[o.receiver]);
    return axes.map((j) => {
      const w = addQ(absQ(c.axisU[j]), absQ(c.axisV[j]));
      return [tight(subQ(c.center[j], w))[0], tight(addQ(c.center[j], w))[1]];
    });
  });
  const clear = (blocking, j) =>
    openIntervals(
      -Infinity,
      Infinity,
      blocking.map((o) => o[j]),
    );
  const wide = uv.flatMap((j) => clear(shadows, j).map((span) => [{ j, span }]));
  const corridors = wide.slice();
  // A physical side that closes one axis may lie wholly beyond the
  // other. Condition on real side edges to retain the resulting aperture.
  for (const j of uv) {
    const k = uv.find((i) => i !== j);
    const cut = [...new Set([-Infinity, Infinity, ...shadows.flatMap((o) => o[j])])].sort((a, b) => a - b);
    for (let i = 1; i < cut.length; i++) {
      const span = [cut[i - 1], cut[i]];
      if (span[1] <= target.box[j][0] || span[0] >= target.box[j][1]) continue;
      const inSlab = shadows.filter((o) => o[j][0] < span[1] && o[j][1] > span[0]);
      if (!inSlab.length || inSlab.length === slabs.length) continue;
      for (const gap of clear(inSlab, k)) {
        if (gap[1] <= target.box[k][0] || gap[0] >= target.box[k][1]) continue;
        const limits = [
          { j, span },
          { j: k, span: gap },
        ].sort((a, b) => a.j - b.j);
        if (
          corridors.some((rect) =>
            rect.every((r) => {
              const edge = limits.find((g) => g.j === r.j).span;
              return edge[0] >= r.span[0] && edge[1] <= r.span[1];
            }),
          )
        )
          continue;
        corridors.push(limits);
      }
    }
  }
  return corridors;
}
// Twice the primitive centred at zero. A difference divided by pi is
// the conditional probability, with scale sqrt(h² + (u−x)²).
function depthPrimitive(t) {
  return add(angle(t), div(t, add(I(1), squared(t))));
}
function depthMass(lo, hi, position, scale) {
  const v = div(sub(I(hi), position), scale),
    u = div(sub(I(lo), position), scale);
  return div(sub(depthPrimitive(v), depthPrimitive(u)), pi);
}
function extremalDepth(lo, hi, positions, scales, e) {
  if (!e)
    return Math.max(
      0,
      Math.min(...positions.flatMap((p) => scales.map((s) => depthMass(lo, hi, I(p), I(s))[0]))),
    );
  const mid = mul(I(0.5), add(I(lo), I(hi))),
    clamp = (p) => Math.max(positions[0], Math.min(positions[1], p));
  const center = mid.map(clamp),
    candidates = scales.map(I);
  let a, b;
  if (center[1] <= lo) {
    a = sub(I(lo), center);
    b = sub(I(hi), center);
  } else if (center[0] >= hi) {
    a = sub(center, I(hi));
    b = sub(center, I(lo));
  }
  if (a) {
    const geometric = sqrt(mul(a, b)),
      critical = sqrt(mul(geometric, add(add(a, b), geometric)));
    const peak = clip(critical, scales);
    if (peak[0] <= peak[1]) candidates.push(peak);
  } else if (center[0] < lo || center[1] > hi) {
    return Math.min(1, Math.max(0, depthMass(lo, hi, center, scales)[1]));
  }
  return Math.min(1, Math.max(0, ...candidates.map((scale) => depthMass(lo, hi, center, scale)[1])));
}
// Integrate the nested superlevel sets of the same longitudinal exposure.
// The complement intervals remove cosine mass once from the common hull.
function weightedUpper(parts, position, scales) {
  const cache = new Map();
  function probability(lo, hi, e) {
    const key = [lo, hi, e].join(',');
    if (!cache.has(key)) cache.set(key, extremalDepth(lo, hi, position, scales, e));
    return cache.get(key);
  }
  return axes.map((c) => {
    const levels = [...new Set([0, ...parts.map((q) => q.weight[c])])].sort((a, b) => a - b);
    let total = 0;
    for (let i = 1; i < levels.length; i++) {
      const intervals = parts
        .filter((q) => q.weight[c] >= levels[i])
        .map((q) => q.span)
        .sort((a, b) => a[0] - b[0]);
      const lo = intervals[0][0],
        hi = intervals.at(-1)[1];
      let mass = probability(lo, hi, 1);
      for (let j = 1; j < intervals.length; j++) {
        const left = intervals[j - 1][1],
          right = intervals[j][0];
        if (right > left) mass = Math.max(0, sub(I(mass), I(probability(left, right, 0)))[1]);
      }
      const price = sub(I(levels[i]), I(levels[i - 1]))[1];
      total = join(total, term(mass, price, 1), 1);
    }
    return total;
  });
}
function transverse(d, h2) {
  return div(d, sqrt(add(h2, squared(d))));
}
export function parallelDiffuseSupply(room, donor, target, footprint, obstacles, sigma) {
  if (!footprint || donor.axis !== target.axis || donor.sign === target.sign) return;
  const h = mul(I(donor.sign), I(subQ(target.qbox[donor.axis][0], donor.qbox[donor.axis][0])));
  if (h[0] <= 0) return;
  const { x, z } = footprint,
    h2 = squared(h);
  function prepare(rows, e, corridor) {
    const cell = target.box.map((v) => v.slice());
    for (const { j, span } of corridor ?? []) {
      cell[j] = clip(cell[j], span);
      if (cell[j][0] >= cell[j][1]) return;
    }
    const weights = new Map();
    for (const row of rows) {
      const box = row.box.map((v) => v.slice());
      for (const { j, span } of corridor ?? []) box[j] = clip(box[j], span);
      if (box[x][0] >= box[x][1] || box[z][0] >= box[z][1]) continue;
      const sx = sqrt(add(h2, squared(sub(box[x], cell[x]))));
      const distance = sqrt(add(squared(sx), squared(sub(box[z], cell[z]))));
      const [lo, hi] = box[z];
      // For a fixed scale the mass decreases away from the interval
      // midpoint. Outside the interval its scale derivative has a single
      // zero, a maximum. Thus the lower is attained at an endpoint of both
      // ranges. For the upper use monotonicity of the CDF at each edge.
      const longitudinal = extremalDepth(lo, hi, cell[z], sx, e);
      if (!longitudinal) continue;
      const key = box[x].join(',');
      const band = weights.get(key) ?? { range: box[x], rgb: zero(), parts: [], sx };
      const weight = zero();
      weights.set(key, band);
      for (const c of axes) {
        const tau = mul(sigma[c], distance);
        const beer = beerEnclosure(Math.max(0, tau[1 - e]))[e];
        weight[c] = term(term(target.color[c], row.unit[c], e), beer, e);
        const k = term(weight[c], longitudinal, e);
        band.rgb[c] = join(band.rgb[c], k, e);
      }
      if (e) band.parts.push({ span: box[z], weight });
    }
    const bands = [...weights.values()];
    if (!bands.length) return;
    if (e)
      for (const b of bands) {
        if (b.parts.length > 1) {
          const cap = weightedUpper(b.parts, cell[z], b.sx);
          b.rgb = b.rgb.map((v, c) => Math.min(v, cap[c]));
        }
        delete b.parts;
        delete b.sx;
      }
    const ends = [...new Set(bands.flatMap((b) => b.range))].sort((a, b) => a - b);
    for (const b of bands) b.index = b.range.map((v) => ends.indexOf(v));
    function integral(p, point) {
      const cuts = ends.map((u) => transverse(sub(I(u), p), h2)),
        total = zero();
      for (const b of bands) {
        const [i, j] = b.index;
        let F = Math.max(0, Math.min(1, mul(I(0.5), sub(cuts[j], cuts[i]))[e]));
        if (!point && b.uniform !== undefined) F = e ? Math.min(F, b.uniform) : Math.max(F, b.uniform);
        for (const c of axes) total[c] = join(total[c], term(b.rgb[c], F, e), e);
      }
      return total;
    }
    for (const b of bands) {
      const [a, v] = b.range;
      const mid = mul(I(0.5), add(I(a), I(v)));
      const clamp = (p) => Math.max(cell[x][0], Math.min(cell[x][1], p));
      const extremum = e ? [[clamp(mid[0]), clamp(mid[1])]] : cell[x].map(I);
      const values = extremum.map(
        (p) => mul(I(0.5), sub(transverse(sub(I(v), p), h2), transverse(sub(I(a), p), h2)))[e],
      );
      b.uniform = Math.min(1, Math.max(0, e ? Math.max(...values) : Math.min(...values)));
    }
    return {
      corridor,
      bands: bands.length,
      edges: ends.length,
      read: (r) => integral(r[x], r[x][0] === r[x][1]),
    };
  }
  const cleared = gaps(room, donor, target, obstacles)
    .map((c) => prepare(footprint.lower, 0, c))
    .filter(Boolean);
  const possible = footprint.upper && prepare(footprint.upper, 1);
  const emptyUpper = footprint.upper?.length === 0 || (!possible && footprint.upper);
  return {
    expression: {
      corridors: cleared.length,
      bands: cleared.reduce((s, c) => s + c.bands, 0),
      edges: cleared.reduce((s, c) => s + c.edges, 0),
      upperBands: possible?.bands ?? 0,
      upperEdges: possible?.edges ?? 0,
    },
    read(cell) {
      const lo = zero();
      for (const op of cleared) {
        if (!op.corridor.every(({ j, span }) => cell[j][0] > span[0] && cell[j][1] < span[1])) continue;
        const v = op.read(cell);
        for (const c of axes) lo[c] = Math.max(lo[c], v[c]);
      }
      return [lo, possible?.read(cell) ?? (emptyUpper ? zero() : [Infinity, Infinity, Infinity])];
    },
  };
}

// Settle two-flight visibility on the complete receiving footprint. The
// remaining dark/uncertain part makes no claim on the positive minorant.
import { interval as I, add, mul, div, sqrt, pi } from '../elementary-interval.js';
import { rectanglePupil } from './sheet-pupil.js';
import { openIntervals } from './illuminated-diffuse-transfer.js';
const axes = [0, 1, 2],
  zero = () => [0, 0, 0];
const sub = (a, b) => add(a, [-b[1], -b[0]]),
  sq = (q) => mul(q, q);
export function regionSheetDonation(g, foot, blocks, extent, airLower, color, cell, withUpper) {
  const { a, b, uv, sign } = g,
    [x, z] = uv,
    H = g.height(cell);
  if (H[1] <= 0) return;
  const masks = blocks
    .map((o) => g.shadow(o, cell, H, extent))
    .filter((m) => m && uv.every((j) => m[j][1] > m[j][0]));
  const origin = cell.map(([l, h]) => I(l + (h - l) / 2));
  // A single projected measure at the material-space centre bounds its
  // pushforward everywhere in this receiver. The displacement bound is
  // relative to the distance to the same luminous rectangle.
  const anchor = origin.map((q, j) => (j === b ? g.targetBox[b] : q)),
    h0 = g.height(anchor);
  const distance = (U, V) =>
    sqrt(
      U.reduce((v, r, j) => {
        const d = sub(r, V[j]),
          near = Math.max(0, d[0], -d[1]),
          far = Math.max(d[1], -d[0]);
        return add(v, [Math.max(0, sq(I(near))[0]), sq(I(far))[1]]);
      }, I(0)),
    );
  const delta = distance(anchor, cell)[1],
    coef = [zero(), zero()],
    cap = color.map((v, c) => mul(I(v), I(Math.max(...foot.upper.map((t) => t.unit[c]))))[1]);
  const h0power = a === b ? sq(h0) : h0;
  let finiteUpper = withUpper && h0power[0] > 0,
    anchorMeasures = 0;
  function addAnchor(box, unit, e) {
    if (!(h0power[0] > 0)) return;
    const near = distance(box, e ? cell : anchor)[0];
    if (!(near > 0)) {
      if (e) finiteUpper = false;
      return;
    }
    const stretch = add(I(1), div(I(delta), I(near))),
      r4 = sq(sq(stretch));
    const pupil = rectanglePupil(box, a, b, sign, anchor, h0);
    anchorMeasures++;
    const scaled = div(e ? mul(pupil, r4) : div(pupil, r4), h0power);
    const beer = e ? undefined : airLower(box);
    for (const c of axes) {
      const weight = mul(mul(I(unit[c]), I(color[c])), scaled);
      const atten = e ? weight : mul(weight, beer[c]);
      coef[e][c] = Math.max(0, add(I(coef[e][c]), atten)[e]);
    }
  }
  const sum = axes.map(() => ({ mass: I(0), first: axes.map(() => I(0)), second: I(0) }));
  const plane = g.targetBox[b][Number(sign > 0)],
    work = { projected: blocks.length, masks: masks.length, overlaps: 0, spans: 0 };
  for (const row of foot.lower) {
    const rect = row.box.map((r) => r.slice());
    if (a !== b) {
      if (sign > 0) rect[b][0] = Math.max(plane, rect[b][0]);
      else rect[b][1] = Math.min(plane, rect[b][1]);
    }
    if (uv.some((j) => rect[j][0] >= rect[j][1])) continue;
    const overlap = masks.filter((m) => uv.every((j) => m[j][1] > rect[j][0] && m[j][0] < rect[j][1]));
    work.overlaps += overlap.length;
    // Only actual mask and aperture endpoints enter this area primitive.
    const knots = [
      ...new Set([
        ...rect[x],
        ...overlap.flatMap((m) => m[x]).filter((q) => q > rect[x][0] && q < rect[x][1]),
      ]),
    ].sort((l, h) => l - h);
    for (let j = 1; j < knots.length; j++) {
      const l = knots[j - 1],
        h = knots[j];
      const gaps = openIntervals(
        ...rect[z],
        overlap.filter((m) => m[x][0] < h && m[x][1] > l).map((m) => m[z]),
      );
      for (const gap of gaps) {
        const box = rect.map((r, k) => (k === x ? [l, h] : k === z ? gap : r));
        const widths = box.map(([l, h], j) => (j === a ? I(0) : sub(I(h), I(l))));
        const mid = box.map(([l, h], j) => (j === a ? g.plane : mul(I(0.5), add(I(l), I(h)))));
        const depth = a === b ? I(1) : mul(I(sign), sub(mid[b], I(plane)));
        if (depth[0] <= 0) continue;
        work.spans++;
        addAnchor(box, row.unit, 0);
        const mass = mul(depth, mul(widths[x], widths[z]));
        const variance = widths.map((w) => div(sq(w), I(12)));
        const centre = mid.map((m, j) => sub(m, origin[j]));
        const shift = a === b ? I(0) : div(mul(I(sign), variance[b]), depth);
        // Under linear height weighting, the second moment about the
        // rectangle midpoint is unchanged in every coordinate.
        const second = centre.reduce(
          (v, s, j) => add(v, add(sq(s), variance[j])),
          mul(I(2), mul(centre[b], shift)),
        );
        centre[b] = add(centre[b], shift);
        for (const c of axes) {
          const m = mul(mass, I(row.unit[c])),
            s = sum[c];
          s.mass = add(s.mass, m);
          s.second = add(s.second, mul(m, second));
          for (const j of axes) s.first[j] = add(s.first[j], mul(m, centre[j]));
        }
      }
    }
  }
  const moments = sum.map((s, c) =>
    s.mass[0] > 0 && color[c] > 0
      ? {
          mass: div(mul(I(color[c]), s.mass), pi)[0],
          first: s.first.map((q) => div(q, s.mass)),
          second: div(s.second, s.mass),
        }
      : undefined,
  );
  const beer = airLower(extent);
  for (const c of axes) if (moments[c]) moments[c].mass = mul(I(moments[c].mass), beer[c])[0];
  if (withUpper) for (const r of foot.upper) addAnchor(r.box, r.unit, 1);
  work.anchorMeasures = anchorMeasures;
  function range(P) {
    const h = g.height(P);
    if (h[1] <= 0) return [zero(), zero()];
    const H = [Math.max(0, h[0]), h[1]],
      factor = a === b ? sq(H) : H;
    return [
      coef[0].map((v) => Math.max(0, mul(I(v), factor)[0])),
      cap.map((v, c) => (finiteUpper ? Math.min(v, Math.max(0, mul(I(coef[1][c]), factor)[1])) : v)),
    ];
  }
  return {
    work,
    range,
    active: moments.some(Boolean),
    lower(P) {
      const h = g.height(P);
      if (h[0] <= 0) return zero();
      const scale = a === b ? sq(h) : h,
        off = P.map((q, j) => sub(q, origin[j]));
      const anchorLower = range(P)[0];
      return moments.map((t, c) => {
        if (!t) return 0;
        const r2 = off.reduce((s, q, j) => add(s, sub(sq(q), mul(I(2), mul(q, t.first[j])))), t.second)[1];
        if (!(r2 > 0)) return 0;
        return Math.max(anchorLower[c], div(mul(scale, I(t.mass)), sq(I(r2)))[0]);
      });
    },
  };
}

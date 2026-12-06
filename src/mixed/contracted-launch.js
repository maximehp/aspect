// Let A be a point of a planar launch, X any launch point and Y a
// recipient. A+t(X-A) is blocked only if it equals B+lambda(B-Y)
// for some point B of a stop and lambda>=0. Each coordinate supplies
// two inequalities r*t >= a+b*lambda. Eliminate lambda with opposite
// signs. The resulting ratios certify a common clear fraction for the
// entire recipient extent. No root search, direction samples or depth grid.
import { interval as I, add, mul, div, sqrt, beerEnclosure } from '../elementary-interval.js';
import { flightFrames } from './flight-frames.js';
import { possibleFlightEnd } from './convex-flight-clearance.js';
const axes = [0, 1, 2],
  one = I(1),
  zero = I(0);
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const far = (a, b) => {
  const d = sub(a, b);
  return mul(d, d)[1];
};
// All stops see the same six launch slopes. Equal support coordinates
// induce exactly the same constraint, including the signed intercept.
function launchConstraints(source, A) {
  const axesRows = axes.flatMap((j) =>
    [0, 1].map((e) => {
      const s = I(e ? -1 : 1),
        r = mul(s, sub(I(source[j][1 - e]), A[j]));
      const rows = new Map();
      return (stop) => {
        const x = stop[j][e];
        if (!rows.has(x)) {
          const edge = I(x);
          const a = mul(s, sub(edge, A[j]));
          rows.set(x, { j, s, edge, a, r, gap: sub(r, a) });
        }
        return rows.get(x);
      };
    }),
  );
  const dot = (v, p) => axes.reduce((t, j) => add(t, mul(v[j], p[j])), zero);
  return (stop) => {
    const rows = axesRows.map((row) => row(stop));
    if (!stop.local) return rows;
    // In a detached authored coordinate w, a hit also requires
    // w(X-A) >= edge-w(A) + lambda*(edge-w(Y)). Its chord parameter
    // is the same one used by all world faces, even for a thin sheet.
    const { origin, rows: basis, limits } = stop.local;
    for (const k of axes)
      for (const sign of [1, -1]) {
        const v = basis[k].map((t) => mul(I(sign), t));
        const edge = add(dot(v, origin), I(sign * limits[k][+(sign < 0)]));
        const a = sub(edge, dot(v, A)),
          r = dot(
            v,
            source.map((q, j) => sub(q, A[j])),
          );
        rows.push({ j: -1 - k, a, r, gap: sub(r, a), slope: (p) => sub(edge, dot(v, p)) });
      }
    return rows;
  };
}
export function stopInequalities(source, A, stop) {
  return launchConstraints(source, A)(stop);
}
// Eliminate the common nonnegative chord parameter once for every
// signed edge. For each feasible hit r >= a + b*lambda. The lower
// endpoint of b is sufficient, even for a whole recipient aperture.
// A positive slope limits lambda above. A negative one limits it below.
// Each surviving inequality then excludes one side of the launch.
function retainOpening(cut, rows, work) {
  let lo = 0,
    hi = Infinity;
  for (const { row, b } of rows) {
    const slope = b[0],
      gap = row.gap;
    if (slope >= 0 && gap[1] < 0) return;
    if (slope > 0) hi = Math.min(hi, div(gap, I(slope))[1]);
    if (slope < 0 && gap[1] < 0) lo = Math.max(lo, div(gap, I(slope))[0]);
    if (lo > hi) return;
  }
  let best = 0,
    chosen;
  for (const { row, b } of rows) {
    if (row.slope) continue; // Only world faces directly cut one axis.
    const j = row.j,
      [l, h] = cut.box[j];
    if (!(l < h)) continue;
    const t = b[0] < 0 ? hi : lo;
    if (!Number.isFinite(t)) continue;
    const offset = add(row.a, mul(I(b[0]), I(t)))[0],
      positive = row.s[0] > 0;
    const edge = positive ? add(cut.anchor[j], I(offset))[0] : sub(cut.anchor[j], I(offset))[1];
    const bounds = positive ? [l, Math.min(h, edge)] : [Math.max(l, edge), h];
    const fraction = (bounds[1] - bounds[0]) / (h - l);
    if (fraction > best) {
      best = fraction;
      chosen = { j, bounds };
    }
  }
  if (work) work.chordCuts = (work.chordCuts ?? 0) + 1;
  if (chosen) cut.box[chosen.j] = chosen.bounds;
  else cut.box = undefined;
}
export function clearFraction(stops, cell, work, cut) {
  let t = 1;
  for (const stop of stops) {
    if (work) work.stopTests = (work.stopTests ?? 0) + 1;
    if (stop.mask && !stop.mask.every((r, j) => r[1] >= cell[j][0] && r[0] <= cell[j][1])) continue;
    let clear = 0;
    const pos = [],
      neg = [],
      rows = [];
    const admit = (a, r) => {
      if (a[0] > 0) clear = Math.max(clear, r[1] > 0 ? div(I(a[0]), I(r[1]))[0] : 1);
    };
    for (const row of stop.rows) {
      if (row.slope && work) work.localSlopes = (work.localSlopes ?? 0) + 1;
      const b = row.slope ? row.slope(cell) : mul(row.s, sub(row.edge, cell[row.j]));
      if (cut?.box) rows.push({ row, b });
      if (b[0] >= 0) {
        admit(row.a, row.r);
        pos.push({ row, b });
      } else if (b[1] < 0 && row.a[1] > 0) neg.push({ row, b: [-b[1], -b[0]] });
    }
    if (clear < t)
      for (const p of pos)
        for (const n of neg) {
          if (p.row.j === n.row.j || clear >= t) continue;
          if (work) work.pairs = (work.pairs ?? 0) + 1;
          admit(add(mul(n.b, p.row.a), mul(p.b, n.row.a)), add(mul(n.b, p.row.r), mul(p.b, n.row.r)));
        }
    if (cut?.box && clear < 1) retainOpening(cut, rows, work);
    t = Math.min(t, clear);
    if (!(t > 0) && !cut?.box) return 0;
  }
  return t;
}
// The same positive product measure proves every restriction. Its
// conditional mean and variance give another whole radial field by
// Jensen. Retain the original Beer price, valid on every subset.
function restrictedShape(shape, power, box, cut, profiles, g, counts) {
  let ratio = one,
    variance = zero;
  const center = g.targetBox.slice();
  center[g.a] = g.plane;
  for (const j of g.uv) {
    const m = profiles[j].read(cut[j], counts);
    if (!m) return;
    ratio = mul(ratio, div(m.mass, profiles[j].whole.mass));
    center[j] = m.mean;
    variance = add(variance, m.variance);
  }
  if (!(ratio[0] > 0 && Number.isFinite(variance[1]) && variance[1] >= 0)) return;
  // Rounding the mean to one binary centre must majorize the
  // quadratic throughout this recipient, including hidden portions.
  for (const j of axes) {
    const c = center[j],
      m = I(c[0] / 2 + c[1] / 2);
    variance = add(variance, mul(sub(c, m), sub(add(c, m), mul(I(2), box[j]))));
    center[j] = m;
  }
  if (!Number.isFinite(variance[1])) return;
  return {
    ...shape,
    box,
    center,
    v: I(Math.max(0, variance[1])),
    power: power.map((x) => Math.max(0, mul(I(x), ratio)[0])),
  };
}
export function contractedLaunch(prior, source, g, target, color, sigma, work, transport) {
  // The closest point to the previous radial centre ensures its
  // denominator never grows during contraction. Normal depth stays fixed.
  const A = source.map(([l, h], j) =>
    j === g.a ? source[j] : I(Math.max(l, Math.min(h, prior.center[j][0]))),
  );
  if (prior.center.some(([l, h]) => l !== h)) return;
  const uv = axes.filter((j) => j !== g.b),
    stops = [];
  const constraints = launchConstraints(source, A);
  for (const B of flightFrames(g.blocks)) {
    work.trials++;
    const mask = possibleFlightEnd(source, target, B, uv);
    if (!mask) continue;
    const box = target.slice();
    uv.forEach((j, k) => (box[j] = mask[k]));
    stops.push({ mask: box, rows: constraints(B) });
  }
  let profiles;
  const shape = transport(prior, g, { source, target }, color, [zero, zero, zero], work, (m) => {
    profiles = m;
  });
  if (!shape) return;
  const distance = sqrt(axes.reduce((s, j) => add(s, I(far(source[j], target[j]))), zero));
  const power = shape.power.map((v, c) =>
    v ? Math.max(0, mul(I(v), beerEnclosure(mul(sigma[c], distance)[1]))[0]) : 0,
  );
  // Every affine height on the contracted source retains at least
  // t+(1-t)*H(A)/max H. The area Jacobian contributes t².
  const factors = [prior.height, { axis: g.b, sign: g.sign, plane: g.targetBox[g.b] }].map((h) => {
    if (h.axis === g.a) return 1;
    const H = (r) => mul(I(h.sign), sub(r, h.plane));
    const high = H(source[h.axis])[1];
    return high > 0 ? Math.max(0, Math.min(1, div(H(A[h.axis]), I(high))[0])) : 0;
  });
  work.stops = (work.stops ?? 0) + stops.length;
  function restrict(box, counts) {
    const cut = profiles && stops.length ? { box: source.slice(), anchor: A } : undefined;
    const t = clearFraction(stops, box, counts, cut);
    const alt = t < 1 && cut?.box && restrictedShape(shape, power, box, cut.box, profiles, g, counts);
    if (!t) return alt || undefined;
    const T = I(t),
      u = sub(one, T);
    const scale = factors.reduce((m, h) => mul(m, add(T, mul(u, I(h)))), mul(T, T));
    // Convexity gives E|X_t-Y|² <= t E|X-Y|²+(1-t)|A-Y|².
    // Bound the affine difference on the requested domain. This leaves
    // an ordinary radial comparison, also when the next consumer is a sheet.
    let diff = [-shape.v[1], -shape.v[0]];
    for (const j of axes)
      diff = add(diff, mul(sub(A[j], shape.center[j]), sub(add(A[j], shape.center[j]), mul(I(2), box[j]))));
    const v = I(Math.max(0, add(shape.v, mul(u, diff))[1]));
    if (alt) {
      // Apply any improvement to the old quadratic on the whole cut.
      // The difference of the two squared distances is affine.
      let delta = sub(alt.v, v),
        min = v;
      for (const j of axes) {
        delta = add(
          delta,
          mul(
            sub(alt.center[j], shape.center[j]),
            sub(add(alt.center[j], shape.center[j]), mul(I(2), box[j])),
          ),
        );
        const r = sub(box[j], shape.center[j]),
          x = I(Math.max(0, r[0], -r[1]));
        min = add(min, mul(x, x));
      }
      if (min[0] > 0) {
        const ratio = add(one, div(I(Math.max(0, delta[1])), min));
        const gain = mul(ratio, ratio);
        const values = power.map((x, c) => Math.max(0, mul(I(x), scale)[0], div(I(alt.power[c]), gain)[0]));
        if (counts && values.some((x, c) => x > power[c] * scale[0]))
          counts.cutWins = (counts.cutWins ?? 0) + 1;
        return { ...shape, box, v, power: values };
      }
    }
    return { ...shape, box, v, power: power.map((x) => (x ? Math.max(0, mul(I(x), scale)[0]) : 0)) };
  }
  return { ...shape, power, restrict };
}

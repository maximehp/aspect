// The transverse intercept of a straight ray is conserved throughout free
// propagation. For translated finite fillets the short-axis projection is
// one common interval translated by the authored centres. Its cumulative
// measure and first moment are sufficient for any later rectangular cut.
import { perspectiveFamily } from './perspective-shutter-area.js';
import { shearedOverlap } from './sheared-aperture.js';
import { rectangleResidence } from './aperture-residence.js';
import { interval as I, add, mul, div, sqrt } from '../elementary-interval.js';
import { absQ, subQ, divQ } from '../authored-scalar.js';

const sub = (a, b) => add(a, [-b[1], -b[0]]);
const abs = (a) => [Math.max(0, a[0], -a[1]), Math.max(a[1], -a[0])];
const sq = (a) => mul(abs(a), abs(a));
const length = (lo, hi) => (hi > lo ? sub(I(hi), I(lo)) : I(0));
const stripMoment = (lo, hi) => mul(I(0.5), mul(length(lo, hi), add(I(lo), I(hi))));
const keyQ = (q) => q.n + '/' + q.d;

function cumulative(spans) {
  const intervals = [];
  for (const [lo, hi] of spans) {
    if (!(lo < hi)) continue;
    const last = intervals.at(-1);
    if (last && lo <= last[1]) last[1] = Math.max(hi, last[1]);
    else intervals.push([lo, hi]);
  }
  let width = I(0),
    moment = I(0);
  const rows = intervals.map(([lo, hi]) => {
    const row = { lo, hi, width, moment };
    width = add(width, length(lo, hi));
    moment = add(moment, stripMoment(lo, hi));
    return row;
  });
  function preceding(y, inclusive) {
    let lo = 0,
      hi = rows.length;
    while (lo < hi) {
      const mid = lo + Math.floor((hi - lo) / 2);
      if (inclusive ? rows[mid].lo <= y : rows[mid].lo < y) lo = mid + 1;
      else hi = mid;
    }
    return rows[lo - 1];
  }
  function prefix(y) {
    const r = preceding(y, false);
    if (!r) return [I(0), I(0)];
    const end = Math.min(y, r.hi);
    return [add(r.width, length(r.lo, end)), add(r.moment, stripMoment(r.lo, end))];
  }
  function measure(a, b) {
    if (!rows.length || a >= b || a >= rows.at(-1).hi || b <= rows[0].lo) return [I(0), I(0)];
    const start = prefix(a),
      end = prefix(b);
    const w = sub(end[0], start[0]);
    return [w, sub(sub(end[1], start[1]), mul(I(a), w))];
  }
  measure.intervals = intervals;
  measure.touches = (a, b) => {
    const row = preceding(b, true);
    return !!row && row.hi >= a;
  };
  measure.covers = (a, b) => {
    const row = preceding(a, true);
    return !!row && row.hi >= b;
  };
  return measure;
}

// Local coordinates are A (x-c), so physical support uses columns of A⁻¹.
// Accept only a genuine axial extrusion with its complete depth between
// the gate and every source point. A partial family can still certify shade.
export function transverseShutters(cores, gate, depthRange, k, uv) {
  const families = new Map();
  const owners = new Set();
  for (const c of cores) {
    const { chart, halfSize, radius, center, u, v, iz, det } = c.native;
    const y = c.y,
      z = uv.find((j) => j !== y),
      A = chart[u],
      B = chart[v];
    const key = [
      y,
      iz,
      u,
      v,
      ...chart.flat().map(keyQ),
      ...halfSize.map(keyQ),
      keyQ(radius),
      keyQ(center[k]),
      keyQ(center[z]),
    ].join(',');
    let group = families.get(key);
    if (!group) {
      const divide = (q) => I(divQ(q, det));
      const neg = (q) => [-q[1], -q[0]];
      const depth = [divide(B[y]), neg(divide(A[y]))];
      const cross = [neg(divide(B[k])), divide(A[k])];
      const core = [u, v].map((j) => I(subQ(halfSize[j], radius)));
      const r = I(radius);
      function support(t) {
        const radii = t.map(abs);
        return add(
          add(mul(core[0], radii[0]), mul(core[1], radii[1])),
          mul(r, sqrt(add(sq(t[0]), sq(t[1])))),
        );
      }
      const extent = support(depth)[1];
      const delta = I(subQ(gate, center[k]));
      const occupied = add(I(center[k]), [-extent, extent]);
      if (!(occupied[0] > depthRange[0] && occupied[1] < depthRange[1])) continue;
      const longitudinal = (h) => I(divQ(h, absQ(chart[iz][z])));
      const inner = longitudinal(subQ(halfSize[iz], radius))[0];
      const outer = longitudinal(halfSize[iz])[1];
      group = {
        centres: [],
        axis: k,
        short: y,
        long: z,
        origin: I(center[k]),
        longCentre: I(center[z]),
        depth,
        lateral: cross,
        half: [halfSize[u], halfSize[v]].map(I),
        extent,
        longHalf: outer,
        axialCentre: center[k],
        bind(slopes, displacement = delta) {
          const yi = uv.indexOf(y),
            zi = 1 - yi,
            s = slopes[yi];
          const shift = mul(displacement, s);
          const h = support(cross.map((q, j) => sub(q, mul(s, depth[j]))));
          const lower = sub(shift, h),
            upper = add(shift, h);
          // In the common longitudinal interval every short-axis support
          // point fits on the real extrusion. Beyond the outer interval
          // the finite body cannot meet a ray for any admitted slope.
          const long = add(I(center[z]), mul(add(displacement, [-extent, extent]), slopes[zi]));
          const spans = (lo, hi, inner) =>
            cumulative(
              group.centres.map((q) => [add(q, I(lo))[inner ? 1 : 0], add(q, I(hi))[inner ? 0 : 1]]),
            );
          return {
            yi,
            zi,
            inner: {
              z: [sub(I(long[1]), I(inner))[1], add(I(long[0]), I(inner))[0]],
              measure: spans(lower[1], upper[0], true),
            },
            outer: {
              z: [sub(I(long[0]), I(outer))[0], add(I(long[1]), I(outer))[1]],
              measure: spans(lower[0], upper[1], false),
            },
          };
        },
      };
      families.set(key, group);
    }
    group.centres.push(I(center[y]));
    owners.add(c.owner);
  }
  for (const g of families.values()) g.centres.sort((a, b) => a[0] - b[0] || a[1] - b[1]);
  // With no eligible extrusion the native aperture is completely open.
  // Independent competing geometry remains the responsibility of the caller.
  const perspective = [...families.values()].map(perspectiveFamily);
  return {
    perspectiveOpen(point, box) {
      if (box.length !== 2 || box.some((r) => r.length !== 2 || !r.every(Number.isFinite) || r[1] <= r[0]))
        return 0;
      const area = mul(...box.map(([l, h]) => length(l, h)));
      let loss = I(0);
      for (const family of perspective) {
        const covered = family?.(point, I(gate), box, uv);
        if (!Number.isFinite(covered)) return 0;
        if (covered) loss = add(loss, I(covered));
      }
      return Math.max(0, sub(area, loss)[0]);
    },
    containsOwner: (id) => owners.has(id),
    families: families.size,
    placements: [...families.values()].reduce((n, g) => n + g.centres.length, 0),
    bind(slopes) {
      if (
        slopes.length !== 2 ||
        slopes.some((s) => s.length !== 2 || !s.every(Number.isFinite) || s[0] > s[1])
      )
        return;
      const groups = [...families.values()].map((g) => g.bind(slopes));
      function aperture(box) {
        if (box.length !== 2 || box.some((q) => q.length !== 2 || !q.every(Number.isFinite) || q[1] < q[0]))
          return;
        const zero = () => ({ area: I(0), first: [I(0), I(0)] });
        if (box.some(([a, b]) => a === b)) return zero();
        const widths = box.map(([a, b]) => length(a, b)),
          area = mul(...widths);
        const full = [area, ...widths.map((w) => mul(I(0.5), mul(w, area)))];
        const lower = [0, 0, 0],
          upper = [I(0), I(0), I(0)];
        for (const { yi, zi, inner, outer } of groups) {
          if (box[zi][0] >= inner.z[0] && box[zi][1] <= inner.z[1] && inner.measure.covers(...box[yi]))
            return zero();
          for (const [band, inside] of [
            [inner, true],
            [outer, false],
          ]) {
            const a = Math.max(band.z[0], box[zi][0]),
              b = Math.min(band.z[1], box[zi][1]);
            if (b <= a) continue;
            const [w, m] = band.measure(...box[yi]),
              dz = length(a, b),
              mass = mul(w, dz);
            const moments = [mass];
            moments[1 + yi] = mul(m, dz);
            moments[1 + zi] = mul(mass, mul(I(0.5), add(sub(I(a), I(box[zi][0])), sub(I(b), I(box[zi][0])))));
            for (let j = 0; j < 3; j++) {
              if (inside) lower[j] = Math.max(lower[j], moments[j][0]);
              else upper[j] = add(upper[j], moments[j]);
            }
          }
        }
        const open = full.map((q, j) => [
          Math.max(0, sub(q, upper[j])[0]),
          Math.max(0, Math.min(q[1], sub(q, I(lower[j]))[1])),
        ]);
        return { area: open[0], first: open.slice(1) };
      }
      // The longitudinal boundaries may now follow a nonparallel physical
      // receiving plane. No edges or coverage programs are built for it.
      aperture.sheared = (box, axis, band, slope, origin) => {
        if (
          ![0, 1].includes(axis) ||
          !Number.isFinite(slope) ||
          !Number.isFinite(origin) ||
          ![...box, band].every((r) => r.length === 2 && r.every(Number.isFinite) && r[0] <= r[1]) ||
          box.length !== 2
        )
          return;
        const y = box[axis],
          z = box[1 - axis];
        const full = shearedOverlap(y, z, band, slope, origin);
        if (!full[1]) return I(0);
        let removed = 0,
          possible = I(0);
        if (slope === 0) {
          const clipped = box.map((r, j) =>
            j === axis ? r : [Math.max(r[0], band[0]), Math.min(r[1], band[1])],
          );
          if (clipped.some(([l, h]) => h <= l)) return I(0);
          return aperture(clipped).area;
        }
        for (const { yi, zi, inner, outer } of groups) {
          for (const [screen, inside] of [
            [inner, true],
            [outer, false],
          ]) {
            const vertical = box[yi],
              long = box[zi];
            const interval = [Math.max(long[0], screen.z[0]), Math.min(long[1], screen.z[1])];
            if (interval[1] <= interval[0]) continue;
            if (
              inside &&
              interval[0] === long[0] &&
              interval[1] === long[1] &&
              screen.measure.covers(...vertical)
            )
              return I(0);
            let edges = band,
              tilt = slope,
              pole = origin;
            if (yi !== axis) {
              const r = slope > 0 ? div(I(1), I(slope)) : div(I(-1), I(-slope));
              tilt = r[0] / 2 + r[1] / 2;
              if (!Number.isFinite(tilt)) {
                if (!inside) possible = add(possible, full);
                continue;
              }
              pole = vertical[0] / 2 + vertical[1] / 2;
              const shift = mul(
                I(Math.max(-sub(r, I(tilt))[0], sub(r, I(tilt))[1])),
                I(Math.max(...sub(vertical, I(pole)).map(Math.abs))),
              )[1];
              const lines = band.map((e) => add(I(origin), mul(r, sub(I(pole), I(e)))));
              if (slope > 0) lines.reverse();
              edges = inside
                ? [add(lines[0], I(shift))[1], sub(lines[1], I(shift))[0]]
                : [sub(lines[0], I(shift))[0], add(lines[1], I(shift))[1]];
            }
            const lost = shearedOverlap(vertical, interval, edges, tilt, pole, screen.measure);
            if (inside) removed = Math.max(removed, lost[0]);
            else possible = add(possible, lost);
          }
        }
        return [
          Math.max(0, sub(full, possible)[0]),
          Math.max(0, Math.min(full[1], sub(full, I(removed))[1])),
        ];
      };
      aperture.residence = (box, bounds, speeds, limit) => {
        if (
          ![box, bounds].every(
            (b) =>
              b.length === 2 && b.every((r) => r.length === 2 && r.every(Number.isFinite) && r[0] <= r[1]),
          ) ||
          speeds.length !== 2 ||
          !speeds.every(Number.isFinite) ||
          !Number.isFinite(limit) ||
          limit < 0
        )
          return;
        const full = rectangleResidence(box, bounds, speeds, limit);
        let ceiling = full[1];
        for (const { yi, zi, inner } of groups) {
          const z = [Math.max(inner.z[0], box[zi][0]), Math.min(inner.z[1], box[zi][1])];
          if (z[1] <= z[0]) continue;
          let blocked = I(0);
          for (const span of inner.measure.intervals) {
            const y = [Math.max(span[0], box[yi][0]), Math.min(span[1], box[yi][1])];
            if (y[1] <= y[0]) continue;
            const cut = yi === 0 ? [y, z] : [z, y];
            if (cut.every((r, j) => r.every((v, i) => v === box[j][i]))) return 0;
            blocked = add(blocked, rectangleResidence(cut, bounds, speeds, limit));
          }
          ceiling = Math.min(ceiling, sub(full, blocked)[1]);
        }
        return Math.max(0, ceiling);
      };
      aperture.status = (box) => {
        if (box.length !== 2 || box.some((q) => q.length !== 2 || !q.every(Number.isFinite) || q[1] < q[0]))
          return;
        let clear = true;
        for (const { yi, zi, inner, outer } of groups) {
          const y = box[yi],
            z = box[zi];
          if (z[0] >= inner.z[0] && z[1] <= inner.z[1] && inner.measure.covers(...y)) return I(0);
          if (z[1] >= outer.z[0] && z[0] <= outer.z[1] && outer.measure.touches(...y)) clear = false;
        }
        return clear ? I(1) : [0, 1];
      };
      // Moving the intercept plane to the extrusion removes the uncertain
      // gate-to-shutter translation. The same cumulative unions now bound
      // every line of the source cone on that physical plane.
      aperture.centredBands = () =>
        [...families.values()].map((g) => ({
          plane: g.axialCentre,
          ...g.bind(slopes, I(0)),
        }));
      aperture.visibility = (point) => aperture.status(point.map(I));
      return aperture;
    },
  };
}

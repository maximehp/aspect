// A blocker B can intercept a ray from A to x only if
// x is in B + lambda (B-A) for one common lambda >= 0. Eliminate
// lambda once for the entire spatial source, including disconnected light.
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
import { exact, addQ, subQ } from '../authored-scalar.js';
import { clearBoxFlight, intersectRayHalfspaces } from './convex-flight-clearance.js';
import { openIntervals } from './illuminated-diffuse-transfer.js';
import { flightSheetMoments } from './flight-sheet-moments.js';
import { remainingDonor, movingDonor } from './flight-donor-moments.js';
import { clearTent, harmonicReturn } from './harmonic-air-return.js';
import { shadow, intercept } from './box-shadow.js';

const axes = [0, 1, 2],
  zero = I(0);
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const scale = (k, v) => mul(I(k), v);
const dot = (a, b) => axes.reduce((s, j) => add(s, mul(a[j], b[j])), zero);

// Add sqrt(variance) as a constant fourth coordinate to the displacement.
// For X(t)=(1-t)A+tB the integrals of (1-t,t)/|X|³ on [0,1] are
// (1/|A|,1/|B|)/(|A||B|+A·B). This follows by differentiating the
// normalized displacement and extends continuously to parallel endpoints.
// The total travel lies below its endpoint secant and increases along
// a unit flight. A decreasing height shifts the weighted mean earlier.
function radialChord(m, d, variance, H, slope, a, b) {
  const A = m.map((x, j) => sub(x, d[j])),
    B = m.map((x, j) => add(x, d[j]));
  const r = sqrt(add(variance, dot(A, A))),
    s = sqrt(add(variance, dot(B, B)));
  const den = add(mul(r, s), add(variance, dot(A, B)));
  const l = sub(H, slope),
    h = add(H, slope);
  const weight = add(div(l, r), div(h, s));
  const mass = div(weight, den)[0];
  if (!(mass > 0 && Number.isFinite(mass))) return;
  const t = slope[1] <= 0 ? div(r, add(r, s)) : div(I(Math.max(l[1], h[1])), mul(s, weight));
  const start = add(I(a), r),
    end = add(I(b), s);
  const upper = t[1] < 1 ? add(start, mul([0, Math.max(0, t[1])], sub(end, start)))[1] : end[1];
  return { mass: I(mass), path: I(Math.min(upper, end[1])) };
}

export function matteAirChords(sides, obstacles, medium) {
  const volume = axes.map((j) => {
    const x = exact(medium.center[j]),
      h = exact(medium.half[j]);
    return [subQ(x, h), addQ(x, h)];
  });
  const air = volume.map(([l, h]) => [I(l)[0], I(h)[1]]);
  const inside = volume.map(([l, h]) => [I(l)[1], I(h)[0]]);
  const rows = [];
  for (const s of sides)
    for (const [i, { t }] of s.lamps.entries()) {
      const axis = t.d?.axis;
      if (axis === undefined || t.fields.length !== 1 || !t.lit.length) continue;
      const sign = t.d.sign,
        plane = t.d.qbox[axis][0];
      const blocks = obstacles.filter((b) => {
        if (b.receiver === s.id) return false;
        if (b.planeAxis !== undefined) {
          const j = b.planeAxis;
          // A flush sheet can only intervene if the donor extends beyond it.
          if (
            [0, 1].some(
              (k) =>
                b.onPlane(volume[j][k]) &&
                BigInt(k ? 1 : -1) * subQ(s.geom.range[j][k], volume[j][k]).n <= 0n,
            )
          )
            return false;
        }
        return scale(sign, sub(b[axis], I(plane)))[1] > 0;
      });
      for (const { box, unit } of t.lit) {
        const centre = box.map(([l, h], j) => (j === axis ? I(plane) : scale(0.5, add(I(l), I(h)))));
        const widths = axes.filter((j) => j !== axis).map((j) => sub(I(box[j][1]), I(box[j][0])));
        const area = mul(...widths),
          variance = div(
            widths.reduce((a, w) => add(a, mul(w, w)), zero),
            I(12),
          );
        const shadows = blocks.filter((b) => !clearBoxFlight(box, air, [b])).map((b) => shadow(box, b));
        rows.push({ i, axis, sign, centre, variance, area, unit, shadows, widths, box });
      }
    }
  const sigma = axes.map((c) => add(I(medium.scattering[c]), I(medium.absorption[c])));
  return (weights) => {
    const lit = rows
      .map((r) => ({ ...r, power: r.unit.map((x, c) => mul(r.area, mul(I(x), I(weights[r.i][c])))[0]) }))
      .filter((r) => r.power.some((v) => v > 0));
    return {
      regions: lit.length,
      shadows: lit.reduce((s, r) => s + r.shadows.length, 0),
      withReturns(p, v, length) {
        const later = [0, 0, 0];
        const first = this.lower(p, v, length, undefined, true, later);
        return { first, later };
      },
      lower(p, v, length, momentAudit, partial = true, later) {
        const walls =
          later &&
          axes.flatMap((j) => [
            [[sub(I(inside[j][0]), p[j]), scale(-1, v[j]), 1]],
            [[sub(p[j], I(inside[j][1])), v[j], 1]],
          ]);
        const joint = momentAudit && axes.map(() => zero);
        const extra = axes.map(() => zero);
        const totals = axes.map(() => ({
          mass: zero,
          time: zero,
          distance: zero,
          radial: zero,
          travel: zero,
        }));
        for (const row of lit) {
          const { axis, sign, centre, variance } = row;
          const origin = p.map((x, j) => sub(x, centre[j]));
          const span = intersectRayHalfspaces(
            [0, length],
            [[scale(sign, origin[axis]), scale(sign, v[axis])]],
            false,
          );
          if (!span) continue;
          const proof = later && [...walls, [[scale(-sign, origin[axis]), scale(-sign, v[axis]), 1]]];
          const hits = [];
          for (const s of row.shadows) {
            const group = later && [];
            const range = intercept(span, s, p, v, group);
            proof?.push(group);
            if (range) hits.push({ span: range, box: s.box });
          }
          const clear = openIntervals(
            ...span,
            hits.map((h) => h.span),
          );
          if (partial && hits.length) {
            const common = remainingDonor(row, hits, p, v);
            // Only spend the new moments where the full donor was
            // discarded. Both visibility proofs can cover the same light.
            for (const interval of openIntervals(...span, clear)) {
              const [a, b] = interval,
                width = sub(I(b), I(a)),
                mid = scale(0.5, add(I(a), I(b)));
              const d = v.map((x) => mul(scale(0.5, width), x));
              const best = momentAudit?.partialSupply?.(row, hits, p, v, interval, sigma) ?? [0, 0, 0];
              for (const free of [common, movingDonor(row, hits, p, v, interval)]) {
                if (!free) continue;
                const m = p.map((x, j) => add(sub(x, free.centre[j]), mul(mid, v[j])));
                const radial = radialChord(
                  m,
                  d,
                  free.variance,
                  scale(sign, m[axis]),
                  scale(sign, d[axis]),
                  a,
                  b,
                );
                if (!radial) continue;
                const mass = mul(mul(width, I(free.fraction)), radial.mass);
                for (const c of axes)
                  if (row.power[c] > 0 && medium.scattering[c] > 0) {
                    const tau = mul(sigma[c], radial.path)[1];
                    if (!(tau >= 0 && Number.isFinite(tau))) continue;
                    best[c] = Math.max(best[c], mul(scale(row.power[c], mass), beerEnclosure(tau))[0]);
                  }
              }
              for (const c of axes) if (best[c]) extra[c] = add(extra[c], I(best[c]));
            }
          }
          for (const [a, b] of clear) {
            if (later) {
              const mid = a + (b - a) / 2;
              const half = Math.min(sub(I(mid), I(a))[0], sub(I(b), I(mid))[0]);
              const tent = clearTent(proof, mid, half);
              if (tent) {
                const m = origin.map((x, j) => add(x, scale(mid, v[j])));
                const value = harmonicReturn(row, mid, m, v, tent, medium, sigma);
                for (const c of axes)
                  if (value[c]) later[c] = Math.max(later[c], add(I(later[c]), I(value[c]))[0]);
              }
            }
            const width = sub(I(b), I(a)),
              half = scale(0.5, width),
              mid = scale(0.5, add(I(a), I(b)));
            const m = origin.map((x, j) => add(x, mul(mid, v[j]))),
              d = v.map((x) => mul(half, x));
            const H = scale(sign, m[axis]),
              slope = scale(sign, d[axis]);
            if (H[0] <= 0) continue;
            // Exact height-weighted moments over donor area and flight.
            const time = add(mul(mid, H), div(mul(half, slope), I(3)));
            const second = add(variance, add(dot(m, m), div(dot(d, d), I(3))));
            const distance = add(mul(H, second), div(scale(2, mul(slope, dot(m, d))), I(3)));
            const radial = radialChord(m, d, variance, H, slope, a, b);
            let sweep;
            if (momentAudit && !momentAudit.partialOnly) {
              const basis = axes
                .filter((j) => j !== axis)
                .map((j, i) => axes.map((k) => (k === j ? scale(0.5, row.widths[i]) : zero)));
              const at = (t) => p.map((x, j) => add(x, scale(t, v[j])));
              sweep = flightSheetMoments(centre, ...basis, at(a), at(b));
              momentAudit.flights = (momentAudit.flights ?? 0) + 1;
              if (sweep) momentAudit.resolved = (momentAudit.resolved ?? 0) + 1;
            }
            for (const c of axes) {
              if (!(row.power[c] > 0)) continue;
              const w = scale(row.power[c], width),
                t = totals[c];
              t.mass = add(t.mass, mul(w, H));
              t.time = add(t.time, mul(w, time));
              t.distance = add(t.distance, mul(w, distance));
              if (sweep) {
                const incident = div(w, row.area);
                const survival = beerEnclosure(scale(a, sigma[c])[1]);
                joint[c] = add(joint[c], mul(incident, mul(survival, sweep.attenuated(sigma[c]))));
              }
              if (radial) {
                const mass = mul(w, radial.mass);
                t.radial = add(t.radial, mass);
                t.travel = add(t.travel, mul(mass, radial.path));
              }
            }
          }
        }
        // exp(-sigma*(t+sqrt(z))) / z^(3/2) is jointly log-convex.
        const base = totals.map(({ mass, time, distance, radial, travel }, c) => {
          if (!(mass[0] > 0 && medium.scattering[c] > 0)) return 0;
          const z = I(div(distance, mass)[1]),
            r = sqrt(z);
          const tau = mul(sigma[c], add(div(time, mass), r))[1];
          if (!(z[0] > 0 && Number.isFinite(tau))) return 0;
          const value = div(
            mul(scale(medium.scattering[c], mass), beerEnclosure(tau)),
            mul(scale(4, pi), mul(z, r)),
          )[0];
          const swept = joint ? div(scale(medium.scattering[c], joint[c]), scale(4, pi))[0] : 0;
          if (!(radial[0] > 0)) return Math.max(0, value, swept);
          const loss = beerEnclosure(mul(sigma[c], div(travel, radial))[1]);
          const angular = div(mul(scale(medium.scattering[c], radial), loss), scale(4, pi))[0];
          return Math.max(0, value, angular, swept);
        });
        return base.map((x, c) =>
          extra[c][0] > 0 && medium.scattering[c] > 0
            ? Math.max(x, add(I(x), div(scale(medium.scattering[c], extra[c]), scale(4, pi)))[0])
            : x,
        );
      },
    };
  };
}

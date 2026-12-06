// The ordinary room's finite-source matte radiance is a common input
// to both dielectrics, before either has interacted with that light.
import { interval as I, add, mul, div, sqrt, angle, pi, beerEnclosure } from '../elementary-interval.js';
import { crossQ, dotQ, divQ } from '../authored-scalar.js';
import { sphereSupportDisk } from './sphere-support-disk.js';
import { finitePupilMeasure } from './finite-pupil-measure.js';
import { clearBoxFlight, possibleFlightOrigins } from './convex-flight-clearance.js';
import { openIntervals } from './illuminated-diffuse-transfer.js';
const axes = [0, 1, 2],
  one = I(1),
  zero = I(0),
  zeroRGB = () => [0, 0, 0];
const neg = (q) => [-q[1], -q[0]],
  sub = (a, b) => add(a, neg(b));
const dot = (a, b) => a.reduce((s, q, j) => add(s, mul(q, b[j])), zero);
const sq = (q) => {
  const v = [Math.max(0, q[0], -q[1]), Math.max(-q[0], q[1])];
  return mul(v, v);
};
const norm2 = (q) => q.reduce((s, v) => add(s, sq(v)), zero);
const plus = (a, b, upper = false) => (a && b ? Math.max(0, add(I(a), I(b))[upper ? 1 : 0]) : a || b || 0);
const product = (a, b, upper = false) => (a && b ? Math.max(0, mul(I(a), I(b))[upper ? 1 : 0]) : 0);
function directlyLitSide(s, weights) {
  const peak = axes.map((c) =>
    s.lamps.reduce(
      (v, { t }, i) => plus(v, product(weights[i][c], product(s.color[c], t.p[c], true), true), true),
      0,
    ),
  );
  const lit = s.lamps
    .flatMap(({ t }, i) =>
      t.lit.map((row) => ({
        ...row,
        axis: t.d.axis,
        light: row.unit.map((q, c) => product(q, weights[i][c])),
      })),
    )
    .filter((q) => q.light.some(Boolean));
  function supply(cell) {
    const lo = zeroRGB(),
      hi = zeroRGB();
    for (const [i, { t }] of s.lamps.entries()) {
      for (const f of t.fields) {
        const bounds = f.preparedRange(cell, weights[i]);
        for (const c of axes) {
          lo[c] = plus(lo[c], bounds[0][c]);
          hi[c] = plus(hi[c], bounds[1][c], true);
        }
      }
      if (!t.full) for (const c of axes) hi[c] = peak[c];
    }
    return [lo, hi.map((v, c) => Math.min(v, peak[c]))];
  }
  return { peak, lit, supply, lamps: s.lamps };
}
export function interiorMatteIngress(sides, weights, obstacles, sigma, history) {
  const donors = sides
    .filter((s) => !s.law && (s.within || history))
    .map((s) => {
      const chart = s.chart,
        raw = s.geom.normal,
        measure = dotQ(raw, raw);
      const dual = [crossQ(chart.axisV, raw), crossQ(raw, chart.axisU)].map((v) =>
        v.map((q) => I(divQ(q, measure))),
      );
      const source = history ? history.side(s) : directlyLitSide(s, weights);
      return { id: s.id, side: s.side, n: s.unit, sheet: s.geom, dual, color: s.color, ...source };
    });
  const cap = axes.map((c) => Math.max(0, ...donors.map((s) => s.peak[c])));
  function forOwner(ownerIndex) {
    const owner = obstacles[ownerIndex];
    const rows = donors.map((s) => ({
      ...s,
      blocks: obstacles.filter((b) => b !== owner && b.receiver !== s.id),
    }));
    const litRows = rows.filter((s) => s.lit.length || s.relay);
    function read(cell, d) {
      const lo = zeroRGB(),
        hi = zeroRGB(),
        hits = [];
      let end = Infinity;
      for (const s of rows) {
        const gap = dot(
            s.n,
            cell.map((v, j) => sub(v, s.sheet.origin[j])),
          ),
          toward = neg(dot(s.n, d));
        if (gap[1] <= 0 || toward[1] <= 0) continue;
        if (gap[0] <= 0 || toward[0] <= 0) {
          for (const c of axes) hi[c] = Math.max(hi[c], s.peak[c]);
          continue;
        }
        const t = div(gap, toward),
          Y = cell.map((v, j) => add(v, mul(t, d[j])));
        const delta = Y.map((v, j) => sub(v, s.sheet.origin[j])),
          uv = s.dual.map((v) => dot(v, delta));
        if (uv.some((q) => q[0] > 1 || q[1] < -1)) continue;
        const inside = uv.every((q) => q[0] >= -1 && q[1] <= 1);
        if (inside) end = Math.min(end, t[1]);
        hits.push({ s, t, Y, inside });
      }
      for (const { s, t, Y, inside } of hits) {
        if (t[0] > end) continue;
        const [low, high] = s.supply(Y);
        for (const c of axes) hi[c] = Math.max(hi[c], high[c]);
        if (!inside || !clearBoxFlight(cell, Y, s.blocks)) continue;
        const length = mul(t, sqrt(norm2(d)));
        for (const c of axes)
          lo[c] = Math.max(lo[c], product(low[c], beerEnclosure(mul(sigma[c], length)[1])[0]));
      }
      return [lo, hi];
    }
    function clearDomains(s, target, fn) {
      for (const row of s.lit) {
        const [x, z] = axes.filter((j) => j !== row.axis);
        const shadows = s.blocks
          .map((b) => possibleFlightOrigins(row.box, target, b, [x, z]))
          .filter(Boolean);
        const cuts = [...new Set([...row.box[x], ...shadows.flatMap(([u]) => u)])].sort((a, b) => a - b);
        for (let i = 1; i < cuts.length; i++) {
          const a = cuts[i - 1],
            b = cuts[i];
          const holes = shadows.filter(([u]) => u[0] < b && u[1] > a).map(([, v]) => v);
          for (const open of openIntervals(...row.box[z], holes)) {
            const box = row.box.map((v, j) => (j === x ? [a, b] : j === z ? open : v));
            const widths = box.map((q, j) => (j === row.axis ? zero : sub(I(q[1]), I(q[0]))));
            const area = widths.filter((_, j) => j !== row.axis).reduce(mul, one);
            if (area[0] <= 0) continue;
            const center = box.map((q, j) =>
              j === row.axis ? s.sheet.origin[j] : mul(I(0.5), add(I(q[0]), I(q[1]))),
            );
            const variance = widths.map((v) => div(sq(v), I(12)));
            fn(row, box, area, center, variance);
          }
        }
      }
    }
    function collect(cell, n, transmit) {
      const result = zeroRGB();
      for (const s of litRows) {
        const H = dot(
          s.n,
          cell.map((q, j) => sub(q, s.sheet.origin[j])),
        );
        if (H[0] <= 0) continue;
        const sidePower = zeroRGB();
        clearDomains(s, cell, (row, Y, area, center, variance) => {
          const family = Y.map((v, j) => sub(v, cell[j])),
            low = dot(n, family)[0];
          if (low <= 0) return;
          const r = center.map((v, j) => sub(v, cell[j])),
            cosWeight = dot(n, r);
          if (cosWeight[0] <= 0) return;
          const mixed = dot(
            n,
            r.map((v, j) => mul(v, variance[j])),
          );
          const d2 = add(add(norm2(r), variance.reduce(add, zero)), div(mul(I(2), mixed), cosWeight));
          if (d2[1] <= 0) return;
          const mu = div(I(low), sqrt(norm2(family)))[0],
            T = transmit(Math.max(0, Math.min(1, mu)));
          const density = div(mul(H, mul(area, cosWeight)), mul(pi, sq(I(d2[1]))))[0];
          const length = sqrt(I(d2[1]));
          for (const c of axes)
            sidePower[c] = plus(
              sidePower[c],
              product(row.light[c], product(T, product(density, beerEnclosure(mul(sigma[c], length)[1])[0]))),
            );
        });
        const joint = s.relay?.collect({ target: cell, centre: cell, receiver: n, transmit }, s.blocks);
        for (const c of axes) result[c] = plus(result[c], Math.max(sidePower[c], joint?.[c] ?? 0));
      }
      return result;
    }
    function upper(cell, n) {
      const hi = zeroRGB();
      for (const s of rows) {
        if (
          dot(
            s.n,
            cell.map((q, j) => sub(q, s.sheet.origin[j])),
          )[1] <= 0
        )
          continue;
        const angle = finitePupilMeasure(s.sheet, cell, n);
        for (const c of axes) hi[c] = plus(hi[c], product(angle, s.peak[c], true), true);
      }
      return hi.map((v, c) => Math.min(v, cap[c]));
    }
    function sphere(C, R) {
      const radius = R[0],
        target = C.map((q) => add(q, [-R[1], R[1]])),
        lo = zeroRGB(),
        projectedDisk = zeroRGB(),
        projectedAny = zeroRGB(),
        terms = [];
      const ceiling = zeroRGB(),
        projected = mul(pi, sq(R)),
        full = mul(mul(I(4), pi), projected);
      // Reciprocity converts the signed sphere pupil on each sheet into
      // its solid angle at the sphere centre. If the plane crosses the
      // sphere, the back-facing correction is at most the flux emitted
      // by the spherical cap below that plane into a unit-radiance bath.
      for (const s of rows) {
        const H = dot(
          s.n,
          C.map((v, j) => sub(v, s.sheet.origin[j])),
        );
        if (H[1] <= -R[1]) continue;
        const distance = Math.max(0, H[0], -H[1]);
        const partial = mul(mul(I(2), sq(pi)), mul(R, I(Math.max(0, sub(R, I(distance))[1]))));
        const fullOmega = mul(mul(I(4), pi), I(finitePupilMeasure(s.sheet, C)))[1];
        function addCeiling(omega, high) {
          let area = partial;
          if (H[1] > 0) area = add(area, mul(projected, I(omega)));
          for (const c of axes)
            ceiling[c] = plus(ceiling[c], product(Math.min(full[1], area[1]), high[c], true), true);
        }
        if (!s.lamps) {
          addCeiling(fullOmega, s.peak);
          continue;
        }
        for (const [i, { t }] of s.lamps.entries()) {
          const lampCap = axes.map((c) => product(weights[i][c], product(t.s.color[c], t.p[c], true), true));
          if (!t.full) {
            addCeiling(fullOmega, lampCap);
            continue;
          }
          for (const f of t.fields) {
            const support = f.directSupport ?? f.box;
            if (support.some((q) => q[0] > q[1])) continue;
            let omega = fullOmega;
            if (f.axis !== undefined && H[0] > 0) {
              const [x, z] = axes.filter((j) => j !== f.axis);
              let sum = zero;
              for (const u of [0, 1])
                for (const v of [0, 1]) {
                  const a = sub(I(support[x][u]), C[x]),
                    b = sub(I(support[z][v]), C[z]);
                  const D = sqrt(add(sq(H), add(sq(a), sq(b))));
                  sum = add(sum, mul(I(u === v ? 1 : -1), angle(div(mul(a, b), mul(H, D)))));
                }
              omega = Math.min(omega, Math.max(0, sum[1]));
            }
            addCeiling(omega, f.preparedRange(support, weights[i])[1]);
          }
        }
      }
      function flux(s, row, Y, center, rho) {
        const widths = Y.map((v, j) => (j === row.axis ? zero : sub(I(v[1]), I(v[0]))));
        const A = widths.filter((_, j) => j !== row.axis).reduce(mul, one);
        const mid = Y.map((q, j) =>
          j === row.axis ? s.sheet.origin[j] : mul(I(0.5), add(I(q[0]), I(q[1]))),
        );
        const r = center.map((v, j) => sub(v, mid[j])),
          H = dot(s.n, r);
        if (H[0] <= 0 || norm2(Y.map((q, j) => sub(q, C[j])))[0] <= sq(R)[1]) return zeroRGB();
        const D2 = add(
            norm2(r),
            widths.reduce((a, v) => add(a, div(sq(v), I(12))), zero),
          ),
          D = sqrt(D2);
        const mass = div(mul(pi, mul(sq(I(rho)), mul(H, A))), mul(D2, D))[0];
        return row.light.map((q, c) => product(q, product(mass, beerEnclosure(mul(sigma[c], D)[1])[0])));
      }
      const supportDisk = sphereSupportDisk(C, R, obstacles),
        supportPower = zeroRGB();
      for (const s of litRows) {
        const flat = zeroRGB(),
          sideSupport = zeroRGB();
        let donor = zeroRGB(),
          bestRadius = 0;
        for (const row of s.lit) {
          const a = row.axis,
            sg = s.n[a][0] > 0 ? 1 : -1,
            base = s.sheet.origin[a];
          const H = mul(I(sg), sub(C[a], base));
          if (H[0] <= 0) continue;
          let total = zeroRGB();
          clearDomains({ ...s, lit: [row] }, target, (_, Y) => {
            const q = flux(s, row, Y, C, radius);
            total = total.map((v, c) => plus(v, q[c]));
          });
          for (const c of axes) flat[c] = plus(flat[c], total[c]);
          // The sphere's axial half on the side away from the donor
          // contains a tangent ball. Its narrower physical shadow can
          // admit floor regions hidden for the full bounding box.
          const rho = mul(I(radius), I(0.5))[0];
          const c = C.map((v, k) => (k === a ? add(v, mul(I(sg), sub(I(radius), I(rho)))) : v));
          const smaller = c.map((v) => add(v, [-rho, rho]));
          let half = zeroRGB();
          clearDomains({ ...s, lit: [row] }, smaller, (_, Y) => {
            const q = flux(s, row, Y, c, rho);
            half = half.map((v, k) => plus(v, q[k]));
          });
          if (supportDisk) {
            clearDomains({ ...s, lit: [row] }, supportDisk.target, (_, Y) => {
              const q = flux(s, row, Y, C, supportDisk.radius);
              for (const k of axes) sideSupport[k] = plus(sideSupport[k], q[k]);
            });
          }
          if (half.some((v, k) => v > total[k])) bestRadius = rho;
          total = total.map((v, k) => Math.max(v, half[k]));
          donor = donor.map((v, c) => plus(v, total[c]));
        }
        if (s.relay) {
          const exclude = (Y) => norm2(Y.map((q, j) => sub(q, C[j])))[0] <= sq(R)[1];
          const whole = s.relay.collect({ target, centre: C, radius, exclude }, s.blocks);
          const rho = mul(I(radius), I(0.5))[0],
            centre = C.map((q, j) => add(q, mul(s.n[j], sub(I(radius), I(rho)))));
          const part = s.relay.collect(
            { target: centre.map((q) => add(q, [-rho, rho])), centre, radius: rho, exclude },
            s.blocks,
          );
          for (const c of axes) {
            flat[c] = Math.max(flat[c], whole[c]);
            donor[c] = Math.max(donor[c], flat[c], part[c]);
          }
        }
        if (s.relay && supportDisk) {
          const exclude = (Y) => norm2(Y.map((q, j) => sub(q, C[j])))[0] <= sq(R)[1];
          const disk = s.relay.collect(
            { target: supportDisk.target, centre: C, radius: supportDisk.radius, exclude },
            s.blocks,
          );
          for (const c of axes) sideSupport[c] = Math.max(sideSupport[c], disk[c]);
        }
        for (const c of axes) {
          projectedDisk[c] = plus(projectedDisk[c], flat[c]);
          projectedAny[c] = plus(projectedAny[c], donor[c]);
          supportPower[c] = plus(supportPower[c], sideSupport[c]);
          donor[c] = Math.max(donor[c], sideSupport[c]);
        }
        if (donor.some(Boolean)) terms.push({ id: s.id, side: s.side, incident: donor, bestRadius });
        for (const c of axes) lo[c] = plus(lo[c], donor[c]);
      }
      const hi = cap.map((v, c) => Math.min(ceiling[c], product(v, full[1], true)));
      const budget = history?.sphereBudget(rows, C, R);
      return {
        bounds: [lo, budget ? hi.map((x, c) => Math.min(x, budget.upper[c])) : hi],
        terms,
        projectedDisk,
        projectedAny,
        ...(supportDisk && { supportDisk: { radius: supportDisk.radius, power: supportPower } }),
        ...(budget && { budget }),
      };
    }
    const limits=rows.flatMap(s=>(s.screens??[]).filter(f=>f.owner===ownerIndex).map(f=>({face:f.face,escape:f.whole.escape,
      upper:f.mean.map((v,c)=>plus(v,product(cap[c],f.whole.escape,true),true))})));
    const faceMean=(id,hi)=>limits.reduce((bounds,f)=>f.face===id?bounds.map((v,c)=>Math.min(v,f.upper[c])):bounds,hi);
    return {read,collect,upper,sphere,faceMean,limits,...(history?.captureBudget&&{captureBudget:(C,R)=>history.captureBudget(rows,C,R)})};
  }
  return {
    cap,
    forOwner,
    donors: donors.map((s) => ({
      id: s.id,
      side: s.side,
      components: s.lit.length,
      peak: s.peak,
      ...(s.relay && { jointGroups: s.relay.groups }),
    })),
  };
}

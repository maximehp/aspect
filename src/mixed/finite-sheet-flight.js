// Transfer an arbitrary bounded diffuse input through one finite material
// aperture. All positions are physical world intervals on the two sheets.
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
import { clearBoxFlight } from './convex-flight-clearance.js';
import { rectanglePupil } from './sheet-pupil.js';
import { clearSheetKernel, returnedKernel, spectralKernel } from './clear-sheet-kernel.js';
import { sheetEdgeMeasure } from './sheet-edge-measure.js';
import { channelMinimum } from './sheet-channel-minimum.js';
import { screenAperture } from './sheet-screen-aperture.js';
import { sheetAirBridge, airSheetPair, airCrossing } from './air-sheet-pair.js';

const axes = [0, 1, 2],
  zero = () => [0, 0, 0],
  dark = () => [zero(), zero()];
// Geometry identity survives only a checked relationship. Bound retained
// storage to its last physical aperture. Recheck all occluders on a bind.
const lastKernel = new WeakMap();
const spectralInputs = new WeakMap();
// On a conditional flight every history ends in the same restricted
// projected measure. Keep the conversion from measure to RGB separate
// so all powers and all round trips can share that one observation.
const finalFlights = new WeakMap();
function bindFinalFlight(field, measure, apply) {
  if (measure) finalFlights.set(field, { measure, apply });
  return field;
}
function commonFlight(fields) {
  const flights = fields.map((f) => finalFlights.get(f));
  if (!flights[0] || !flights.every((f) => f?.measure === flights[0].measure)) return;
  return { measure: flights[0].measure, apply: (F) => flights.map((f) => f.apply(F)) };
}
function weightedBounds(rows, weights) {
  return [0, 1].map((e) =>
    axes.map((c) => {
      let sum = 0;
      for (const [i, row] of rows.entries()) {
        if (weights[i][c] && row[e][c])
          sum = Math.max(0, add(I(sum), mul(I(weights[i][c]), I(row[e][c])))[e]);
      }
      return sum;
    }),
  );
}
function spectralField(domain, units, weights) {
  const common = commonFlight(units);
  const apply = (F) => weightedBounds(common.apply(F), weights);
  const spatialKernel = spectralKernel(
    domain,
    units.map((u) => u.spatialKernel),
    weights,
  );
  const field = {
    spatialKernel,
    preparedRange(cell, work) {
      if (
        !Array.isArray(cell) ||
        cell.length !== 3 ||
        !cell.every((r, j) => valid(r) && inside(r, domain[j]))
      )
        return;
      if (spatialKernel) return spatialKernel.range(cell);
      if (common) return apply(common.measure(cell, work));
      return weightedBounds(
        units.map((u) => u.preparedRange(cell, work)),
        weights,
      );
    },
  };
  spectralInputs.set(field, { units, weights });
  return bindFinalFlight(field, common?.measure, apply);
}
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const sq = (q) => {
  const a = I(Math.max(0, q[0], -q[1])),
    b = I(Math.max(-q[0], q[1]));
  return [Math.max(0, mul(a, a)[0]), mul(b, b)[1]];
};
const inside = (a, b) => a[0] >= b[0] && a[1] <= b[1];
const width = (r) => sub(I(r[1]), I(r[0]));
const mid = (r) => mul(I(0.5), add(I(r[1]), I(r[0])));
const valid = (r) => Array.isArray(r) && r.length === 2 && r.every(Number.isFinite) && r[0] <= r[1];
const norm2 = (a, b) => a.reduce((s, x, j) => add(s, sq(sub(x, b[j]))), I(0));

// Uniform fraction of every surviving segment inside the single air box.
// Any segment entering another solid has already left this straight class.
function airFraction(m, Q, P) {
  let lo = 0,
    hi = 1;
  for (const j of axes)
    for (const sign of [-1, 1]) {
      const margin = (r) => sub(I(m.half[j]), mul(I(sign), sub(r, I(m.center[j]))))[0];
      const a = margin(Q[j]),
        b = margin(P[j]);
      if (a < 0 && b < 0) return 0;
      if (a < 0) lo = Math.max(lo, div(I(-a), sub(I(b), I(a)))[1]);
      if (b < 0) hi = Math.min(hi, div(I(a), sub(I(a), I(b)))[0]);
    }
  return Math.max(0, sub(I(hi), I(lo))[0]);
}

// Homogeneous coordinates of the ray/plane intersection. With opposite
// endpoints on different sides, the denominator is positive. Testing the
// projected numerator against both sheet extents covers the entire pencil.
function covers(screen, Q, P) {
  const k = screen.planeAxis;
  let A = sub(screen[k], P[k]),
    B = sub(Q[k], screen[k]);
  if (A[1] < 0 && B[1] < 0) {
    A = [-A[1], -A[0]];
    B = [-B[1], -B[0]];
  }
  if (A[0] <= 0 || B[0] <= 0) return false;
  for (const j of axes)
    if (j !== k) {
      for (const e of [0, 1]) {
        const edge = I(screen.inner[j][e]);
        const side = add(mul(A, sub(Q[j], edge)), mul(B, sub(P[j], edge)));
        if (e ? side[1] > 0 : side[0] < 0) return false;
      }
    }
  return true;
}

// For an unobstructed pencil the cosine numerator separates into H times
// a nonnegative affine donor height (or H² for parallel sheets). Under
// this height-weighted area measure the squared range t has polynomial
// mean and variance. The exact remainder of t^-2 about its mean m is
// (t-m)^2 (2t+m)/(m^3 t²). The last factor decreases with t.
function projectedBounds(g, Q) {
  const { a, b, uv, sign } = g,
    parallel = a === b;
  const height = parallel ? I(1) : mul(I(sign), sub(mid(Q[b]), g.targetBox[b]));
  if (height[0] <= 0) return;
  const mass = div(mul(height, mul(width(Q[uv[0]]), width(Q[uv[1]]))), pi);
  const coords = uv.map((j) => {
    const w2 = sq(width(Q[j])),
      m2 = div(w2, I(12)),
      m4 = div(sq(w2), I(80));
    const slope = !parallel && j === b ? div(I(sign), height) : I(0);
    const m1 = mul(slope, m2),
      m3 = mul(slope, m4);
    return {
      j,
      center: mid(Q[j]),
      m1,
      m2,
      v1: sub(m2, sq(m1)),
      cov: sub(m3, mul(m1, m2)),
      v2: sub(m4, sq(m2)),
    };
  });
  return (P, H) => {
    let mean = sq(H),
      variance = I(0);
    for (const { j, center, m1, m2, v1, cov, v2 } of coords) {
      const d = sub(center, P[j]),
        twice = mul(I(2), d);
      mean = add(mean, add(sq(d), add(mul(twice, m1), m2)));
      variance = add(variance, add(mul(sq(twice), v1), add(mul(mul(I(2), twice), cov), v2)));
    }
    const range = norm2(Q, P);
    mean = [Math.max(mean[0], range[0]), Math.min(mean[1], range[1])];
    if (!(mean[0] > 0 && range[0] > 0)) return [0, 1];
    const m2 = sq(mean),
      r = (t) => div(add(mul(I(2), t), mean), mul(mul(m2, mean), sq(t)));
    const factor = [r(I(range[1]))[0], r(I(range[0]))[1]];
    const value = mul(mul(mass, parallel ? sq(H) : H), add(div(I(1), m2), mul(variance, factor)));
    return [Math.max(0, value[0]), Math.min(1, value[1])];
  };
}

export function finiteSheetFlight(room, g, obstacles, donor, target, sourceRange, receiverRange, sigma) {
  if (!g || !Array.isArray(sourceRange) || sourceRange.length !== 2) return;
  const { a, b, uv, sign } = g,
    tv = axes.filter((j) => j !== b);
  const Q = donor.box.map((r) => r.slice()),
    domain = target.box.map((r) => r.slice());
  for (const [k, j] of uv.entries()) {
    const r = sourceRange[k],
      inner = donor.qbox[j];
    if (!valid(r) || r[0] === r[1] || !inside(r, [I(inner[0])[1], I(inner[1])[0]])) return;
    Q[j] = r.slice();
  }
  if (receiverRange) {
    if (!Array.isArray(receiverRange) || receiverRange.length !== 2) return;
    for (const [k, j] of tv.entries()) {
      const r = receiverRange[k];
      if (!valid(r) || !inside(r, domain[j])) return;
      domain[j] = r.slice();
    }
  }
  const facing = mul(I(sign), sub(Q[b], domain[b]));
  const H = g.height(domain);
  const blocks = g.blocks.filter((o) => !clearBoxFlight(Q, domain, [o]));
  const screens = obstacles.filter((o) => {
    if (o.planeAxis === undefined || o.receiver === donor.receiver || o.receiver === target.receiver)
      return false;
    const r = room.rectangles[o.receiver];
    if (!['diffuse', 'glossy', 'mirror'].includes(r.material?.kind ?? 'diffuse')) return false;
    return !clearBoxFlight(Q, domain, [o]);
  });
  const aperture = screenAperture(room, g, Q, domain, screens);
  const empty =
    aperture?.cap === 0 || H[1] <= 0 || facing[1] <= 0 || screens.some((o) => covers(o, Q, domain));
  const projected = facing[0] >= 0 && projectedBounds(g, Q);
  const clear = !empty && !blocks.length && H[0] > 0 && !!projected;
  const edge = !empty && H[0] > 0 && sheetEdgeMeasure(g, Q, domain, blocks, screens);
  const squared = norm2(Q, domain),
    distance = sqrt(squared);
  const fraction = airFraction(room.media[0], Q, domain);
  const extinction = sigma.map((s) => [Math.max(0, mul(I(fraction), s)[0]), s[1]]);
  const gain = target.color.map((rho, c) => {
    const optical = mul(extinction[c], distance);
    return mul(I(rho), [
      beerEnclosure(Math.max(0, optical[1]))[0],
      beerEnclosure(Math.max(0, optical[0]))[1],
    ]);
  });
  const pupil = (box, P, h) => rectanglePupil(box, a, b, sign, P, h);
  function measure(P, work) {
    const F = unrestricted(P, work);
    if (aperture && F[1]) return [F[0], Math.min(F[1], aperture.upper(P))];
    return F;
  }
  function unrestricted(P, work) {
    if (empty) return [0, 0];
    if (edge) {
      if (work) work.edgeReads = (work.edgeReads ?? 0) + 1;
      return edge(P);
    }
    const h = g.height(P);
    if (clear) return projected(P, h);
    if (h[1] <= 0) return [0, 0];
    for (const screen of screens) {
      if (work) work.screens = (work.screens ?? 0) + 1;
      if (covers(screen, Q, P)) return [0, 0];
    }
    if (h[0] <= 0) return [0, 1];
    const masks = [];
    for (const o of blocks) {
      if (work) work.projections = (work.projections ?? 0) + 1;
      const m = g.shadow(o, P, h, Q);
      if (m && uv.every((j) => m[j][0] < m[j][1])) masks.push(m);
    }
    if (!masks.length && projected) return projected(P, h);
    if (work) work.pupils = (work.pupils ?? 0) + 1;
    const F = pupil(Q, P, h);
    let low = F[0];
    for (const m of masks) {
      if (work) work.pupils++;
      low = Math.max(0, sub(I(low), I(pupil(m, P, h)[1]))[0]);
      if (!low) break;
    }
    return [low, F[1]];
  }
  let kernel,
    reusedKernel = false;
  if (clear) {
    const key = JSON.stringify([Q, domain, extinction, target.color]);
    const last = lastKernel.get(g);
    if (last?.key === key) {
      kernel = last.kernel;
      reusedKernel = !!kernel;
    } else {
      kernel = clearSheetKernel(g, Q, domain, squared, extinction, target.color);
      lastKernel.set(g, { key, kernel });
    }
  }
  const area = mul(width(Q[uv[0]]), width(Q[uv[1]]));
  // A finite absorbed power constrains all redistributions together.
  // If 0<=L<=B and integral L<=M, a decreasing parallel kernel is
  // maximised by filling a disk of area M/B about the receiving normal.
  // Integrating h²/(pi*(h²+r²)²) gives B*M/(pi*h²*B+M).
  function concentration(field, bounds) {
    if (empty || area[0] <= 0 || squared[0] <= 0) return;
    const mean = field.meanUpper?.(area[0]);
    if (!mean) return;
    return mean.map((v, c) => {
      const B = I(bounds[1][c]);
      if (!B[1] || !gain[c][1] || !v) return 0;
      if (!Number.isFinite(v)) return Infinity;
      const M = mul(area, I(v)),
        r = I(squared[0]);
      const cosine = Math.min(a === b ? 1 : 0.5, div(mul(H, facing), r)[1]);
      let cap = div(mul(M, I(Math.max(0, cosine))), mul(pi, r))[1];
      if (a === b && H[0] > 0) {
        const den = add(M, mul(pi, mul(sq(H), B)));
        cap = Math.min(cap, div(mul(B, M), den)[1]);
      }
      return mul(gain[c], I(cap))[1];
    });
  }
  const onward = new WeakMap();
  const minimum = empty
    ? zero()
    : channelMinimum(g, Q, domain, blocks, sigma).map((v, c) =>
        Math.max(0, mul(I(v), I(target.color[c]))[0]),
      );
  function bind(field) {
    const spectrum = spectralInputs.get(field);
    if (spectrum) {
      const projected = spectrum.units.map((u) => {
        if (!onward.has(u)) onward.set(u, bind(u));
        return onward.get(u);
      });
      if (projected.every(Boolean)) return spectralField(domain, projected, spectrum.weights);
      return;
    }
    const bounds = empty ? dark() : field.preparedRange(Q);
    if (!bounds || !axes.every((c) => valid([bounds[0]?.[c], bounds[1]?.[c]]) && bounds[0][c] >= 0)) return;
    const weighted = gain.map((v, c) => mul(v, [bounds[0][c], bounds[1][c]]));
    const cap = concentration(field, bounds);
    const guaranteed = minimum.map((v, c) => Math.max(0, mul(I(v), I(bounds[0][c]))[0]));
    const spatialKernel = kernel && kernel(field, bounds, cap, guaranteed);
    function apply(F) {
      if (!F[1]) return dark();
      const rgb = weighted.map((v) => mul(v, F));
      return [0, 1].map((e) =>
        rgb.map((r, c) =>
          bounds[1][c] && target.color[c]
            ? Math.max(e ? 0 : guaranteed[c], e && cap ? Math.min(cap[c], r[e]) : r[e])
            : 0,
        ),
      );
    }
    return bindFinalFlight(
      {
        bounds,
        cap,
        spatialKernel,
        preparedRange(cell, work) {
          if (
            !Array.isArray(cell) ||
            cell.length !== 3 ||
            !cell.every((r, j) => valid(r) && inside(r, domain[j]))
          )
            return;
          if (empty) return dark();
          if (spatialKernel) return spatialKernel.range(cell);
          return apply(measure(cell, work));
        },
      },
      spatialKernel || empty ? undefined : measure,
      apply,
    );
  }
  const peak =
    a === b && H[0] > 0
      ? pupil(
          Q,
          Q.map((r, j) => (j === a ? domain[j] : mid(r))),
          H,
        )[1]
      : 1;
  const maximum = Math.min(peak, aperture?.cap ?? 1);
  const norm = target.color.map((v, c) => (empty || !v ? 0 : Math.min(v, mul(gain[c], I(maximum))[1])));
  const airBridge = clear ? sheetAirBridge(room, obstacles, donor, target, Q, domain, norm) : undefined;
  return {
    airBridge,
    bindWithAir(field) {
      if (airBridge) return airCrossing(airBridge, bind(field), field.preparedRange(Q)?.[1]);
    },
    source: Q,
    domain,
    hasKernel: !!kernel,
    reusedKernel,
    kind: empty ? 'dark' : clear ? 'clear' : edge ? 'edge' : 'conditional',
    blocks: blocks.length,
    screens: screens.length,
    bind,
    norm,
    minimum,
  };
}

// Only the input drive enters the first sheet. Every subsequent visit
// belongs to the same positive round-trip operator K. For the spatial
// first return E, the whole remaining field is bounded by ||E||q/(1-q).
export function coupledSheetFlight(forward, reverse, drive) {
  const same = (A, B) => A.every((r, j) => inside(r, B[j]) && inside(B[j], r));
  if (!same(forward.source, reverse.domain) || !same(reverse.source, forward.domain)) return;
  const q = forward.norm.map((v, c) => (v && reverse.norm[c] ? mul(I(v), I(reverse.norm[c]))[1] : 0));
  if (!q.every((x) => x < 1)) return;
  const first = forward.bind(drive);
  const back = first && reverse.bind(first);
  const echo = back && forward.bind(back);
  if (!echo) return;
  const [bottom, top] = echo.preparedRange(forward.domain);
  // Every positive uniform drive survives the two restricted flights
  // with at least this gain, including when their clear openings move.
  const lower = bottom.map((v, c) => {
    const gain = mul(I(forward.minimum?.[c] ?? 0), I(reverse.minimum?.[c] ?? 0));
    return gain[0] > 0 && gain[1] < 1 ? Math.max(0, div(mul(I(v), gain), sub(I(1), gain))[0]) : 0;
  });
  const tail = [lower, q.map((v, c) => (v && top[c] ? div(mul(I(v), I(top[c])), sub(I(1), I(v)))[1] : 0))];
  const spatialKernel = returnedKernel(forward.domain, first.spatialKernel, echo.spatialKernel, tail);
  // Pull the rest back one flight. If E bounds the echo on B, all
  // subsequent visits to A together receive at most ||BA|| E/(1-q).
  // Project that budget through the actual A -> B opening at the read.
  let common;
  if (finalFlights.has(first) && finalFlights.has(echo)) {
    const remaining = [
      zero(),
      top.map((v, c) =>
        v && reverse.norm[c] ? div(mul(I(reverse.norm[c]), I(v)), sub(I(1), I(q[c])))[1] : 0,
      ),
    ];
    const later = forward.bind({ preparedRange: () => remaining });
    common = commonFlight([first, echo, later]);
  }
  function combine([a, b, later]) {
    return a.map((row, e) =>
      row.map((v, c) => {
        const rest = later && e ? Math.min(tail[e][c], later[e][c]) : tail[e][c];
        if (!b[e][c] && !rest) return v;
        return Math.max(0, add(add(I(v), I(b[e][c])), I(rest))[e]);
      }),
    );
  }
  const apply = (F) => combine(common.apply(F));
  const received = bindFinalFlight(
    {
      spatialKernel,
      preparedRange(cell, work) {
        if (
          !Array.isArray(cell) ||
          cell.length !== 3 ||
          !cell.every((r, j) => valid(r) && inside(r, forward.domain[j]))
        )
          return;
        if (spatialKernel) return spatialKernel.range(cell);
        if (common) return apply(common.measure(cell, work));
        return combine([first.preparedRange(cell, work), echo.preparedRange(cell, work)]);
      },
    },
    common?.measure,
    apply,
  );
  const pair = { q, tail, first, echo, received, returned: reverse.bind(received) };
  if (pair.returned) pair.withAir = airSheetPair(forward, reverse, drive, pair);
  return pair;
}

// Retain each finite emitter's physical support through the next transfer.
// Distinct sources add. The uniform lower and each lit interior describe
// the same source, so only its excess over that lower can be added.
export function directSheetInput(donor, target, weights, uv, single) {
  const emitters = donor.lamps.flatMap(({ t }, i) => {
    if (single !== undefined && i !== single) return [];
    const link = target.lamps[i].t.sheetDonors.find((d) => d.id === donor.id && d.side === donor.side);
    const footprint = t.full && t.fields.length === 1 && link?.op.operands?.foot;
    return [{ t, footprint, power: single === undefined ? weights[i] : [1, 1, 1] }];
  });
  function ranges(cell) {
    return emitters.map(({ t, power, footprint }) => {
      const fields = t.fields.map((d) => d.preparedRange(cell, [1, 1, 1]));
      const bounds = [0, 1].map((e) =>
        power.map((w, c) => {
          if (!w) return 0;
          const cap = mul(I(donor.color[c]), I(t.p[c]))[1];
          const value = fields.reduce((s, f) => add(s, I(f[e][c])), I(0))[e];
          const v = e ? (t.full ? Math.min(value, cap) : cap) : value;
          return v > 0 ? Math.max(0, mul(I(w), I(v))[e]) : 0;
        }),
      );
      return { bounds, footprint, power, solar: t.full && t.fields.length === 1 ? t.d : undefined };
    });
  }
  return {
    preparedRange(cell) {
      const rows = ranges(cell);
      return [0, 1].map((e) =>
        axes.map((c) => {
          let value = 0;
          for (const r of rows) if (r.bounds[e][c]) value = Math.max(0, add(I(value), I(r.bounds[e][c]))[e]);
          return value;
        }),
      );
    },
    footprint(cell, moments) {
      const out = [[], []];
      for (const { bounds, footprint, power, solar } of ranges(cell)) {
        const support = solar?.clearSolarDomain;
        const exposure = support?.illuminatedMoments?.(cell);
        const integrated = exposure && moments(support.x, exposure);
        const density = integrated && solar.solarDensity(cell);
        if (density) {
          for (const e of [0, 1]) {
            const unit = power.map((v, c) => (v && density[e][c] ? mul(I(v), I(density[e][c]))[e] : 0));
            out[e].push({ unit, moments: integrated[e] });
          }
          continue;
        }
        for (const e of [0, 1]) {
          if ((!e || !footprint) && bounds[e].some(Boolean)) out[e].push({ box: cell, unit: bounds[e] });
          if (!footprint) continue;
          for (const row of e ? footprint.upper : footprint.lower) {
            const box = cell.map((r, j) => [Math.max(r[0], row.box[j][0]), Math.min(r[1], row.box[j][1])]);
            if (uv.some((j) => box[j][0] >= box[j][1])) continue;
            const unit = power.map((w, c) => {
              if (!w || !row.unit[c]) return 0;
              const v = mul(I(w), I(row.unit[c]));
              return e ? Math.min(bounds[e][c], v[1]) : Math.max(0, sub(v, I(bounds[e][c]))[0]);
            });
            if (unit.some(Boolean)) out[e].push({ box, unit });
          }
        }
      }
      return out;
    },
  };
}

// The source geometry belongs to this room construction. Only its
// spectrum can change while keeping these complete paired responses.
export function directPairResponse(forward, donor, target, uv) {
  const pairs = new WeakMap();
  return (reverse, weights) => {
    const reused = pairs.has(reverse);
    if (!reused) {
      const units = donor.lamps.map((_, i) =>
        coupledSheetFlight(forward, reverse, directSheetInput(donor, target, weights, uv, i)),
      );
      if (!units.length || !units.every(Boolean)) return;
      pairs.set(reverse, units);
    }
    const units = pairs.get(reverse);
    const field = (name, domain, rows = units) =>
      spectralField(
        domain,
        rows.map((u) => u[name]),
        weights,
      );
    const air = units.map((u) => u.withAir);
    return {
      reused,
      withAir: air.every(Boolean) ? {
        received: field('received', forward.domain, air),
        returned: field('returned', reverse.domain, air),
      } : undefined,
      q: units[0].q,
      tail: weightedBounds(
        units.map((u) => u.tail),
        weights,
      ),
      first: field('first', forward.domain),
      echo: field('echo', forward.domain),
      received: field('received', forward.domain),
      returned: field('returned', reverse.domain),
    };
  };
}

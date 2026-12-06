import { prepareAlternatives } from './landing-envelope.js';
import { separateSources } from './transverse-irradiance.js';
import { depthDeparture } from './projected-depth.js';
import { obliqueDeparture } from './oblique-departure.js';
// Integrate an actual spatial comparison, including where the comparison
// vanishes on part of the receiving aperture. On the landing plane put
// q=d+x.x. div(x/q)=2d/q² and grad(1/q)=-2x/q². Thus four edge
// angles give both mass and first moments of 1/q². No interior samples.
import { interval as I, add, mul, div, sqrt, tightAngle, pi, beerEnclosure } from '../elementary-interval.js';
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const axes = [0, 1, 2],
  zero = I(0);
const sum = (a, b) => (a && b ? Math.max(0, add(I(a), I(b))[0]) : a || b);
// Share the same bivariate primitive across overlapping windows and
// all onward apertures in this construction. The cache dies with that
// construction. It stores endpoint expressions only, never display reads.
const corners = new WeakMap();
export function radialMass(law, axis, box, work = {}, projection) {
  const uv = axes.filter((j) => j !== axis);
  const d = add(law.v, mul(sub(box[axis], law.center[axis]), sub(box[axis], law.center[axis])));
  if (!(d[0] > 0)) return;
  let memo = corners.get(work);
  if (!memo) corners.set(work, (memo = new WeakMap()));
  let cache = memo.get(law);
  if (!cache || cache.axis !== axis || cache.d.some((x, j) => x !== d[j])) {
    cache = { axis, d, values: new Map() };
    memo.set(law, cache);
  }
  const [x, y] = uv;
  const gradient = [zero, zero, zero];
  let boundary = zero;
  for (const i of [0, 1])
    for (const j of [0, 1]) {
      const u = box[x][i],
        v = box[y][j];
      let row = cache.values.get(u);
      if (!row) cache.values.set(u, (row = new Map()));
      let pair = row.get(v);
      if (!pair) {
        const a = sub(I(u), law.center[x]),
          b = sub(I(v), law.center[y]);
        const edge = (r, t) => {
          const z = sqrt(add(d, mul(r, r)));
          return div(tightAngle(div(t, z)), z);
        };
        const f = edge(a, b),
          g = edge(b, a);
        pair = [f, g, add(mul(a, f), mul(b, g))];
        row.set(v, pair);
        work.corners = (work.corners ?? 0) + 1;
      } else work.shared = (work.shared ?? 0) + 1;
      const plus = i === j ? add : sub,
        minus = i === j ? sub : add;
      boundary = plus(boundary, pair[2]);
      gradient[x] = minus(gradient[x], pair[0]);
      gradient[y] = minus(gradient[y], pair[1]);
    }
  const h = law.height;
  const origin = h.axis === axis ? box[axis] : law.center[h.axis];
  const linear = gradient[h.axis];
  work.edges = (work.edges ?? 0) + 4;
  const base = mul(I(0.5), div(boundary, d)),
    intercept = mul(I(h.sign), sub(origin, h.plane));
  const mass = add(mul(intercept, base), mul(I(h.sign / 2), linear));
  if (!projection || !(mass[0] > 0)) return mass;
  const { b, sign, targetBox } = projection;
  const height = mul(I(sign), sub(box[b], targetBox[b]));
  if (axis === b) return mul(mass, height);
  const other = add(mul(mul(I(sign), sub(law.center[b], targetBox[b])), base), mul(I(sign / 2), gradient[b]));
  if (h.axis === axis) return mul(intercept, other);
  // For two varying heights use both marginal means under the same
  // positive density. Their product is a lower bound for codirected
  // heights by covariance. Otherwise retain the two McCormick planes.
  const H = mul(I(h.sign), sub(box[h.axis], h.plane));
  const tangent = (e) =>
    sub(add(mul(I(H[e]), other), mul(I(height[e]), mass)), mul(mul(I(H[e]), I(height[e])), base))[0];
  let lower = Math.max(0, tangent(0), tangent(1));
  if (h.axis === b && h.sign === sign && base[0] > 0) lower = Math.max(lower, div(mul(mass, other), base)[0]);
  // Even if both minima vanish, the density cannot all sit at the
  // contact. The least height moment fills the closest strip first.
  const k = uv.find((j) => j !== b);
  let q = d;
  for (const j of uv) {
    const z = sub(box[j], law.center[j]),
      r = I(Math.max(0, z[0], -z[1]));
    q = add(q, mul(r, r));
  }
  const cap = div(mul(H, sub(I(box[k][1]), I(box[k][0]))), mul(q, q))[1];
  if (cap > 0 && Number.isFinite(cap)) {
    const m = I(mass[0]);
    lower = Math.max(lower, add(mul(I(height[0]), m), div(mul(m, m), mul(I(2), I(cap))))[0]);
  }
  return I(lower); // comparison only for a projected moment
}
// Multiple certificates of the same history cannot add on overlap.
// Sweep only endpoints of actual certified openings. On each disjoint
// extent choose the greatest integral independently per channel.
export function unionMass(laws, axis, box, work = {}, projection) {
  const [x, y] = axes.filter((j) => j !== axis),
    out = [0, 0, 0];
  const rows = laws
    .filter(Boolean)
    .map((law) => ({
      law,
      b: box.map(([l, h], j) => [Math.max(l, law.box[j][0]), Math.min(h, law.box[j][1])]),
    }))
    .filter(({ b }) => b[x][0] < b[x][1] && b[y][0] < b[y][1]);
  const spans = function* (list, j) {
    const ends = [...new Set(list.flatMap((r) => r.b[j]))].sort((a, b) => a - b);
    for (let i = 1; i < ends.length; i++) {
      const l = ends[i - 1],
        h = ends[i],
        active = list.filter((r) => r.b[j][0] < h && r.b[j][1] > l);
      if (active.length) yield [[l, h], active];
    }
  };
  for (const [u, list] of spans(rows, x))
    for (const [v, active] of spans(list, y)) {
      const cell = box.slice();
      cell[x] = u;
      cell[y] = v;
      const best = [0, 0, 0],
        chosen = [];
      work.supports = (work.supports ?? 0) + 1;
      work.competing = (work.competing ?? 0) + Number(active.length > 1);
      for (const { law } of active) {
        // A conditional launch has no unconditional radial density.
        // Restrict over this actual overlap before integrating either
        // its mass or its projected moment for the next receiving side.
        const shape = law.restrict ? law.restrict(cell, work) : law;
        if (!shape) continue;
        const m = radialMass(shape, axis, cell, work, projection);
        if (!m || !(m[0] > 0)) continue;
        for (const c of axes)
          if (shape.power[c] > 0) {
            const value = mul(m, I(shape.power[c]))[0];
            if (value > best[c]) {
              best[c] = value;
              chosen[c] = shape;
            }
          }
      }
      projection?.take?.(cell, best, chosen);
      for (const c of axes) out[c] = sum(out[c], best[c]);
    }
  return out;
}
// Distinct last owners and lengths add. The renewal proof already
// includes odd returns of length at least three from that same owner.
export function apertureSupply(plans, axis, box, area, owners, work, projection, transverse = false) {
  const first = [0, 0, 0],
    later = [0, 0, 0];
  for (const { active, owners: groups } of plans ?? [])
    for (const [owner, arrivals] of groups) {
      if (!owners.has(owner)) continue;
      const odd = [0, 0, 0],
        echo = [],
        oddParts = [],
        echoParts = [];
      for (const group of arrivals) {
        const order = group[0].order;
        if (order === 1)
          for (const f of group) {
            if (f.echo) echo.push(f.echo);
            if (f.collective) echo.push(f.collective);
          }
        const sink = order > 1 && order % 2 ? oddParts : projection?.parts;
        const m = unionMass(
          group.flatMap((f) => f.parallel ? [f.first, f.parallel] : [f.first ?? f.landing]),
          axis,
          box,
          work,
          projection?.parts
            ? {
                ...projection,
                take: (cell, best, chosen) =>
                  sink.push({ cell, chosen, w: best.map((x, c) => (active.includes(c) ? x : 0)) }),
              }
            : projection,
        );
        // Compare whole-aperture histories. A larger mass has no right
        // to the earlier comparison's centroid or residual. Carry only
        // the improvement separately with the full physical cut.
        // Unprojected absorption also owns the complete cut. It can use
        // the prefix integral without rebuilding transverse comparisons.
        if (order === 1 && (transverse || (!projection && group.strip))) {
          const exposed = transverse && separateSources(work, group.union);
          if (exposed) for (const f of group) {
            f.transverse?.area(box, projection, work, exposed);
            f.longitudinal?.area(box, projection, work, exposed);
          }
          const best = exposed ? exposed.total() : [0, 0, 0];
          const strip = group.strip?.collect(box, projection, work);
          if (strip) for (const c of active) best[c] = Math.max(best[c], strip[c]?.power[0] ?? 0);
          for (const c of active) if (best[c] > m[c]) {
            work.transverseWins = (work.transverseWins ?? 0) + 1;
            if (projection) projection.improved[c] = sum(projection.improved[c], Math.max(0, sub(I(best[c]), I(m[c]))[0]));
            else m[c] = best[c];
          }
        }
        const out = order === 1 ? first : order % 2 ? odd : later;
        for (const c of active) out[c] = sum(out[c], m[c]);
      }
      const returned = unionMass(
        echo,
        axis,
        box,
        work,
        projection?.parts
          ? { ...projection, take: (cell, w, chosen) => echoParts.push({ cell, w, chosen }) }
          : projection,
      );
      if (projection?.parts)
        for (const c of active)
          for (const p of odd[c] > returned[c] ? oddParts : echoParts)
            if (p.w[c])
              projection.parts.push({
                cell: p.cell,
                chosen: p.chosen,
                w: axes.map((j) => (j === c ? p.w[c] : 0)),
              });
      for (const c of active) later[c] = sum(later[c], Math.max(odd[c], returned[c]));
    }
  const mean = (v) => (v > 0 ? Math.max(0, div(I(v), I(area))[0]) : 0);
  return { first: first.map(mean), later: later.map(mean) };
}

// One response per certified open product. The difference between
// squared distances to the true origin and the common centre is affine
// in the recipient and convex in the origin. Its maximum is at endpoints.
// This price is paid once, leaving the same radial law for later flights.
export function projectedSupply(plans, box, owners, next, sigma, work) {
  const { g, receiver, support } = next,
    rows = [];
  const inner = next.inner
    ? box.map(([l, h], j) =>
        j === g.a ? g.plane : [Math.max(l, next.inner[j][0]), Math.min(h, next.inner[j][1])],
      )
    : box;
  const tilted = obliqueDeparture(g, inner, work);
  // One projected integral for the requested physical aperture. Do not
  // rebuild it separately for every partial visibility comparison.
  const lateral = new Map();
  let whole;
  for (const { source, target, cuts } of tilted ? [...support.open, tilted] : support.open) {
    const b = box.map(([l, h], j) =>
      j === g.a ? box[j] : [Math.max(l, source[j][0]), Math.min(h, source[j][1])],
    );
    if (g.uv.some((j) => b[j][0] >= b[j][1])) continue;
    // Each alternative keeps its own support through the next
    // projection. These compete with every earlier proof of that light.
    if (!cuts) for (const plan of plans ?? []) for (const [owner, groups] of plan.owners) {
      if (!owners.has(owner)) continue;
      for (const group of groups) group.strip?.onward(b, g, target, receiver.color, work, lateral, rows);
      for (const group of groups) for (const f of group) if (f.longitudinal) {
        const law = f.longitudinal.onward(b, g, target, receiver.color, work, lateral, rows);
        if (law) rows.push(law);
      }
    }
    const parts = [];
    const mass = { first: [0, 0, 0], later: [0, 0, 0] };
    const improved = [0, 0, 0];
    for (const cut of cuts ?? [b]) {
      const complete = g.uv.every(j=>cut[j][0]===box[j][0]&&cut[j][1]===box[j][1]);
      let value;
      if (complete && whole) {
        value = whole.value;
        parts.push(...whole.parts);
        for (const c of axes) improved[c] = whole.improved[c];
        work.transverseReuse = (work.transverseReuse ?? 0) + 1;
      } else {
        value = apertureSupply(plans, g.a, cut, 1, owners, work, { ...g, parts, improved }, complete);
        if (complete) whole = {value,parts:parts.slice(),improved:improved.slice()};
      }
      for (const key of ['first', 'later'])
        for (const c of axes) mass[key][c] = sum(mass[key][c], value[key][c]);
    }
    if (cuts || support.open.length === 1) {
      const depth = depthDeparture(parts, g, target, receiver.color, sigma, work);
      if (depth) rows.push(depth);
    }
    const center = b.map(([l, h]) => I(l / 2 + h / 2));
    let v = zero,
      far = zero;
    for (const j of axes) {
      const delta = (x) => sub(I(x), center[j]);
      const price = (x) => mul(delta(x), sub(add(I(x), center[j]), mul(I(2), target[j])))[1];
      v = add(v, I(Math.max(0, ...b[j].map(price))));
      const d = sub(b[j], target[j]);
      far = add(far, mul(d, d));
    }
    const power = axes.map((c) => {
      const light = sum(mass.first[c], mass.later[c]);
      if (!(light > 0 && receiver.color[c] > 0)) return 0;
      const beer = beerEnclosure(mul(sigma[c], sqrt(far))[1]);
      return Math.max(0, div(mul(mul(I(light), I(receiver.color[c])), beer), pi)[0]);
    });
    const height = { axis: g.a, sign: g.donorSign, plane: g.plane };
    if (whole && !cuts && g.uv.every(j=>b[j][0]===box[j][0]&&b[j][1]===box[j][1])) {
      // Keep the full aperture. For any later receiving range X and
      // departure Y, |X-Y|² <= |X-C|² + sum(w²+2w max|X-C|).
      // Apply that same law to a point, a hidden interval or the next
      // material's opening. No subset inherits the other proof's mean.
      const full = improved.map((extra,c) => {
        const light = sum(extra,sum(mass.first[c],mass.later[c]));
        return light && receiver.color[c] > 0
          ? Math.max(0,div(mul(I(light),I(receiver.color[c])),pi)[0]) : 0;
      });
      if (full.some(Boolean)) {
        const radius = b.map((r,j)=>I(Math.max(...sub(r,center[j]).map(Math.abs))));
        rows.push({box:target,restrict(cell,counts){
          if (counts) counts.apertureRanges = (counts.apertureRanges ?? 0) + 1;
          let V=zero, D=zero;
          for (const j of axes) {
            const d=I(Math.max(...sub(cell[j],center[j]).map(Math.abs))), w=radius[j];
            V=add(V,mul(w,add(w,mul(I(2),d))));
            const reach=add(w,d);
            D=add(D,mul(reach,reach));
          }
          const length=sqrt(D);
          const power=full.map((v,c)=>v?Math.max(0,mul(I(v),beerEnclosure(mul(sigma[c],length)[1]))[0]):0);
          return {box:cell,center,v:I(V[1]),height,gain:1,power};
        }});
      }
    }
    if (!power.some(Boolean)) continue;
    // Restrict to the guaranteed mass on each disjoint support. For
    // any common centre C, q_i(Y) <= |Y-C|² + v_i. Jensen can average
    // v_i under this very measure, even when the active proof changes.
    // The centre is free. Its floating choice has no proof obligation.
    const positive = parts.filter((p) => p.w.some(Boolean));
    const total = positive.reduce((s, p) => s + Math.max(...p.w), 0);
    const C = axes.map((j) =>
      I(positive.reduce((s, p) => s + (Math.max(...p.w) * (p.cell[j][0] + p.cell[j][1])) / 2, 0) / total),
    );
    const residual = axes.map(() => zero),
      weight = axes.map(() => zero);
    for (const { cell, w } of positive) {
      let delta = zero;
      for (const j of axes) {
        const cost = (x) => mul(sub(I(x), C[j]), sub(add(I(x), C[j]), mul(I(2), target[j])))[1];
        delta = add(delta, I(Math.max(...cell[j].map(cost))));
      }
      for (const c of axes)
        if (w[c]) {
          residual[c] = add(residual[c], mul(I(w[c]), delta));
          weight[c] = add(weight[c], I(w[c]));
        }
    }
    work.priced = (work.priced ?? 0) + positive.length;
    const V = Math.max(0, ...axes.map((c) => (power[c] ? div(residual[c], weight[c])[1] : 0)));
    // Retain one shape. Select by the guaranteed pupil-centre response.
    const score = (m, r) => target.reduce((s, [l, h], j) => s + (l / 2 + h / 2 - m[j][0]) ** 2, r);
    const better = score(C, V) < score(center, v[1]);
    if (better) work.shifted = (work.shifted ?? 0) + 1;
    if (cuts) work.oblique.positive = true;
    rows.push({ box: target, center: better ? C : center, v: I(better ? V : v[1]), height, gain: 1, power });
  }
  corners.delete(work);
  return prepareAlternatives(rows, work);
}

// Every certified landing after at least one intervening matte reflection
// absorbs pi*(1-rho)/rho times its outgoing radiance integral. These losses
// cannot also be primary terminal deaths. Keep their source and location.
// A general continuation with reward per unit absorbed power <= R receives
// at most R on the remainder, and only the local price on reserved mass.
export function reserveLandings(sides, reachByEmitter) {
  const owners = new Set(sides.map((s) => s.id + ',' + s.side)),
    work = {},
    rows = [];
  for (const [i, reach] of reachByEmitter)
    for (const s of sides) {
      if (!s.within || s.law) continue;
      const d = s.lamps[i]?.t.d;
      if (d?.axis === undefined || !d.qbox) continue;
      const box = d.qbox.map(([l, h], j) => (j === d.axis ? d.box[j] : [I(l)[1], I(h)[0]]));
      const q = reach.aperture(s, box, 1, owners, work);
      if (!q) continue;
      const loss = s.color.map((rho, c) =>
        rho > 0
          ? Math.max(0, div(mul(mul(pi, sub(I(1), I(rho))), I(sum(q.first[c], q.later[c]))), I(rho))[0])
          : 0,
      );
      if (loss.some(Boolean)) rows.push({ i, id: s.id, side: s.side, box, loss });
    }
  corners.delete(work);
  return {
    work,
    bind(weights, energy) {
      const paid = rows.map((r) => ({
        ...r,
        loss: r.loss.map((v, c) =>
          v && weights[r.i][c] ? Math.max(0, mul(I(v), I(weights[r.i][c]))[0]) : 0,
        ),
      }));
      const reserved = axes.map((c) => paid.reduce((v, r) => sum(v, r.loss[c]), 0));
      const remainder = reserved.map((m, c) => Math.max(0, sub(I(energy[c]), I(m))[1]));
      return {
        work: { ...work },
        paid,
        reserved,
        remainder,
        // The caller supplies verified reward caps on all remaining histories
        // and each owner. Never multiply a known loss by an unbounded price.
        price(global, local) {
          const caps = paid.map((r) => local(r.id, r.side, r.box, r.i));
          return axes.map((c) => {
            const R = global[c];
            if (!Number.isFinite(R)) return Infinity;
            if (!R) return 0;
            let bill = mul(I(R), I(energy[c]));
            for (const [j, r] of paid.entries()) {
              const p = caps[j]?.[c];
              if (p >= 0 && p < R) bill = sub(bill, mul(sub(I(R), I(p)), I(r.loss[c])));
            }
            return Math.max(0, bill[1]);
          });
        },
      };
    },
  };
}

// A sending aperture may touch the receiving *domain* while a requested
// position has a strictly positive separation. Price the full settled
// mass at that separation. For perpendicular sheets the projected kernel
// is H x / (pi (H²+x²+z²)²), maximised at z=0, x=H/sqrt(3).
// For parallel sheets a disk filled at the brightness ceiling maximises
// collection for any fixed mass. Blockers and absorption can only reduce it.
const crossPeak = div(I(9), mul(I(16), sqrt(I(3))));
export function positionLimit(a, b, box, meanUpper, peak, color, profile, flight) {
  const surfaceArea = (extent, axis) =>
    axes.reduce((s, j) => (j === axis ? s : mul(s, sub(I(extent[j][1]), I(extent[j][0])))), I(1));
  const area = surfaceArea(box, a);
  if (!(area[0] > 0)) return;
  const mean = meanUpper(area[0]);
  if (!mean) return;
  const M = mean.map((v) => (v > 0 ? mul(I(v), area) : zero));
  const hemisphere = a === b ? 1 : 0.5;
  function density(cell) {
    const distances = axes.map((j) => {
      const d = sub(cell[j], box[j]);
      return I(Math.max(0, d[0], -d[1]));
    });
    const h2 = mul(distances[a], distances[a]);
    const r2 = distances.reduce((s, d) => add(s, mul(d, d)), zero);
    let k = r2[0] > 0 ? div(I(hemisphere), mul(pi, r2))[1] : Infinity;
    if (a !== b && h2[0] > 0) k = Math.min(k, div(crossPeak, mul(pi, h2))[1]);
    return { k, h2 };
  }
  const whole = flight && density(flight.domain);
  function marginal(size) {
    if (!whole) return hemisphere;
    let cap = Number.isFinite(whole.k) ? Math.min(hemisphere, mul(size, I(whole.k))[1]) : hemisphere;
    if (a === b && whole.h2[0] > 0) cap = Math.min(cap, div(size, add(size, mul(pi, whole.h2)))[1]);
    return cap > 0 && Number.isFinite(cap) ? cap : hemisphere;
  }
  const forward = marginal(area),
    reverse = flight ? marginal(surfaceArea(flight.domain, b)) : hemisphere;
  // Averaging over receiving area A gives donor weights with mass <= F
  // and density <= R/A. The largest possible mean uses area FA/R. Fold
  // this dilation into the original profile across any number of flights.
  const priorArea = I(profile?.dilation ?? 1);
  const next = profile && {
    mean: profile.mean,
    scale: color.map((v, c) => mul(mul(I(forward), I(v)), I(profile.scale[c]))[1]),
    dilation: div(mul(priorArea, I(forward)), I(reverse))[0],
  };
  function subset(size) {
    if (!next || !(size > 0 && Number.isFinite(size))) return;
    return next.mean(size)?.map((v, c) => (v && next.scale[c] ? mul(I(v), I(next.scale[c]))[1] : 0));
  }
  function limit(cell) {
    const { k, h2 } = cell === flight?.domain ? whole : density(cell);
    // At one point the normalized density is bounded by k/F.
    const local = k > 0 && Number.isFinite(k) ? subset(div(mul(priorArea, I(forward)), I(k))[0]) : undefined;
    return M.map((m, c) => {
      if (!color[c] || !m[1] || !peak[c]) return 0;
      let v = Number.isFinite(k) && Number.isFinite(m[1]) ? mul(m, I(k))[1] : Infinity;
      if (a === b && h2[0] > 0 && Number.isFinite(peak[c]) && Number.isFinite(m[1])) {
        const B = I(peak[c]);
        const disk = div(mul(B, m), add(m, mul(pi, mul(h2, B))))[1];
        if (Number.isFinite(disk)) v = Math.min(v, disk);
      }
      return Math.min(local?.[c] ?? Infinity, Number.isFinite(v) ? mul(I(color[c]), I(v))[1] : Infinity);
    });
  }
  const uniform =
    flight &&
    limit(flight.domain).map((v, c) =>
      Math.min(
        v,
        flight.cap?.[c] ?? Infinity,
        Number.isFinite(peak[c]) ? mul(I(peak[c]), I(flight.norm[c]))[1] : Infinity,
      ),
    );
  limit.profile = next;
  limit.meanUpper = (areaLower) => {
    const local = next && subset(mul(I(areaLower), I(next.dilation))[0]);
    return M.map((m, c) => {
      if (!color[c] || !m[1]) return 0;
      const total =
        areaLower > 0 && Number.isFinite(m[1])
          ? div(mul(m, mul(I(reverse), I(color[c]))), I(areaLower))[1]
          : Infinity;
      return Math.min(total, local?.[c] ?? Infinity, uniform?.[c] ?? Infinity);
    });
  };
  return limit;
}

// Continue the same positive comparison across a later change of owner.
// Restrictions on the physical source are applied before any moment.
// Only unconditional radial laws may be used here. Their windows can
// overlap, so select one law per disjoint part and channel.
export function continueDepth(rows, next, ranges, sigma, work) {
  const { g, receiver, support, inner } = next;
  if (!inner || !rows.length) return;
  const box = inner.map((r) => r.slice());
  if (ranges)
    g.uv.forEach((j, k) => (box[j] = [Math.max(box[j][0], ranges[k][0]), Math.min(box[j][1], ranges[k][1])]));
  if (g.uv.some((j) => box[j][0] >= box[j][1])) return;
  const tilted = obliqueDeparture(g, box, work);
  const opening = tilted ?? (support.open.length === 1 ? support.open[0] : undefined);
  if (!opening) return;
  const laws = rows.flatMap((r) =>
    r.send || r.restrict || r.gain !== 1 ? [] : (r.windows ?? [r.box]).map((b) => ({ ...r, box: b })),
  );
  const parts = [];
  for (const cut of opening.cuts ?? [opening.source]) {
    const cell = box.map(([l, h], j) =>
      j === g.a ? box[j] : [Math.max(l, cut[j][0]), Math.min(h, cut[j][1])],
    );
    if (g.uv.some((j) => cell[j][0] >= cell[j][1])) continue;
    unionMass(laws, g.a, cell, work, { ...g, take: (cell, w, chosen) => parts.push({ cell, w, chosen }) });
  }
  corners.delete(work);
  return depthDeparture(parts, g, opening.target, receiver.color, sigma, work);
}

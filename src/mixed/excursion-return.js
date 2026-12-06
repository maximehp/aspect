import { tangentAir } from './tangent-air-return.js';
import { hemisphereReturn } from './hemisphere-return.js';
// Weighted mixed reflection in a clear rectangular prism. See
// mixed-excursions.md for the killed Poisson comparison and its scope.
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
const O = I(0),
  E = I(1),
  two = I(2),
  axes = [0, 1, 2];
const sub = (x, y) => add(x, [-y[1], -y[0]]),
  scale = (k, x) => mul(I(k), x);
const sq = (x) => mul(x, x),
  width = ([a, b]) => sub(I(b), I(a)),
  mid = ([a, b]) => scale(0.5, add(I(a), I(b)));
const expNeg = (x) => [beerEnclosure(Math.max(0, x[1]))[0], beerEnclosure(Math.max(0, x[0]))[1]];
const positive = (x) => (Number.isFinite(x[0]) ? Math.max(0, x[0]) : 0);
const clip = (a, b) => a.map(([l, h], j) => [Math.max(l, b[j][0]), Math.min(h, b[j][1])]);
const far = (a, b) => {
  const x = sub(a, b);
  return sq(I(Math.max(-x[0], x[1])));
};
// Only elementary sine evaluation. Uniform Taylor remainder on [0,pi].
// The transport uses one exact eigenfunction selected by the physical walls.
function cos(x) {
  const u = sq(x);
  let term = E,
    total = E;
  for (let j = 1; j <= 14; j++) {
    term = div(mul(term, u), I(2 * j * (2 * j - 1)));
    total = j % 2 ? sub(total, term) : add(total, term);
  }
  const error = div(mul(term, u), I(30 * 29))[1];
  return add(total, [-error, error]);
}
function weightedWidth([a, b], domain) {
  const k = div(pi, width(domain)),
    f = (x) => cos(mul(k, sub(I(x), I(domain[0]))));
  return I(positive(div(sub(f(a), f(b)), k)));
}
// exp moments J_n = integral_0^H z^n exp(-k z) dz.
// k>0. If cancellation prevents a proof use zero on the subsequent read.
function moments(k, H) {
  const h = I(H),
    e = expNeg(mul(k, h)),
    j = [div(sub(E, e), k)];
  let power = E;
  for (let n = 1; n <= 3; n++) {
    power = mul(power, h);
    j.push(div(sub(scale(n, j[n - 1]), mul(power, e)), k));
  }
  return j;
}
export function excursionLaw(domain, H, rho, scatter, sigma) {
  if (!(rho > 0 && scatter > 0 && H > 0)) return;
  // m=2 sigma. exp(-sigma r) >= c (1+m r) exp(-m r)
  // with c=exp(1/2)/2, at sigma r=1/2.
  const c = I(positive(div(I(0.5), beerEnclosure(0.5))));
  const w = domain.map(width),
    s = sqrt(w.reduce((t, x) => add(t, sq(div(pi, x))), sq(scale(2, sigma))));
  const b = scale(0.5, scale(scatter, c)),
    a = scale(2 * rho, c);
  const k = sqrt(mul(s, sub(s, scale(2, b))));
  if (!(k[0] > 0)) return;
  const h = I(H),
    e = expNeg(mul(k, h)),
    p = add(s, k),
    n = sub(s, k);
  const den = sub(sq(p), sq(mul(n, e)));
  const q = div(mul(scale(2, mul(s, b)), sub(E, sq(e))), den);
  const r = mul(a, q),
    loss = sub(E, r);
  if (!(loss[0] > 0 && r[0] > 0)) return;
  const total = div(E, loss),
    returned = mul(r, total);
  // g(z) = gain [ p exp(-kz) - n exp(-kH) exp(-k(H-z)) ].
  const gain = div(scale(2, mul(mul(s, b), total)), den);
  const J = moments(k, H);
  const rev1 = sub(mul(h, J[0]), J[1]);
  const rev3 = sub(
    add(mul(mul(sq(h), h), J[0]), scale(3, mul(h, J[2]))),
    add(scale(3, mul(sq(h), J[1])), J[3]),
  );
  const moment = (m, rev) => mul(gain, sub(mul(p, J[m]), mul(mul(n, e), rev)));
  const first = moment(1, rev1),
    third = moment(3, rev3);
  const diameter = sqrt(w.reduce((t, x) => add(t, sq(x)), sq(h)));
  const T = expNeg(mul(sigma, diameter));
  const radius = div(scale(3, sq(I(Math.max(...w.map((x) => x[1]))))), sq(pi));
  return {
    s,
    b,
    k,
    q,
    r,
    returned,
    gain,
    p,
    n,
    e,
    first,
    third,
    T,
    radius,
    gas(z) {
      if (z[0] < 0 || z[1] > H) return O;
      const f = mul(p, expNeg(mul(k, z))),
        g = mul(mul(n, e), expNeg(mul(k, sub(h, z))));
      return mul(gain, sub(f, g));
    },
  };
}
// The half-ball kernel is decreasing and convex in squared lateral
// distance. Both pieces have the same value and derivative at d=R.
// A product with the decreasing convex Beer factor stays convex.
function localReturn(f, cell, uv, R, sigma, counts) {
  if (!f || !(R > 0)) return 0;
  const q = I(uv.reduce((v, j, k) => add(v, far(cell[j], f.mean[k])), f.variance)[1]);
  if (!(q[0] > 0 && Number.isFinite(q[0]))) return 0;
  if (counts) counts.localRoots = (counts.localRoots ?? 0) + 1;
  const d = sqrt(q),
    r = I(R);
  const near = sub(div(E, d), div(two, scale(3, r)));
  const farValue = div(sq(r), scale(3, mul(q, d)));
  // The near continuation lies below the outer law everywhere.
  const kernel = d[0] >= R ? farValue : near;
  const T = expNeg(mul(sigma, add(d, div(scale(4, r), I(3)))));
  return positive(scale(f.power, mul(T, kernel)));
}
function lateralMeasure(terms, c, rho, scatter) {
  const mass = terms.reduce((x, t) => add(x, t.power[c]), O);
  if (!(mass[0] > 0)) return;
  const average = (f) =>
    div(
      terms.reduce((x, t) => add(x, mul(t.power[c], f(t))), O),
      mass,
    );
  const mean = [0, 1].map((j) => average((t) => t.mean[j]));
  const variance = average((t) =>
    t.mean.reduce((x, m, j) => add(x, sq(magnitude(sub(m, mean[j])))), t.variance),
  );
  const power = positive(div(scale(scatter, scale(rho, mass)), scale(4, pi)));
  return { mean, variance, power, mass: mass[0] };
}
const magnitude = ([l, h]) => [Math.max(0, l, -h), Math.max(-l, h)];
export function excursionReturns(volumes, sides, inside, sigma, scatter) {
  const start = performance.now(),
    bySide = new Map(),
    work = { ports: 0, strips: 0, products: 0, closures: 0, retained: 0 };
  const lookup = new Map(sides.map((s) => [[s.id, s.side].join(','), s]));
  // Alternative whole footprints. Their bright and moving portions
  // are disjoint within a footprint. Never add them to the old strips.
  const footprints = new Map();
  for (const target of sides)
    for (const [i, { t }] of target.lamps.entries())
      for (const link of t.sheetDonors ?? []) {
        const f = link.op.operands?.foot;
        const key = [link.id, link.side, i].join(',');
        if (f?.swept && !footprints.has(key)) footprints.set(key, [...f.lower, ...f.swept()]);
      }
  work.sweeps = work.restrictions = work.improved = 0;
  const widths = new Map();
  const weighted = (r, domain) => {
    const key = [...r, ...domain].join(',');
    if (!widths.has(key)) widths.set(key, weightedWidth(r, domain));
    return widths.get(key);
  };
  for (const prism of volumes ?? []) {
    for (const { p, stop } of prism.faces) {
      const side = lookup.get([p.id, p.side].join(','));
      if (!side || p.plane < inside[p.a][0] || p.plane > inside[p.a][1]) continue;
      work.ports++;
      const box = clip(stop, inside),
        domain = p.uv.map((j) => box[j]);
      const H = width(clip(prism.box, inside)[p.a])[0];
      if (!(H > 0 && domain.every(([l, h]) => l < h))) continue;
      for (const [i, { t }] of side.lamps.entries()) {
        if (t.fields.length !== 1) continue;
        const project = (rows) => {
          const drive = axes.map(() => O);
          const terms = [];
          for (const row of rows) {
            work.strips++;
            const extent = clip(row.box, box);
            if (!p.uv.every((j) => extent[j][0] < extent[j][1])) continue;
            let mass = E,
              area = E,
              variance = O;
            const mean = [];
            for (const j of p.uv) {
              if (!row.restrict || row.x !== j) {
                const w = width(extent[j]);
                area = mul(area, w);
                mean.push(mid(extent[j]));
                variance = add(variance, div(sq(w), I(12)));
                mass = mul(mass, weighted(extent[j], box[j]));
                continue;
              }
              work.sweeps++;
              const full = extent[j].every((v, k) => v === row.box[j][k]);
              if (!full) work.restrictions++;
              const moments = full ? row.moments : row.restrict(extent[j]);
              if (!moments) {
                mass = area = O;
                break;
              }
              // sin(pi*u) >= pi*u*(1-u). The exposure moments are
              // relative to the left endpoint of the restricted extent.
              const x = I(extent[j][0]),
                a = sub(x, I(box[j][0])),
                b = sub(I(box[j][1]), x);
              const [m, n, q] = moments;
              if (!(m[0] > 0)) {
                mass = area = O;
                break;
              }
              const shift = div(n, m);
              mean.push(add(x, shift));
              area = mul(area, m);
              variance = add(variance, sub(div(q, m), sq(magnitude(shift))));
              const value = sub(add(mul(mul(a, b), m), mul(sub(b, a), n)), q);
              mass = mul(mass, I(positive(div(mul(pi, value), sq(width(box[j]))))));
            }
            for (const c of axes) drive[c] = add(drive[c], scale(row.unit[c], mass));
            if (area[0] > 0) terms.push({ mean, variance, power: row.unit.map((x) => scale(x, area)) });
            work.products++;
          }
          return { drive, local: axes.map((c) => lateralMeasure(terms, c, side.color[c], scatter[c])) };
        };
        const original = project(t.lit),
          other = project(footprints.get([p.id, p.side, i].join(',')) ?? []);
        const drive = original.drive.map((x, c) => (other.drive[c][0] > x[0] ? other.drive[c] : x));
        const local = original.local.map((x, c) =>
          (other.local[c]?.mass ?? 0) > (x?.mass ?? 0) ? other.local[c] : x,
        );
        if (drive.some((x, c) => x !== original.drive[c])) work.improved++;
        if (!drive.some((x) => x[0] > 0)) continue;
        const key = JSON.stringify([box, H, side.color, sigma, scatter]);
        const cache = (prism.excursion ??= new Map());
        const id = [p.id, p.side].join(',');
        let laws = cache.get(id)?.key === key ? cache.get(id).laws : undefined;
        if (!laws) {
          laws = axes.map((c) => excursionLaw(domain, H, side.color[c], scatter[c], sigma[c]));
          work.closures += 3;
          cache.set(id, { key, laws });
        } else work.reused = (work.reused ?? 0) + 3;
        const weight = laws.map((l, c) => (l ? positive(mul(l.returned, drive[c])) : 0));
        const shape = laws.map((l, c) => {
          if (!(l?.first[0] > 0 && l.third[1] > 0)) return;
          const v = add(l.radius, div(l.third, l.first))[1];
          const power = positive(div(scale(side.color[c], mul(mul(l.T, l.first), drive[c])), pi));
          if (power && Number.isFinite(v) && v > 0) return { v, power };
        });
        if (!bySide.has(side)) bySide.set(side, []);
        bySide.get(side).push({
          i,
          H,
          prism,
          volume: clip(prism.box, inside),
          p,
          axis: p.a,
          uv: p.uv,
          box,
          center: box.map(mid),
          uniform: t.lit
            .map((row) => ({ box: p.uv.map((j) => clip(row.box, box)[j]), unit: row.unit }))
            .filter((row) => row.box.every(([l, h]) => l < h)),
          drive,
          laws,
          weight,
          shape,
          local,
        });
        work.retained++;
      }
    }
  }
  // A final clear departure changes the last owner. Factor everything
  // independent of the new receiving position, including conservative
  // Beer on the maximum possible terminal distance. Overlapping prisms
  // compete within one owner. Distinct penultimate owners add.
  const outputs = new Map();
  work.departures = 0;
  for (const [source, rows] of bySide)
    for (const r of rows)
      for (const dest of r.prism.faces) {
        if (dest.p.id === source.id) continue;
        const target = lookup.get([dest.p.id, dest.p.side].join(','));
        const a = dest.p.a;
        const h =
          a === r.axis ? scale(dest.p.sign, sub(r.box[a], I(dest.p.plane))) : div(width(r.box[a]), pi);
        if (!(h[0] > 0)) continue;
        const d = sqrt(r.box.reduce((x, b, j) => add(x, far(b, dest.stop[j])), O));
        const gain = axes.map((c) =>
          positive(div(scale(target.color[c], mul(I(r.weight[c]), mul(expNeg(mul(sigma[c], d)), h))), pi)),
        );
        if (!gain.some(Boolean)) continue;
        if (!outputs.has(target)) outputs.set(target, new Map());
        const owners = outputs.get(target);
        if (!owners.has(source)) owners.set(source, []);
        owners.get(source).push({ dest, r, gain });
        work.departures++;
      }
  work.weightedWidths = widths.size;
  work.ms = performance.now() - start;
  return {
    work,
    // The last matte return may illuminate a new inward face. A side
    // wall has H(y)>=width*sin(pi*u)/pi over the entire launching port.
    // This keeps a positive projection even at a shared edge.
    onto(r, id, sign, cell, color) {
      const dest = r.prism.faces.find((f) => f.p.id === id && f.p.side === sign);
      if (
        !dest ||
        dest.p.id === r.p.id ||
        !dest.p.uv.every((j) => cell[j][0] >= dest.stop[j][0] && cell[j][1] <= dest.stop[j][1])
      )
        return;
      const a = dest.p.a,
        along = a === r.axis;
      const H = scale(r.p.sign, sub(cell[r.axis], I(r.p.plane)));
      const h = along ? scale(dest.p.sign, sub(r.box[a], I(dest.p.plane))) : div(width(r.box[a]), pi);
      if (!(h[0] > 0 && H[0] > 0)) return;
      const q = axes.reduce((v, j) => add(v, far(cell[j], r.box[j])), O);
      const d = sqrt(q);
      return axes.map((c) =>
        positive(
          div(scale(color[c], mul(I(r.weight[c]), mul(expNeg(mul(sigma[c], d)), mul(H, h)))), mul(pi, sq(q))),
        ),
      );
    },
    // Integrate a clear final departure over an arbitrary inscribed
    // aperture. Its emitting owner is also the first matte, whereas
    // a parallel gap starts at the opposite face. The two may add.
    area(s, i, box, area, owners) {
      const out = [0, 0, 0];
      if (!box || !(area > 0)) return out;
      for (const [owner, rows] of outputs.get(s) ?? []) {
        if (!owners.has([owner.id, owner.side].join(','))) continue;
        const best = [0, 0, 0];
        for (const { dest, r, gain } of rows) {
          if (r.i !== i) continue;
          const part = clip(box, dest.stop);
          if (!dest.p.uv.every((j) => part[j][0] < part[j][1])) continue;
          part[dest.p.a] = I(dest.p.plane);
          const H = scale(r.p.sign, sub(mid(part[r.axis]), I(r.p.plane)));
          const size = dest.p.uv.reduce((x, j) => mul(x, width(part[j])), E);
          const q = axes.reduce((x, j) => add(x, far(part[j], r.box[j])), O);
          const factor = div(mul(H, size), mul(I(area), sq(q)));
          for (const c of axes) best[c] = Math.max(best[c], positive(scale(gain[c], factor)));
        }
        for (const c of axes) if (best[c]) out[c] = positive(add(I(out[c]), I(best[c])));
      }
      return out;
    },
    tangent(s, i, cell, work) {
      const out = [0, 0, 0];
      for (const rows of outputs.get(s)?.values() ?? []) {
        const best = [0, 0, 0];
        for (const { dest, r } of rows)
          if (r.i === i) {
            if (work) work.tests = (work.tests ?? 0) + 1;
            const v = tangentAir(r, dest, cell, s.color, sigma, scatter, work);
            if (v) for (const c of axes) best[c] = Math.max(best[c], v[c]);
          }
        for (const c of axes) if (best[c]) out[c] = positive(add(I(out[c]), I(best[c])));
      }
      return out;
    },
    hemisphere(s, i, cell, work) {
      const out = [0, 0, 0];
      for (const r of bySide.get(s) ?? [])
        if (r.i === i) {
          const v = hemisphereReturn(r, cell, sigma, scatter, s.color, work);
          for (const c of axes) out[c] = Math.max(out[c], v[c]);
        }
      return out;
    },
    rows: (s) => bySide.get(s) ?? [],
    departure(s, i, cell, repeat, counts, tangent) {
      const out = [0, 0, 0];
      for (const rows of outputs.get(s)?.values() ?? []) {
        const best = [0, 0, 0],
          single = [0, 0, 0],
          again = [0, 0, 0];
        for (const { dest, r, gain } of rows) {
          if (r.i !== i) continue;
          if (counts) counts.tests = (counts.tests ?? 0) + 1;
          if (!dest.p.uv.every((j) => cell[j][0] >= dest.stop[j][0] && cell[j][1] <= dest.stop[j][1]))
            continue;
          if (tangent) {
            const v = tangentAir(r, dest, cell, s.color, sigma, scatter, counts);
            if (v) for (const c of axes) single[c] = Math.max(single[c], v[c]);
          }
          const H = scale(r.p.sign, sub(cell[r.axis], I(r.p.plane)));
          if (!(H[0] > 0)) continue;
          const q = axes.reduce((v, j) => add(v, far(cell[j], r.box[j])), O);
          const factor = div(H, sq(q));
          if (counts) counts.departures = (counts.departures ?? 0) + 1;
          for (const c of axes)
            if (gain[c]) {
              const amount = positive(scale(gain[c], factor));
              best[c] = Math.max(best[c], amount);
              again[c] = Math.max(again[c], positive(scale(amount, r.laws[c].r)));
            }
        }
        for (const c of axes) {
          if (best[c]) out[c] = positive(add(I(out[c]), I(best[c])));
          if (single[c]) tangent[c] = positive(add(I(tangent[c]), I(single[c])));
          if (again[c]) repeat[c] = positive(add(I(repeat[c]), I(again[c])));
        }
      }
      return out;
    },
    // The initial supply and all these self returns involve one matte
    // owner and at least one gas collision. Other gas proofs can overlap.
    lower(s, i, cell, counts, repeat, single) {
      const out = [0, 0, 0];
      for (const r of bySide.get(s) ?? []) {
        if (r.i !== i) continue;
        if (counts) counts.tests = (counts.tests ?? 0) + 1;
        if (!r.uv.every((j) => cell[j][0] >= r.box[j][0] && cell[j][1] <= r.box[j][1])) continue;
        let R = r.H;
        if (single)
          for (const j of r.uv)
            R = Math.min(R, sub(I(cell[j][0]), I(r.box[j][0]))[0], sub(I(r.box[j][1]), I(cell[j][1]))[0]);
        const d = r.uv.reduce((x, j) => add(x, far(cell[j], r.center[j])), O);
        for (const c of axes) {
          if (single)
            single[c] = Math.max(single[c], localReturn(r.local[c], cell, r.uv, R, sigma[c], counts));
          const f = r.shape[c];
          if (!f) continue;
          const q = add(I(f.v), d);
          if (counts) counts.roots = (counts.roots ?? 0) + 1;
          const amount = positive(div(I(f.power), mul(q, sqrt(q))));
          out[c] = Math.max(out[c], amount);
          if (repeat) repeat[c] = Math.max(repeat[c], positive(scale(amount, r.laws[c].r)));
        }
      }
      return out;
    },
  };
}

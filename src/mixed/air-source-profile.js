// A support plane gives an affine lower distance along the entire flight.
// Integrate min(1,r²/d²) on the positive side, extended by one on the
// other side. The divided difference stays finite for a parallel flight.
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
import { flightEdges, admittedFlight, flightPoint } from './flight-admission.js';
import { sweptAperture } from './swept-aperture.js';
import { flightPower, sharedFlightPower } from './flight-power.js';
import { lineOccupation } from './line-occupation.js';
import { closedPlanePorts } from './planar-port.js';
import { jointApertureCone } from './joint-aperture-cone.js';
const axes = [0, 1, 2];
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const times = (a, b) => (a && b ? mul(I(a), I(b))[1] : 0);
const sum = (a, b) => (a && b ? add(I(a), I(b))[1] : a || b);
const ratio = (a, b) => (!a ? 0 : b > 0 ? div(I(a), I(b))[1] : Infinity);
export function meanDistanceCap(x, y, r) {
  const a = Math.min(x, y),
    b = Math.max(x, y);
  if (!(b > r)) return 1;
  if (a >= r && a > 0) {
    const value = times(ratio(r, a), ratio(r, b));
    return Number.isFinite(value) ? Math.min(1, value) : 1;
  }
  const gap = sub(I(b), I(r));
  if (gap[0] <= 0) return 1;
  const removed = mul(div(gap, I(b)), div(gap, sub(I(b), I(a))));
  const value = sub(I(1), removed)[1];
  return Number.isFinite(value) ? Math.max(0, Math.min(1, value)) : 1;
}

// With peak L and integrated radiance <= pi*r²*L, a disk directly
// below the eye maximizes solid angle on a plane. Its normalized
// hemisphere mass is 1-|h|/hypot(h,r). Average over affine height.
// If a crossing is possible, centring the shortest possible span on
// zero dominates every translation, including uncertain contact.
export function planeFlightMass(a, b, radiusSquared) {
  if (radiusSquared === 0) return 0;
  if (!(radiusSquared > 0 && Number.isFinite(radiusSquared))) return 1;
  let x, y;
  if (a[0] >= 0 && b[0] >= 0) {
    x = a[0];
    y = b[0];
  } else if (a[1] <= 0 && b[1] <= 0) {
    x = -a[1];
    y = -b[1];
  } else {
    const span = Math.max(0, sub(a, b)[0], sub(b, a)[0]);
    x = 0;
    y = Math.max(0, mul(I(span), I(0.5))[0]);
  }
  if (!(x + y > 0)) return 1;
  const radial = (h) => sqrt(add(mul(I(h), I(h)), I(radiusSquared)));
  const denominator = add(radial(x), radial(y));
  if (!(denominator[0] > 0 && Number.isFinite(denominator[1]))) return 1;
  return Math.max(0, Math.min(1, sub(I(1), div(add(I(x), I(y)), denominator))[1]));
}

function distances(owner, p, q) {
  const pairs = [];
  for (const j of axes) {
    const [lo, hi] = owner.box[j];
    if (p[j][1] < lo || q[j][1] < lo) pairs.push([sub(I(lo), p[j])[0], sub(I(lo), q[j])[0]]);
    if (p[j][0] > hi || q[j][0] > hi) pairs.push([sub(p[j], I(hi))[0], sub(q[j], I(hi))[0]]);
  }
  const g = owner.g;
  if (g && g.unit.filter((v) => v[0] || v[1]).length > 1) {
    const signed = (x) => axes.reduce((s, j) => add(s, mul(g.unit[j], sub(x[j], g.origin[j]))), I(0));
    const a = signed(p),
      b = signed(q);
    pairs.push([a[0], b[0]], [-a[1], -b[1]]);
  }
  return pairs;
}

function bodyPupil(body, p, q, kernel) {
  const ball = kernel(body.center).ball(body.radius);
  const angle = body.law?.flightAngle?.(p, q);
  return angle ? Math.min(ball, ratio(angle[1], mul(I(4), pi)[0])) : ball;
}

// Both clear legs, from the last redirect to the scatter and from
// there to the receiving end, stay inside the convex gas. Their total
// length dominates the straight endpoint distance for every scatter.
function brokenFlight(box, eye, sigma) {
  const square = box.reduce((sum, r, j) => {
    const d = sub(r, eye[j]),
      v = I(Math.max(0, d[0], -d[1]));
    return add(sum, mul(v, v));
  }, I(0));
  const length = sqrt(square);
  return sigma.map((s) => Math.min(1, beerEnclosure(Math.max(0, mul(length, s)[0]))[1]));
}
function redirectArea(b) {
  if (b.g) return b.g.area;
  if (b.box.sphere) return times(pi[1], times(b.radius, b.radius));
  // Projected area of the enclosing box, maximized over directions.
  const widths = b.box.map(([l, h]) => sub(I(h), I(l)));
  return sqrt(
    axes.reduce((s, j) => {
      const a = mul(widths[j], widths[(j + 1) % 3]);
      return add(s, mul(a, a));
    }, I(0)),
  )[1];
}

// Classify by the last change of direction. Straight passage through
// any number of plates stays with its physical source. Only the reflected
// fraction needs an image. This also applies when the chord ends on glass.
export function reflectedFlightSupply(plane, index, redirects, donors, emitters, lamps, continuations) {
  const { g } = plane,
    edges = flightEdges(g);
  const height = (box) => axes.reduce((s, j) => add(s, mul(g.unit[j], sub(box[j], g.origin[j]))), I(0));
  const negate = (h) => [-h[1], -h[0]];
  const reflected = (p, h) => p.map((x, j) => sub(x, mul(mul(I(2), h), g.unit[j])));
  function gain(box, depth) {
    if (!plane.plate || !(depth > 0)) return 1;
    const far = sqrt(
      axes.reduce((s, j) => {
        const d = sub(box[j], g.box[j]),
          r = I(Math.max(-d[0], d[1]));
        return add(s, mul(r, r));
      }, I(0)),
    )[1];
    const cosine = far > 0 ? Math.min(1, div(I(depth), I(far))[0]) : 0;
    return plane.plate.range([cosine, 1], true)[1];
  }
  function side(sign) {
    const signed = (h) => (sign > 0 ? h : negate(h));
    function target(r) {
      const h = signed(height(r.box));
      if (h[1] <= 0) return;
      const cone = jointApertureCone(g, r.box, r.g?.chart);
      return { r, h, cone, offsets: edges.map((f) => f(r.box)), gain: gain(r.box, h[0]) };
    }
    const pupils = redirects.flatMap((r, k) => (k === index ? [] : [target(r)])).filter(Boolean);
    const sources = emitters.map((e, i) =>
      !plane.plate && lamps[i].first.some((f) => f.id === plane.i && f.gate)
        ? target({ g: e, box: e.box })
        : undefined,
    );
    const sheets = donors.map(target).filter(Boolean);
    const gap = Math.min(...sheets.map((t) => Math.max(0, t.h[0])));
    const price = axes.map((c) => Math.max(0, ...sheets.map((t) => t.r.price[c])));
    return (p, q, a, b, kernel, admits) => {
      const x = signed(a),
        y = signed(b);
      if (x[1] <= 0 && y[1] <= 0) return;
      // Contact uncertainty can admit the opposite face at just one
      // endpoint. Charge only the fraction that can lie on this side.
      const low = Math.min(x[1], y[1]),
        high = Math.max(x[1], y[1]);
      const active = low < 0 ? Math.min(1, ratio(high, sub(I(high), I(low))[0])) : 1;
      const limit = times(0.5, active);
      const observerGain = gain(
        p.map((v, j) => [Math.min(v[0], q[j][0]), Math.max(v[1], q[j][1])]),
        Math.min(x[0], y[0]),
      );
      const admission = admittedFlight(edges, p, q, x, y);
      function restrict(t) {
        const initial = admission(t.offsets, t.h);
        if (!initial) return;
        const range = t.cone ? t.cone.clip(p, q, initial) : initial;
        if (!range || range[0] >= range[1]) return;
        const [lo, hi] = range;
        if (!lo && hi === 1) return { fraction: 1, kernel, p, q };
        const u = flightPoint(p, q, lo),
          v = flightPoint(p, q, hi);
        return {
          p: u,
          q: v,
          fraction: Math.min(1, sub(I(hi), I(lo))[1]),
          kernel: flightPower(u, v),
        };
      }
      function pupil(t) {
        if (!t) return 0;
        const part = restrict(t);
        if (!part) return 0;
        const { r } = t;
        const mass = (f) =>
          r.g
            ? Math.min(0.5, times(ratio(r.g.area, mul(I(4), pi)[0]), f(r.box).price))
            : f(r.center).ball(r.radius);
        const width = t.cone?.cosineWidth(p, x[0], q, y[0]) ?? 1;
        const value = times(
          part.fraction,
          Math.min(times(0.5, width), r.g ? mass(part.kernel) : bodyPupil(r, part.p, part.q, part.kernel)),
        );
        return times(
          Math.min(observerGain, t.gain),
          part.kernel === kernel ? value : Math.min(value, mass(kernel)),
        );
      }
      let redirected = 0;
      const folded = [];
      for (const t of pupils) {
        if (admits && (t.r.g || !admits(t.r.box))) continue;
        const cap = pupil(t);
        if (!cap) continue;
        const prior = continuations?.get(t.r);
        if (prior) folded.push({ cap, read: prior(p, q) });
        else redirected = sum(redirected, cap);
      }
      const direct = sources.map((t) => (admits && t && !admits(t.r.box) ? 0 : pupil(t)));
      // One physical absorption allowance across all admitted donors.
      // Each unit buys the largest surviving image kernel, even when
      // several parts of the flight see different owners.
      const rates = [0, 0, 0];
      for (const t of sheets) {
        if (admits && !admits(t.r.box)) continue;
        const part = restrict(t);
        if (!part) continue;
        const local = times(part.fraction, part.kernel(t.r.box).price);
        const inverse = part.kernel === kernel ? local : Math.min(local, kernel(t.r.box).price);
        for (const c of axes)
          rates[c] = Math.max(rates[c], times(Math.min(observerGain, t.gain), times(inverse, t.r.price[c])));
      }
      return (i, c, Q, air) => {
        // The entire virtual flight has the same length. Its ordinary
        // air and absorption comparisons therefore apply before either
        // aperture clips it. Compare with the original two-plane cap.
        let previous = redirected;
        for (const f of folded) previous = sum(previous, Math.min(f.cap, f.read(i, c, Q, air)));
        let diffuse = 0;
        if (gap !== Infinity && price[c]) {
          const scale = ratio(times(Q, price[c]), mul(I(2), mul(pi, pi))[0]);
          diffuse = Number.isFinite(scale)
            ? times(0.5, meanDistanceCap(add(I(gap), I(x[0]))[0], add(I(gap), I(y[0]))[0], sqrt(I(scale))[1]))
            : 0.5;
        }
        const total = Math.min(
          times(observerGain, limit),
          sum(
            sum(previous, direct[i]),
            sum(
              Math.min(times(observerGain, diffuse), ratio(times(Q, rates[c]), mul(I(4), mul(pi, pi))[0])),
              times(observerGain, air),
            ),
          ),
        );
        return plane.plate ? total : times(plane.color[c], total);
      };
    };
  }
  const sides = [side(1), side(-1)];
  return (p, q, admits) => {
    const a = height(p),
      b = height(q),
      u = reflected(p, a),
      v = reflected(q, b),
      kernel = flightPower(u, v);
    const active = sides.map((f) => f(u, v, a, b, kernel, admits)).filter(Boolean);
    return (i, c, Q, air) => active.reduce((s, f) => sum(s, f(i, c, Q, air)), 0);
  };
}

// Share side geometry across direct and twice-reflected reads. A closed
// predecessor accepts only nonplanar owners, so these links terminate.
export function planarFlightSupply(planes, redirects, donors, emitters, lamps) {
  const ports = closedPlanePorts(planes);
  const prior = planes.map(() => new Map());
  const laws = planes.map((plane, k) =>
    reflectedFlightSupply(plane, k, redirects, donors, emitters, lamps, prior[k]),
  );
  ports.forEach((links, i) => {
    for (const [j, admits] of links) prior[i].set(redirects[j], (p, q) => laws[j](p, q, admits));
  });
  return laws;
}

// All competing predecessors share the same passive angular measure.
// Fill its brightest allowed portions first, including plate splitting.
// This works on either a projected receiver pupil or the product of
// uniform chord length and unprojected direction at a gas collision.
export function occupiedBrightness(capacity, background, direct, relays, levels) {
  let value = 0;
  for (const row of levels) {
    if (row.value <= background) break;
    const mass = Math.min(capacity, row.index === -1 ? direct : times(relays[row.index], row.gain));
    value = sum(value, times(mass, row.value));
    if (mass === capacity) return value;
    capacity = sub(I(capacity), I(mass))[1];
  }
  return sum(value, times(capacity, background));
}

// The first uninterrupted solid/mirror encounter tags a disjoint supply.
// After that encounter classify the direction incident at the last air
// scatter by its preceding event. Its angular mean comes from a finite
// redirector, a power-limited donor, or air itself. For air the full line
// kernel is pi/b, giving pi/4 times the projected line ceiling.
export function airSourceProfile(geometry, weights, projected, medium, compareOccupation = false) {
  const { lamps, planes, bodies, donors, linePower } = geometry;
  if (!lamps || !linePower) return;
  const redirects = [...planes.map(({ g }) => ({ g, box: g.box })), ...bodies];
  const owners = [...redirects, ...donors];
  const areas = redirects.map(redirectArea);
  const sigma = axes.map((c) => add(I(medium.scattering[c]), I(medium.absorption[c])));
  const planar = planarFlightSupply(planes, redirects, donors, geometry.emitters, lamps);
  const apertures = planes.map(({ g: { chart } }) =>
    sweptAperture(chart.center.map(I), chart.axisU.map(I), chart.axisV.map(I)),
  );
  const albedo = axes.map((c) =>
    Math.min(1, ratio(medium.scattering[c], add(I(medium.scattering[c]), I(medium.absorption[c]))[0])),
  );
  const bands = weights.map((rgb, i) =>
    rgb.map((power, c) => {
      const lamp = lamps[i],
        Q = lamp.exceptional[c];
      if (!power || !albedo[c]) return;
      const common = lamp.commonAir[c];
      if (!Q) return { power, common };
      const profiles = owners.map((owner, k) => {
        const diffuse = k >= redirects.length;
        const cap = diffuse ? times(owner.g?.unit ? 0.5 : 1, owner.rho[c]) : 0.5;
        if (!cap) return;
        const coefficient = diffuse
          ? ratio(times(Q, owner.price[c]), mul(I(4), mul(pi, pi))[0])
          : ratio(areas[k], mul(I(4), pi)[0]);
        const price = diffuse ? ratio(owner.price[c], mul(I(4), mul(pi, pi))[0]) : 0;
        const scale = ratio(coefficient, cap);
        // cap = L/2 and coefficient = integral(L dA)/(4 pi).
        const disk = diffuse && owner.g?.unit && Number.isFinite(scale) ? 2 * scale : undefined;
        return { cap, price, r: sqrt(I(scale))[1], disk };
      });
      const occupation = lineOccupation(times(Q, linePower.launches[c]), 1, medium.scattering[c]);
      const point = Math.min(1, times(pi[1] / 4, projected[i][c]));
      return { power, common, profiles, Q, point, occupation };
    }),
  );
  return {
    owners: owners.length,
    // loss is the upper fraction extinguished on the actual flight.
    upper(p, q, length, loss, lengthLower = 0, comparePlaneMass = false, receivingEnd) {
      const gaps = owners.map((o) => distances(o, p, q));
      const kernel = flightPower(p, q);
      const prices = donors.map((d) => kernel(d.box).price);
      const pupils = bodies.map((b) => {
        const full = bodyPupil(b, p, q, kernel);
        if (!full || !b.shadow) return full;
        const visible = b.shadow.mean(p, q, (u, v) => bodyPupil(b, u, v, flightPower(u, v)));
        return Math.min(full, visible);
      });
      const travel = receivingEnd && redirects.map((r) => brokenFlight(r.box, receivingEnd, sigma));
      const occupation = compareOccupation ? [] : undefined;
      function bodyLight(j, i, c, capacity) {
        const brightness = geometry.brightness, body = bodies[j];
        if (!brightness || !capacity) return capacity;
        if (!occupation[j]) {
          const through = body.law.chord(p, q, kernel(body.center).ball(body.radius));
          occupation[j] = {
            relays: body.relays.map(r => through(r.target)),
            direct: body.sources.map((t, k) =>
              lamps[k].first.find(f => f.id === body.i)?.gate === false ? 0 : through(t)),
          };
        }
        const { direct, relays } = occupation[j];
        const background = Math.min(1, sum(brightness.reset[i][c], brightness.internal[i][c]));
        return occupiedBrightness(capacity, background, direct[i], relays, body.levels[i][c]);
      }
      const heights = [];
      const angular = [];
      const relayed = planar.map((f) => f(p, q));
      const result = [0, 0, 0];
      for (const [i, lamp] of bands.entries())
        for (const c of axes) {
          const band = lamp[c];
          if (!band) continue;
          let term = times(loss[c], band.common);
          const maximum = times(loss[c], albedo[c]);
          if (band.profiles) {
            // Unfolding a planar reflection preserves the segment length,
            // so the same integrated comparison covers the virtual eye.
            const air = Math.min(band.point, band.occupation(lengthLower));
            let mean = air;
            const diffuse = [];
            for (let k = 0; k < owners.length && mean < 1; k++) {
              const profile = band.profiles[k];
              if (!profile) continue;
              let extent = 1;
              for (const [a, b] of gaps[k]) extent = Math.min(extent, meanDistanceCap(a, b, profile.r));
              let contribution = times(profile.cap, extent);
              if (k >= redirects.length) {
                const inverse = prices[k - redirects.length];
                const price =
                  Number.isFinite(inverse) && Number.isFinite(profile.price)
                    ? times(inverse, profile.price)
                    : Infinity;
                if (comparePlaneMass && profile.disk !== undefined && contribution > 0) {
                  const g = owners[k].g;
                  const height = (point) =>
                    axes.reduce((s, j) => add(s, mul(g.unit[j], sub(point[j], g.origin[j]))), I(0));
                  const [a, b] = (heights[k] ??= [height(p), height(q)]);
                  contribution = Math.min(
                    contribution,
                    times(profile.cap, planeFlightMass(a, b, profile.disk)),
                  );
                }
                diffuse.push({ cap: contribution, price });
                continue;
              }
              if (k >= planes.length) contribution = Math.min(contribution, pupils[k - planes.length]);
              // The interior envelope bounds either polarization after
              // a body or mirror. Keep unit gain for a plate. Its exterior
              // reflection can still see the uninterrupted source.
              if (!planes[k]?.plate) contribution = times(contribution, lamps[i].envelope?.[c]?.M ?? 1);
              if (occupation && k >= planes.length && contribution) {
                const j = k - planes.length;
                contribution = Math.min(contribution, bodyLight(j, i, c, pupils[j]));
              }
              if (k < apertures.length && contribution) {
                contribution = Math.min(contribution, relayed[k](i, c, band.Q, air));
                angular[k] ??= ratio(apertures[k](p, q)[1], mul(I(4), pi)[0]);
                contribution = Math.min(contribution, angular[k]);
              }
              if (travel) contribution = times(contribution, travel[k][c]);
              mean = sum(mean, contribution);
            }
            mean = sum(mean, sharedFlightPower(diffuse, band.Q));
            term = sum(term, times(times(medium.scattering[c], length), mean));
          }
          result[c] = sum(result[c], times(band.power, Math.min(maximum, term)));
        }
      return result;
    },
  };
}

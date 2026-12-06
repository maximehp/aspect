// A sheared copy of the common finite-source opening through an unobstructed
// volume of air. Integrate its measure after removing the union of every
// potentially opaque shadow. This is a positive supply to the full collision
// equation in that volume. Lengths are in metres.
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure, angle } from '../elementary-interval.js';

import { negativeFraction } from './halfspace-volume.js';
import { minimumAirReturns } from './air-corridor.js';
import { minimumBoxScatter } from './box-flight-mass.js';
import { symmetricAirReturn } from './symmetric-air-return.js';
import { clearBoxFlight } from './convex-flight-clearance.js';

const dims = [0, 1, 2],
  neg = (a) => [-a[1], -a[0]],
  sub = (a, b) => add(a, neg(b));
export function clearMoments(domain, rectangles) {
  const cuts = [...domain[0], ...rectangles.flatMap((r) => r[0])].sort((a, b) => a - b);
  let area = I(0);
  const corners = new Map();
  const first = [I(0), I(0)],
    second = [I(0), I(0)];
  let mixed = I(0);
  const radialThird = [I(0), I(0)];
  function accumulate(l, h, a, b) {
    for (const [u, v, sign] of [
      [l, a, 1],
      [l, b, -1],
      [h, a, -1],
      [h, b, 1],
    ]) {
      const key = u + ',' + v,
        weight = (corners.get(key)?.weight ?? 0) + sign;
      if (weight) corners.set(key, { u, v, weight });
      else corners.delete(key);
    }
    const size = mul(sub(I(h), I(l)), sub(I(b), I(a)));
    area = add(area, size);
    const intervals = [
        [l, h],
        [a, b],
      ],
      average = [],
      square = [],
      cube = [];
    for (const [j, [left, right]] of intervals.entries()) {
      const L = I(left),
        R = I(right),
        total = add(L, R),
        squares = add(mul(L, L), mul(R, R));
      average[j] = mul(I(0.5), total);
      square[j] = div(add(squares, mul(L, R)), I(3));
      cube[j] = mul(I(0.25), mul(total, squares));
      first[j] = add(first[j], mul(size, average[j]));
      second[j] = add(second[j], mul(size, square[j]));
    }
    mixed = add(mixed, mul(size, mul(average[0], average[1])));
    for (let j = 0; j < 2; j++)
      radialThird[j] = add(radialThird[j], mul(size, add(cube[j], mul(average[j], square[1 - j]))));
  }
  for (let i = 1; i < cuts.length; i++) {
    const lo = cuts[i - 1],
      hi = cuts[i];
    if (lo === hi) continue;
    const spans = rectangles
      .filter((r) => r[0][0] < hi && r[0][1] > lo)
      .map((r) => r[1])
      .sort((a, b) => a[0] - b[0]);
    let cursor = domain[1][0];
    for (const [a, b] of spans) {
      if (a > cursor) accumulate(lo, hi, cursor, a);
      cursor = Math.max(cursor, b);
    }
    if (cursor < domain[1][1]) accumulate(lo, hi, cursor, domain[1][1]);
  }
  return { area, first, second, mixed, radialThird, corners: [...corners.values()] };
}

export function apertureMeasure(corners, cut, transverse, planes, knownArea) {
  // Prove inactive rim edges on the whole aperture once. Only an edge
  // actually crossing the continuous domain needs a clipped volume primitive.
  const constraints = [];
  for (const plane of planes) {
    const { base, normal, centre, depthCoefficient } = plane;
    const change = [Math.min(0, depthCoefficient[0]), Math.max(0, depthCoefficient[1])];
    const range = transverse.reduce(
      (s, j, t) => add(s, mul(normal[j], sub(cut[t], centre[j]))),
      add(base, change),
    );
    if (range[1] < 0) return 0;
    if (range[0] < 0) constraints.push(plane);
  }
  if (!constraints.length && knownArea) return knownArea[0];
  const losses = constraints.map(() => I(0));
  let area = I(0);
  for (const { u, v, weight } of corners) {
    const left = [u, v].map((x, j) => Math.max(x, cut[j][0]));
    if (left.some((x, j) => x >= cut[j][1])) continue;
    const span = left.map((x, j) => sub(I(cut[j][1]), I(x)));
    const size = mul(I(weight), mul(span[0], span[1]));
    area = add(area, size);
    constraints.forEach(({ normal, centre, base, depthCoefficient }, h) => {
      const start = transverse.reduce((s, j, t) => add(s, mul(normal[j], sub(I(left[t]), centre[j]))), base);
      const terms = transverse.map((j, t) => mul(normal[j], span[t])).concat([depthCoefficient]);
      losses[h] = add(losses[h], mul(size, negativeFraction(start, terms)));
    });
  }
  // Each lost measure is integrated over the actual slatted opening.
  // A union bound covers overlap of different rim and side exclusions.
  return losses.reduce((s, l) => sub(s, I(Math.max(0, l[1]))), area)[0];
}

function emptyVolume({ air, gate, k, sign, depth, axial, boxes }) {
  const transverse = dims.filter((j) => j !== k);
  // An inward distance from each face of the exterior air box keeps
  // coplanar walls outside the open integral. Its size only loses supply.
  const trim = Math.min(...air.half) * 2 ** -32;
  const body = dims.map((j) => [
    add(sub(I(air.center[j]), I(air.half[j])), I(trim))[1],
    sub(add(I(air.center[j]), I(air.half[j])), I(trim))[0],
  ]);
  let lo = Math.max(0, axial(I(body[k][sign > 0 ? 0 : 1]))[1]),
    hi = axial(I(body[k][sign > 0 ? 1 : 0]))[0];
  for (const box of boxes) {
    if (transverse.some((j) => box[j][1] < body[j][0] || box[j][0] > body[j][1])) continue;
    const s = axial(box[k]);
    if (s[1] < depth) lo = Math.max(lo, s[1]);
    else if (s[0] > depth) hi = Math.min(hi, s[0]);
    else return;
  }
  lo = add(I(lo), I(trim))[1];
  hi = sub(I(hi), I(trim))[0];
  if (!(hi > lo)) return;
  const atDepth = (d) => add(gate, mul(I(sign), I(d)));
  body[k] = sign === 1 ? [atDepth(lo)[0], atDepth(hi)[1]] : [atDepth(hi)[0], atDepth(lo)[1]];
  return { body, lo, hi, transverse };
}

export function illuminatedAirMass({
  air,
  gate,
  k,
  sign,
  depth,
  axial,
  boxes,
  flightBoxes,
  shadows,
  desired,
  slopes,
  sourceFloor,
}) {
  const slab = emptyVolume({ air, gate, k, sign, depth, axial, boxes });
  if (!slab) return;
  const { body, lo, hi, transverse } = slab;
  const offset = (e, r) => add(I(e.h), mul(sub(I(e.m), mul(I(e.side), I(slopes[e.j]))), r));
  const domain = transverse.map((j) => {
    const edges = desired
      .filter((e) => e.j === j)
      .concat([
        { j, side: 1, h: body[j][0], m: 0 },
        { j, side: -1, h: -body[j][1], m: 0 },
      ]);
    return [
      Math.max(...edges.filter((e) => e.side === 1).map((e) => offset(e, [lo, hi])[1])),
      -Math.max(...edges.filter((e) => e.side === -1).map((e) => offset(e, [lo, hi])[1])),
    ];
  });
  if (domain.some(([l, h]) => h <= l)) return;
  const masks = [];
  for (const s of shadows) {
    if (s.depth > hi) continue;
    const time = [Math.max(lo, s.depth), hi];
    const rect = transverse.map((j, t) => {
      const sides = s.edges.filter((e) => e.j === j);
      return [
        Math.max(
          domain[t][0],
          -Math.min(...sides.filter((e) => e.side === -1).map((e) => offset(e, time)[1])),
        ),
        Math.min(domain[t][1], Math.min(...sides.filter((e) => e.side === 1).map((e) => offset(e, time)[1]))),
      ];
    });
    if (rect.every(([l, h]) => h > l)) masks.push(rect);
  }
  return settledMass({
    air,
    gate,
    k,
    sign,
    boxes: flightBoxes,
    sourceFloor,
    domain,
    masks,
    slopes: slopes.map(I),
    origin: 0,
    ...slab,
  });
}

function settledMass({
  air,
  gate,
  k,
  sign,
  boxes,
  sourceFloor,
  domain,
  masks,
  slopes,
  origin,
  body,
  lo,
  hi,
  transverse,
  angularMeasure,
}) {
  const moments = clearMoments(domain, masks),
    area = moments.area[0];
  const measure = mul(I(area), sub(I(hi), I(lo)))[0];
  if (!(measure > 0)) return;
  const footprint = body.map((a) => a.slice());
  for (const [t, j] of transverse.entries())
    footprint[j] = add(domain[t], mul(slopes[j], sub([lo, hi], I(origin))));
  const depthMean = mul(I(0.5), add(I(lo), I(hi)));
  const depthRange = sub(I(hi), I(lo)),
    depthVariance = div(mul(depthRange, depthRange), I(12));
  const transverseDepth = sub(depthMean, I(origin));
  const mean = dims.map(() => I(0));
  mean[k] = add(gate, mul(I(sign), depthMean));
  let variance = depthVariance;
  for (const [t, j] of transverse.entries()) {
    const u = div(moments.first[t], moments.area),
      second = div(moments.second[t], moments.area);
    mean[j] = add(u, mul(slopes[j], transverseDepth));
    variance = add(variance, add(sub(second, mul(u, u)), mul(mul(slopes[j], slopes[j]), depthVariance)));
  }
  // For Y=base+velocity*depth the central covariances add. Uniform depth
  // has zero third central moment. The vector E[(Y-mean)|Y-mean|²]
  // therefore comes solely from the actual open aperture.
  const rawMean = moments.first.map((v) => div(v, moments.area));
  const rawSq = moments.second.map((v) => div(v, moments.area)),
    rawCross = div(moments.mixed, moments.area);
  const covU = [0, 1].map((t) =>
    [0, 1].map((j) => sub(t === j ? rawSq[t] : rawCross, mul(rawMean[t], rawMean[j]))),
  );
  const third = dims.map(() => I(0)),
    velocity = slopes.slice();
  velocity[k] = I(sign);
  const cov = dims.map((j, a) =>
    dims.map((i, b) => {
      const u = transverse.indexOf(a),
        v = transverse.indexOf(b);
      return add(mul(depthVariance, mul(velocity[j], velocity[i])), u < 0 || v < 0 ? I(0) : covU[u][v]);
    }),
  );
  for (const [t, j] of transverse.entries()) {
    const mixedMean = add(mul(covU[t][0], rawMean[0]), mul(covU[t][1], rawMean[1]));
    third[j] = sub(
      sub(div(moments.radialThird[t], moments.area), mul(rawMean[t], add(rawSq[0], rawSq[1]))),
      mul(I(2), mixedMean),
    );
  }
  const floor = sourceFloor(footprint);
  if (!floor) return;
  const sigma = dims.map((i) => add(I(air.scattering[i]), I(air.absorption[i])));
  const widths = body.map(([l, h], j) => (j === k ? sub(I(hi), I(lo)) : sub(I(h), I(l))));
  const minimum = minimumBoxScatter(widths, air.scattering, sigma);
  const renewal = minimumAirReturns(body, k, depthRange, air.scattering, sigma);
  const repeat = minimum.map((p, i) =>
    p ? Math.max(renewal[i], div(I(p), sub(I(1), I(p)))[0]) : renewal[i],
  );
  const mass = floor.map((v) => Math.max(0, mul(I(v), I(measure))[0]));
  const inner = body.slice();
  const near = add(gate, mul(I(sign), I(lo)));
  const far = add(gate, mul(I(sign), I(hi)));
  inner[k] = sign > 0 ? [near[1], far[0]] : [far[1], near[0]];
  const symmetric = symmetricAirReturn(inner, mean, variance, air.scattering, sigma);
  function later(ends) {
    // The queried air segment and the entire prepared support must lie
    // inside one connected, unobstructed convex hull.
    for (const p of ends)
      for (const j of dims) {
        const off = sub(I(p[j]), I(air.center[j]));
        if (Math.max(-off[0], off[1]) >= air.half[j]) return [0, 0, 0];
      }
    if (
      boxes.some(
        (box) =>
          !dims.some(
            (j) =>
              Math.max(body[j][1], ...ends.map((p) => p[j])) < box[j][0] ||
              Math.min(body[j][0], ...ends.map((p) => p[j])) > box[j][1],
          ),
      )
    )
      return [0, 0, 0];
    return collected(ends, true, true);
  }
  function reflected(ends, reach, rim) {
    function admission(region) {
      let blocker;
      const blocked = (b) => (blocker = b);
      if (reach(region, boxes, blocked)) return { whole: true };
      if (!blocker && rim?.clear(region, boxes, blocked)) return { planes: rim.planes };
      return { blocker };
    }
    const initial = admission(footprint),
      repeated = reach(body, boxes);
    const total = collected(ends, initial.whole, repeated);
    if (initial.whole) return total;
    const best = [0, 0, 0];
    function collectPart(cut, region, planes = []) {
      // Inside a uniform rectangular aperture term a world halfspace is
      // affine in u,v and depth, for every fixed pair of angular slopes.
      const constraints = planes.map(({ normal, origin: centre, bias }) => {
        const shear = transverse.reduce((s, j) => add(s, mul(normal[j], slopes[j])), I(0));
        // Travel is positive throughout this slab. The same least shear
        // supplies a sufficient plane at every base position and depth.
        const travel = sub(I(lo), I(origin));
        const advance = travel[0] >= 0 ? I(shear[0]) : shear;
        const base = add(
          I(bias),
          add(mul(normal[k], sub(add(gate, mul(I(sign), I(lo))), centre[k])), mul(advance, travel)),
        );
        const depthCoefficient = mul(add(mul(I(sign), normal[k]), advance), depthRange);
        return { normal, centre, base, depthCoefficient };
      });
      const admitted = apertureMeasure(moments.corners, cut, transverse, constraints);
      if (!(admitted > 0)) return;
      const farSquared = Math.max(
        ...ends.map(
          (p) =>
            dims.reduce((s, k) => {
              const d = sub(I(p[k]), region[k]),
                m = I(Math.max(-d[0], d[1]));
              return add(s, mul(m, m));
            }, I(0))[1],
        ),
      );
      if (!(farSquared > 0)) return;
      const volume = mul(I(admitted), depthRange);
      for (const i of dims) {
        const kernel = div(
          beerEnclosure(mul(sigma[i], sqrt(I(farSquared)))[1]),
          mul(mul(I(4), pi), I(farSquared)),
        );
        best[i] = Math.max(best[i], mul(mul(volume, I(floor[i])), mul(I(air.scattering[i]), kernel))[0]);
      }
    }
    if (initial.planes) collectPart(domain, footprint, initial.planes);
    if (initial.blocker)
      for (const [t, j] of transverse.entries())
        for (const side of [-1, 1]) {
          const cut = domain.map((r) => r.slice()),
            shift = mul(slopes[j], sub([lo, hi], I(origin))),
            region = footprint.map((r) => r.slice());
          let blocker = initial.blocker;
          while (blocker) {
            const edge = side > 0 ? 0 : 1,
              old = cut[t][edge];
            const threshold = sub(I(blocker[j][1 - edge]), I(shift[edge]))[1 - edge];
            if (side * (threshold - old) <= 0 || side * (cut[t][1 - edge] - threshold) <= 0) break;
            cut[t][edge] = threshold;
            region[j] = add(cut[t], shift);
            const next = admission(region);
            if (next.whole || next.planes) {
              collectPart(cut, region, next.planes);
              break;
            }
            if (next.blocker === blocker) break;
            blocker = next.blocker;
          }
        }
    return total.map((v, i) => (best[i] ? Math.max(0, add(I(v), I(best[i]))[0]) : v));
  }
  function collected(ends, first, repeated) {
    const joint = repeated && symmetric && I(Math.max(...ends.map((p) => symmetric.distance(p.map(I))[1])));
    const rmsSquared = Math.max(
      ...ends.map(
        (p) =>
          dims.reduce((s, j) => {
            const v = sub(I(p[j]), mean[j]);
            return add(s, mul(v, v));
          }, variance)[1],
      ),
    );
    function kernel(region, i) {
      const farSquared = Math.max(
        ...ends.map(
          (p) =>
            dims.reduce((s, j) => {
              const diff = sub(I(p[j]), region[j]),
                m = I(Math.max(-diff[0], diff[1]));
              return add(s, mul(m, m));
            }, I(0))[1],
        ),
      );
      // For the known uniform first-source floor on every clear ray,
      // convexity of exp(-sigma*r)/r² and E[r] <= sqrt(E[r²]) sharpen
      // the minimum-distance kernel. Higher returns have unknown moments.
      const squared = region === footprint ? Math.min(farSquared, rmsSquared) : farSquared;
      return div(I(beerEnclosure(mul(sigma[i], sqrt(I(squared)))[1])[0]), mul(mul(I(4), pi), I(squared)));
    }
    return mass.map((m, i) =>
      m
        ? Math.max(
            0,
            mul(
              mul(I(m), I(air.scattering[i])),
              add(
                first ? kernel(footprint, i) : I(0),
                repeated
                  ? I(
                      Math.max(
                        mul(I(repeat[i]), kernel(body, i))[0],
                        joint
                          ? mul(
                              I(symmetric.weight[i]),
                              div(beerEnclosure(mul(sigma[i], sqrt(joint))[1]), mul(mul(I(4), pi), joint)),
                            )[0]
                          : 0,
                      ),
                    )
                  : I(0),
              ),
            )[0],
          )
        : 0,
    );
  }
  function matte(receiver, patch, axis, orientation) {
    const clear = (region) => clearBoxFlight(region, patch, boxes, receiver);
    function facingPart() {
      const t = transverse.indexOf(axis);
      if (t < 0) return [0, 0, 0];
      const clipped = domain.map((r) => r.slice()),
        shift = mul(slopes[axis], sub([lo, hi], I(origin)));
      const inset = (domain[t][1] - domain[t][0]) * 2 ** -32;
      if (orientation > 0)
        clipped[t][0] = Math.max(clipped[t][0], add(sub(I(patch[axis][1]), I(shift[0])), I(inset))[1]);
      else clipped[t][1] = Math.min(clipped[t][1], sub(sub(I(patch[axis][0]), I(shift[1])), I(inset))[0]);
      if (clipped[t][1] <= clipped[t][0]) return [0, 0, 0];
      const part = footprint.map((r) => r.slice());
      part[axis] = add(clipped[t], shift);
      if (!clear(part)) return [0, 0, 0];
      let projected = I(0);
      // Evaluate the prefix primitive of the prepared aperture at the
      // physical surface horizon. Each jump contributes an integrated
      // height and area. No new visibility partition enters the air field.
      for (const { u, v, weight } of moments.corners) {
        const left = [u, v].map((c, j) => Math.max(c, clipped[j][0]));
        if (left.some((c, j) => c >= clipped[j][1])) continue;
        const rect = left.reduce((s, c, j) => mul(s, sub(I(clipped[j][1]), I(c))), I(weight));
        const height = mul(
          I(orientation),
          sub(
            add(mul(I(0.5), add(I(left[t]), I(clipped[t][1]))), mul(slopes[axis], transverseDepth)),
            patch[axis],
          ),
        );
        projected = add(projected, mul(rect, height));
      }
      if (!(projected[0] > 0)) return [0, 0, 0];
      const dist = sqrt(
        dims.reduce((s, j) => {
          const v = sub(part[j], patch[j]),
            m = I(Math.max(-v[0], v[1]));
          return add(s, mul(m, m));
        }, I(0)),
      )[1];
      const kernel = div(mul(I(projected[0]), depthRange), mul(pi, mul(I(dist), mul(I(dist), I(dist)))));
      return floor.map((v, i) =>
        Math.max(0, mul(mul(mul(I(v), sigma[i]), kernel), beerEnclosure(mul(sigma[i], I(dist))[1]))[0]),
      );
    }
    if (!clear(footprint)) return facingPart();
    const d = mean.map((v, j) => sub(v, patch[j])),
      h = mul(I(orientation), d[axis]);
    if (!(h[0] > 0)) return [0, 0, 0];
    const sq = d.reduce((s, v) => add(s, mul(v, v)), variance);
    const projectedCov = d.reduce((s, v, i) => add(s, mul(cov[axis][i], v)), I(0));
    const weighted = add(mul(h, sq), mul(I(orientation), add(mul(I(2), projectedCov), third[axis])));
    const firstHeight = mul(I(orientation), sub(footprint[axis], patch[axis]));
    // On a source crossing the receiving plane bound h_+ r² by
    // h r² + max(0,-h_min) r². The same directions enter both moments.
    const positive = add(weighted, mul(I(Math.max(0, -firstHeight[0])), sq));
    const far = (region) =>
      dims.reduce((s, j) => {
        const v = sub(region[j], patch[j]),
          m = I(Math.max(-v[0], v[1]));
        return add(s, mul(m, m));
      }, I(0))[1];
    const rms = sqrt(I(Math.min(far(footprint), div(positive, I(h[0]))[1])))[1];
    const allR = sqrt(I(far(body)))[1];
    const whole = clear(body);
    const allH = whole ? Math.max(0, mul(I(orientation), sub(body[axis], patch[axis]))[0]) : 0;
    const height = whole && symmetric?.projected(patch, axis, orientation);
    const radius = height && sqrt(symmetric.distance(patch))[1];
    return mass.map((m, i) => {
      if (!m || !(rms > 0)) return 0;
      const kernel = (r, height) =>
        height
          ? mul(I(height), div(beerEnclosure(mul(sigma[i], I(r))[1]), mul(I(r), mul(I(r), I(r)))))
          : I(0);
      const later = mul(I(repeat[i]), kernel(allR, allH))[0];
      const joint = height ? mul(I(symmetric.weight[i]), kernel(radius, height))[0] : 0;
      const weighted = add(kernel(rms, h[0]), I(Math.max(later, joint)));
      return Math.max(0, mul(mul(I(m), div(sigma[i], pi)), weighted)[0]);
    });
  }
  function direct(ends) {
    const range = ends.map((p) => mul(I(sign), sub(I(p[k]), gate)));
    const min = Math.min(...range.map((r) => r[0])),
      max = Math.max(...range.map((r) => r[1]));
    if (min < lo || max > hi) return [0, 0, 0];
    const travel = sub([min, max], I(origin));
    const position = transverse.map((j) => [
      Math.min(...ends.map((p) => p[j])),
      Math.max(...ends.map((p) => p[j])),
    ]);
    if (angularMeasure) {
      // For each signed jump, integrate a quadrant of directions. The
      // constant and the two single-edge parts of its primitive cancel.
      const clamp = (x, m) => Math.max(m[0], Math.min(m[1], x));
      let omega = I(0);
      for (const { u, v, weight } of moments.corners) {
        const angles = [u, v].map((cut, t) =>
          div(sub(position[t], I(cut)), travel).map((x) => clamp(x, slopes[transverse[t]])),
        );
        const [a, b] = angles;
        const den = sqrt(add(I(1), add(mul(a, a), mul(b, b))));
        // Interval squares crossing zero have exact nonnegative lower endpoints.
        den[0] = Math.max(1, den[0]);
        const primitive = angle(div(mul(a, b), den));
        omega = add(omega, mul(I(weight), primitive));
      }
      const fraction = Math.max(0, Math.min(1, div(omega, angularMeasure)[0]));
      return floor.map((v) => Math.max(0, mul(I(v), I(fraction))[0]));
    }
    const u = position.map((p, t) => sub(p, mul(travel, slopes[transverse[t]])));
    if (
      u.some((r, t) => r[0] <= domain[t][0] || r[1] >= domain[t][1]) ||
      masks.some((mask) => !u.some((r, t) => r[1] < mask[t][0] || r[0] > mask[t][1]))
    )
      return [0, 0, 0];
    return floor;
  }
  const redistribution = { box: body, inner, center: mean, variance, measure, repeat, symmetric };
  return {
    area,
    measure,
    mass,
    depth: [lo, hi],
    firstScatterDomain: {gate,k,sign,transverse,domain,masks,slopes,origin,lo,hi,floor,footprint,redistribution},
    masks: masks.length,
    corners: moments.corners.length,
    later,
    matte,
    reflected,
    direct,
  };
}

// Keep the two angular slopes free while propagating each aperture position
// to the actual point in air. A wide emitter need never be visible in its
// entirety from any one point in order to drive the whole volume.
export function angularAirMass({
  air,
  gate,
  k,
  sign,
  depth,
  axial,
  boxes,
  flightBoxes,
  opening,
  source,
  sourceX,
  pane,
}) {
  const slab = emptyVolume({ air, gate, k, sign, depth, axial, boxes });
  if (!slab || sourceX[1] >= 0) return;
  const { body, lo, hi, transverse } = slab;
  let origin = 0,
    nearest = -Infinity;
  for (const box of boxes) {
    const x = axial(box[k]);
    if (box.support && x[1] < 0 && x[0] > sourceX[1] && x[1] > nearest) {
      nearest = x[1];
      origin = (x[0] + x[1]) / 2;
    }
  }
  const slopes = dims.map(() => I(0));
  for (const j of transverse) {
    const width = opening[j][1] - opening[j][0];
    const centre =
      (opening[j][0] + opening[j][1] - (source[j][0] + source[j][1])) / (-sourceX[0] - sourceX[1]);
    // Reserve transverse room for endpoints over the complete slab. This
    // selects a finite angular family; its entire flux is then certified.
    const spread = width / (4 * (hi - origin));
    slopes[j] = [centre - spread, centre + spread];
  }
  const domain = transverse.map((j) => {
    const ranges = [
      [opening[j], I(0)],
      [source[j], sourceX],
      [body[j], [lo, hi]],
    ];
    const bands = ranges.map(([r, s]) => {
      const shift = mul(sub(s, I(origin)), slopes[j]);
      return [sub(I(r[0]), I(shift[0]))[1], sub(I(r[1]), I(shift[1]))[0]];
    });
    return [Math.max(...bands.map((v) => v[0])), Math.min(...bands.map((v) => v[1]))];
  });
  if (domain.some(([l, h]) => h <= l)) return;
  const masks = [];
  for (const box of boxes) {
    const x = axial(box[k]);
    // Beyond lo the whole carrying slab is certified empty. Before lo
    // handle every physical object between the emitting plane and its entry.
    const range = [Math.max(x[0], sourceX[0]), Math.min(x[1], lo)];
    if (range[1] < range[0]) continue;
    const rect = transverse.map((j, t) => {
      const raw = sub(box[j], mul(sub(range, I(origin)), slopes[j]));
      if (box.support)
        for (const side of [-1, 1]) {
          const extreme = Math.max(
            ...slopes[j].map((m) => {
              const h = box.support(j, side, k, side * m, sign, gate);
              return add(I(h), mul(I(side * m), I(origin)))[1];
            }),
          );
          if (side === 1) raw[1] = Math.min(raw[1], extreme);
          else raw[0] = Math.max(raw[0], -extreme);
        }
      return [Math.max(raw[0], domain[t][0]), Math.min(raw[1], domain[t][1])];
    });
    if (rect.every(([l, h]) => h > l)) masks.push(rect);
  }
  const [u, v] = transverse.map((j) => slopes[j]);
  let omega = I(0);
  for (let i = 0; i < 2; i++)
    for (let j = 0; j < 2; j++) {
      const a = I(u[i]),
        b = I(v[j]);
      const primitive = angle(div(mul(a, b), sqrt(add(I(1), add(mul(a, a), mul(b, b))))));
      omega = add(omega, i === j ? primitive : neg(primitive));
    }
  if (!(omega[0] > 0)) return;
  const metric = sqrt(add(I(1), add(mul(u, u), mul(v, v))))[1];
  const ci = div(I(1), I(metric)),
    n = I(pane.ior);
  const refracted = sqrt(add(sub(mul(n, n), I(1)), mul(ci, ci)));
  const plate = div(mul(I(2), mul(ci, refracted)), add(mul(ci, ci), mul(refracted, refracted)))[0];
  const left = axial([sub(I(air.center[k]), I(air.half[k]))[0], add(I(air.center[k]), I(air.half[k]))[1]])[0];
  const path = mul(sub(I(hi), I(left)), I(metric))[1];
  const sourceFloor = () =>
    air.scattering.map((s, i) => {
      if (!s) return 0;
      const sigma = add(I(s), I(air.absorption[i]));
      return Math.max(
        0,
        mul(
          mul(div(I(s), sigma), div(omega, mul(I(4), pi))),
          mul(mul(I(plate), I(pane.transmittance[i])), beerEnclosure(mul(sigma, I(path))[1])),
        )[0],
      );
    });
  const response = settledMass({
    air,
    gate,
    k,
    sign,
    boxes: flightBoxes,
    domain,
    masks,
    slopes,
    origin,
    sourceFloor,
    angularMeasure: omega,
    ...slab,
  });
  return response && { ...response, solidAngle: omega[0], slopes: transverse.map((j) => slopes[j]) };
}

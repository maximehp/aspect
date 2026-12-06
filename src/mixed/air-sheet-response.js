// Spatial Green-function comparison for an isotropic emission in a bounded
// homogeneous medium, stopped at the first material. The last flight may
// reach the receiver through exterior vacuum. The receiving
// sheet may be chosen after the source. No collision sites are stored.
import { interval as I, add, mul, div, sqrt, angle, pi, beerEnclosure } from '../elementary-interval.js';
import { addQ, subQ, mulQ, crossQ, dotQ, exact } from '../authored-scalar.js';
import { flightSheetResidence } from './flight-sheet-residence.js';
import { sheetChart } from '../sheet-geometry.js';
import { collisionKernelCoefficients } from './volume-collision-response.js';
import { finitePupilMeasure } from './finite-pupil-measure.js';
import { clearBoxFlight, possibleFlightOrigins } from './convex-flight-clearance.js';
const zero = I(0),
  one = I(1),
  axes = [0, 1, 2];
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const dot = (v, u) => v.reduce((s, x, j) => add(s, mul(x, u[j])), zero);
const magnitude = (x) => [Math.max(0, x[0], -x[1]), Math.max(-x[0], x[1])];
const length = (v) =>
  sqrt(
    v.reduce((s, x) => {
      const a = magnitude(x);
      return add(s, mul(a, a));
    }, zero),
  );
const smaller = (a, b) => (Number.isFinite(b) ? Math.min(a, b) : a);
const larger = (a, b) => (Number.isFinite(b) ? Math.max(a, b) : a);
const product = (a, b) =>
  !a || !b ? 0 : !Number.isFinite(a) || !Number.isFinite(b) ? Infinity : mul(I(a), I(b))[1];

// Angular measure of a convex sheet at a point or over a continuous source
// box on its front side. Both oriented triangles have true determinant
// equal to physical sheet area times the directed distance to its plane.
function angularFraction(pupil, cell, height) {
  if (height[1] <= 0) return [0, 0];
  const upper = finitePupilMeasure(pupil, cell);
  if (height[0] <= 0) return [0, upper];
  const rays = pupil.vertices.map((q) => q.map((v, j) => sub(v, cell[j]))),
    norms = rays.map(length);
  const det = mul(pupil.areaInterval, height);
  const triangles = [
    [0, 1, 2],
    [0, 2, 3],
  ].map(([a, b, c]) => {
    const den = add(
      mul(norms[a], mul(norms[b], norms[c])),
      add(
        mul(dot(rays[a], rays[b]), norms[c]),
        add(mul(dot(rays[b], rays[c]), norms[a]), mul(dot(rays[c], rays[a]), norms[b])),
      ),
    );
    return sub(mul(I(0.5), pi), angle(div(den, det)));
  });
  const f = div(add(...triangles), mul(I(2), pi));
  const far = length(pupil.box.map((r, j) => sub(r, cell[j])))[1];
  const integral = div(
    mul(pupil.areaInterval, I(height[0])),
    mul(mul(I(4), pi), mul(I(far), mul(I(far), I(far)))),
  )[0];
  return [larger(larger(0, f[0]), integral), smaller(upper, f[1])];
}

export function airSheetResponse(medium, sheet, side, obstacles, owner) {
  if (
    !medium ||
    !sheet ||
    ![1, -1].includes(side) ||
    !Array.isArray(obstacles) ||
    (medium.phase ?? 'isotropic') !== 'isotropic' ||
    (medium.anisotropy ?? 0) !== 0
  )
    return;
  if (
    ![sheet.axisU, sheet.axisV, sheet.center, medium.center].every(
      (v) => v?.length === 3 && v.every(Number.isFinite),
    ) ||
    ![medium.half, medium.absorption, medium.scattering].every(
      (v) => v?.length === 3 && v.every((x) => Number.isFinite(x) && x >= 0),
    ) ||
    medium.half.includes(0)
  )
    return;
  const chart = sheetChart(sheet),
    n = crossQ(chart.axisU, chart.axisV),
    norm = sqrt(I(dotQ(n, n)));
  if (!(norm[0] > 0 && Number.isFinite(norm[1]))) return;
  const bounds = medium.center.map((v, j) => [
    subQ(exact(v), exact(medium.half[j])),
    addQ(exact(v), exact(medium.half[j])),
  ]);
  const corners = [
    [-1, -1],
    [1, -1],
    [1, 1],
    [-1, 1],
  ].map(([u, v]) =>
    axes.map((j) =>
      addQ(chart.center[j], addQ(mulQ(exact(u), chart.axisU[j]), mulQ(exact(v), chart.axisV[j]))),
    ),
  );
  const inMedium = corners.every((p) =>
    p.every((v, j) => subQ(v, bounds[j][0]).n >= 0n && subQ(bounds[j][1], v).n >= 0n),
  );
  // Every last scatter is in the host. Strictly positive incidence is
  // impossible on an outward coating of its supporting plane.
  const directed = n.map((q) => mulQ(exact(side), q));
  const support = directed
    .map((q, j) => mulQ(q, subQ(bounds[j][q.n > 0n ? 1 : 0], chart.center[j])))
    .reduce(addQ);
  const impossible = support.n <= 0n;
  const vertices = corners.map((row) => row.map(I)),
    box = axes.map((j) => [
      Math.min(...vertices.map((p) => p[j][0])),
      Math.max(...vertices.map((p) => p[j][1])),
    ]);
  const area = mul(I(4), norm),
    unit = n.map((q) => div(mul(I(side), I(q)), norm));
  const pupil = { box, origin: chart.center.map(I), unit, vertices, area: area[1], areaInterval: area };
  const axial = n.findIndex((v) => v.n),
    aligned = n.filter((v) => v.n).length === 1;
  const transverse = axes.filter((j) => j !== axial);
  function visibleFraction(cell, angular, clear, measuredFrom = cell) {
    if (clear || !angular[0] || !aligned) return clear ? angular[0] : 0;
    // Charge only the part of the finite receiver from which each physical
    // obstacle can shadow the source. Overlapping shadows may be charged twice.
    let remaining = angular[0];
    for (const blocker of obstacles) {
      if (owner !== undefined && blocker.receiver === owner) continue;
      const mask = possibleFlightOrigins(box, cell, blocker, transverse);
      if (!mask || mask.some(([l, h]) => l === h)) continue;
      const masked = box.slice();
      transverse.forEach((j, t) => {
        masked[j] = mask[t];
      });
      const blockedArea = mul(...mask.map(([l, h]) => sub(I(h), I(l))))[1];
      const lost = finitePupilMeasure(
        { ...pupil, box: masked, area: Math.min(pupil.area, blockedArea) },
        measuredFrom,
      );
      remaining = Math.max(0, sub(I(remaining), I(lost))[0]);
      if (!remaining) break;
    }
    return remaining;
  }
  const flightSheet = {unit, origin:pupil.origin, area, axisU:chart.axisU.map(I),axisV:chart.axisV.map(I)};
  const radius2 = div(area, pi);
  if (![...area, ...radius2, ...box.flat()].every(Number.isFinite)) return;
  // Earlier legs join points in the convex host. Only the final flight
  // can continue in vacuum to a sheet outside the exact medium box.
  const maxOuter = inMedium
    ? 0
    : length(box.map((r, j) => sub(r, [I(bounds[j][0])[0], I(bounds[j][1])[1]])))[1];
  const undoBeer = (sigma) => {
    if (!maxOuter || !sigma[1]) return 1;
    const t = beerEnclosure(product(sigma[1], maxOuter))[0];
    return t > 0 ? div(one, I(t))[1] : Infinity;
  };
  const channels = medium.scattering.map((s, c) => {
    const sigma = s || medium.absorption[c] ? add(I(s), I(medium.absorption[c])) : zero;
    if (!s) return { sigma, outer: undoBeer(sigma) };
    const albedo = Math.min(1, div(I(s), sigma)[1]);
    if (!(sigma[0] > 0 && Number.isFinite(sigma[1]) && Number.isFinite(albedo))) return;
    const { pole, fast, slow } = collisionKernelCoefficients(albedo);
    // Divide the dimensioned collision number density by scattering per
    // length to recover scalar fluence on the receiving surface.
    return { sigma, outer: undoBeer(sigma), scale: div(mul(sigma, sigma), I(s)), pole, fast, slow,
      scatter: s, absorption: medium.absorption[c] };
  });
  if (!channels.every(Boolean)) return;
  function member(cell) {
    return (
      cell?.length === 3 &&
      cell.every(
        (r, j) =>
          r?.length === 2 &&
          r.every(Number.isFinite) &&
          r[0] <= r[1] &&
          subQ(exact(r[0]), bounds[j][0]).n >= 0n &&
          subQ(bounds[j][1], exact(r[1])).n >= 0n,
      )
    );
  }
  function evaluate(cell) {
    if (impossible)
      return {
        direct: [
          [0, 0, 0],
          [0, 0, 0],
        ],
        laterUpper: [0, 0, 0],
        total: [
          [0, 0, 0],
          [0, 0, 0],
        ],
        clear: false,
        cosineUpper: 0,
        oneSide: 0,
      };
    const height = dot(
      unit,
      cell.map((r, j) => sub(r, pupil.origin[j])),
    );
    const delta = box.map((r, j) => sub(r, cell[j]));
    const range = length(delta);
    const near = Math.max(0, range[0], height[0], -height[1]),
      far = range[1];
    const angular = angularFraction(pupil, cell, height);
    const clear =
      angular[0] > 0 && clearBoxFlight(cell, box, obstacles, undefined, undefined, vertices, owner);
    // Planar area at distance >=d is majorized by the radial annulus with
    // radii d and sqrt(d*d+A/pi). Work with its width for far receivers.
    const admitted = visibleFraction(cell, angular, clear);
    const den = add(I(near), sqrt(add(mul(I(near), I(near)), radius2)));
    const width = div(radius2, den)[1];
    const cosine = height[1] <= 0 ? 0 : near > 0 ? smaller(1, div(I(height[1]), I(near))[1]) : 1;
    // At the detector the infinite medium's collided current points away
    // from the birth. Forward-backward pairing preserves this orientation.
    const oneSide = mul(I(0.5), add(one, I(cosine)))[1];
    const direct = [[], []],
      again = [],
      total = [[], []];
    for (const [i, c] of channels.entries()) {
      const lo = admitted
        ? Math.max(0, mul(I(admitted), I(beerEnclosure(product(c.sigma[1], far))[0]))[0])
        : 0;
      const T = (rate) => (rate ? beerEnclosure(Math.max(0, mul(I(rate), I(near))[0]))[1] : 1);
      const hi = smaller(0.5, product(angular[1], inMedium ? T(c.sigma[0]) : 1));
      function shell(rate) {
        if (!rate) return width;
        const removed = sub(one, beerEnclosure(product(width, rate)))[1];
        return product(T(rate), smaller(width, div(I(removed), I(rate))[1]));
      }
      const slow = c.slow ? Math.max(0, mul(I(c.slow), c.sigma)[0]) : 0;
      const sum = c.scale
        ? add(I(product(c.pole, shell(slow))), I(product(c.fast, shell(c.sigma[0]))))[1]
        : 0;
      // The conservative free resolvent after its first flight is
      // bounded by 3 s²/(4 pi r). Restore absorption over at least r,
      // divide by s and integrate on the same extremal annulus.
      const newton = c.scatter ? product(3, product(c.scatter, shell(c.absorption))) : 0;
      const whole = product(0.5, smaller(product(c.scale?.[1] ?? 0, sum), newton));
      const later = smaller(1, product(c.outer, product(oneSide, whole)));
      direct[0][i] = lo;
      direct[1][i] = hi;
      again[i] = later;
      total[0][i] = lo;
      total[1][i] = hi || later ? smaller(1, add(I(hi), I(later))[1]) : 0;
    }
    return { direct, laterUpper: again, total, clear, cosineUpper: cosine, oneSide };
  }
  const fromBox = (cell) => (member(cell) ? evaluate(cell) : undefined);
  // Spherical symmetry and conservation fix the exterior vector flux:
  // total escaped power times the radial inverse-square field. When
  // the whole sphere lies in front of a planar receiver, its incoming
  // flux has just one sign, including on each visible subaperture.
  function ballExitToSheet(ball) {
    if (!ball) return;
    const p = ball.center.map(I),
      r = I(ball.radius),
      birth = p.map((v) => add(v, [-ball.radius, ball.radius]));
    const h = dot(
      unit,
      p.map((v, j) => sub(v, pupil.origin[j])),
    );
    if (add(h, r)[1] <= 0)
      return [
        [0, 0, 0],
        [0, 0, 0],
      ];
    if (sub(h, r)[0] <= 0) return;
    const omega = angularFraction(pupil, p, h);
    const clear = clearBoxFlight(birth, box, obstacles, undefined, undefined, vertices, owner);
    const admitted = visibleFraction(birth, omega, clear, p);
    const distance = length(box.map((range, j) => sub(range, p[j])));
    const far = add(distance, r)[1],
      near = inMedium ? Math.max(0, sub(distance, r)[0]) : 0;
    const rows = channels.map((c, i) => {
      const low = beerEnclosure(product(c.sigma[1], far))[0];
      const high = beerEnclosure(Math.max(0, mul(I(c.sigma[0]), I(near))[0]))[1];
      return [
        admitted ? Math.max(0, mul(mul(I(admitted), I(low)), I(ball.escape[0][i]))[0]) : 0,
        product(omega[1], product(high, ball.escape[1][i])),
      ];
    });
    return [0, 1].map((edge) => rows.map((row) => row[edge]));
  }
  // Scene-derived continuous source. Its mandatory power is located in
  // a sheared, shutter-clipped first-collision domain. The rest of the
  // admitted energy competes for collection on this same sheet.
  function firstFlightAtSheet(entry) {
    if(impossible || entry.firstScatterExtent.some(([a,b])=>a>b))
      return {width:0,heightLength:0,length:0,power:[0,0,0]};
    return flightSheetResidence(flightSheet, entry.firstScatterExtent, entry.firstFlightLines,
      channels.map(c=>c.sigma), medium.scattering);
  }
  function receive(entry) {
    const cut=entry.compartmentAtSheet?.(sheet,side);
    if(cut?.dark)return [[0,0,0],[0,0,0]];
    const extent = entry.firstScatterExtent,
      band = entry.firstCollisionPower;
    if (extent.some(([a, b]) => a > b))
      return [
        [0, 0, 0],
        [0, 0, 0],
      ];
    const flight = firstFlightAtSheet(entry);
    const all = evaluate(extent),
      part = entry.firstScatterDomain;
    const inRegion = part && band[0].some(Boolean) ? evaluate(part.footprint) : undefined;
    const birth = entry.lit?.firstBall,
      ball = birth && evaluate(birth.box),
      symmetric = ballExitToSheet(birth?.response);
    const cornerBox = Array.from({ length: 8 }, (_, i) => box.map((r, j) => r[(i >> j) & 1]));
    const fluence = entry.airFluenceAt(cornerBox);
    const lo = [],
      hi = [];
    for (const [i, f] of fluence.entries()) {
      const mass = band[1][i],
        floor = inRegion ? band[0][i] : 0;
      lo[i] = Math.max(
        0,
        floor ? mul(I(floor), I(inRegion.total[0][i]))[0] : 0,
        ball ? mul(I(birth.power[i]), I(Math.max(ball.total[0][i], symmetric?.[0][i] ?? 0)))[0] : 0,
      );
      const best = all.total[1][i];
      const saved = Math.max(
        0,
        floor ? mul(I(floor), sub(I(best), I(inRegion.total[1][i])))[0] : 0,
        ball ? mul(I(birth.power[i]), sub(I(best), I(ball.total[1][i])))[0] : 0,
      );
      const combined = mass ? Math.max(0, sub(I(product(mass, best)), I(saved))[1]) : 0;
      const direct = Math.min(
        flight?.power[i] ?? Infinity,
        product(mass, all.direct[1][i]),
        product(channels[i].outer, product(area[1], product(all.cosineUpper, f.direct))),
      );
      const later = Math.min(
        product(mass, all.laterUpper[i]),
        product(channels[i].outer, product(area[1], product(all.oneSide, f.later))),
      );
      hi[i] = smaller(smaller(combined,cut?.power[i]), direct || later ? add(I(direct), I(later))[1] : 0);
    }
    return [lo, hi];
  }
  return {
    fromBox,
    ballExitToSheet,
    firstFlightAtSheet,
    from: (p) => (p?.length === 3 && p.every(Number.isFinite) ? fromBox(p.map(I)) : undefined),
    receive,
  };
}

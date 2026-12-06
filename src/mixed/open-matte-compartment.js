import { distanceRenewal } from './distance-renewal.js';
import { possibleMatteScreen } from './illuminated-matte-air.js';
import { clearBoxFlight } from './convex-flight-clearance.js';
// A diffuse compartment with partly uncovered faces admits at most its
// physical opening flux. Surface absorption and volume collisions constrain
// all subsequent flights without prescribing the number of visits.
import { addQ, subQ, mulQ, divQ, exact, crossQ, dotQ, roundedNumber } from '../authored-scalar.js';
import { sheetChart } from '../sheet-geometry.js';
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
import { singleOpeningBoxes } from './glazed-enclosures.js';
import { compartmentPanels } from './sealed-matte-region.js';
const axes = [0, 1, 2],
  one = I(1),
  zero = () => [0, 0, 0];
const cmp = (a, b) => {
  const n = a.n * b.d - b.n * a.d;
  return n < 0n ? -1 : n > 0n ? 1 : 0;
};
const max = (a, b) => (cmp(a, b) > 0 ? a : b),
  min = (a, b) => (cmp(a, b) < 0 ? a : b);
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const times = (a, b) => (a && b ? mul(I(a), I(b))[1] : 0);
const plus = (a, b) => (a && b ? add(I(a), I(b))[1] : a || b);
function tight(q) {
  const v = roundedNumber(q);
  return cmp(q, exact(v)) !== 0 ? I(q) : I(v);
}
function cubeRoot(v) {
  if (!v) return 0;
  const r = I(Math.cbrt(v));
  return div(add(mul(I(2), r), div(I(v), mul(r, r))), I(3))[1];
}
// Normalized cosine integral of a last isotropic emissivity with peak J
// and spatial integral m. Its level-set volume is 4*pi/(15*lambda^(3/2)).
export function lastCollisionMean(m, J) {
  if (!(m > 0 && J > 0)) return 0;
  if (!Number.isFinite(m) || !Number.isFinite(J)) return Infinity;
  return times(0.8, cubeRoot(div(I(times(15, times(m, times(J, J)))), mul(I(4), pi))[1]));
}
// With reciprocal first returns the isotropic drive u <= albedo has
// a shared integral cost u/(1-u). In scaled radius s the maximizing
// profile is min(albedo, (1-s)+). Its radial integral and its cost
// both acquire the factor 1-albedo/2 before rescaling the radius.
export function reciprocalCollisionMean(m, scattering, absorption) {
  if (!scattering || !m) return 0;
  const rate = I(scattering);
  const albedo = div(rate, add(rate, I(absorption)));
  const effective = mul(rate, sub(one, mul(I(0.5), albedo)));
  return lastCollisionMean(m, effective[1]);
}
function corners(b) {
  return b.map(([l, h]) => [tight(l)[0], tight(h)[1]]);
}
// Accumulate exact area and first moments on each physical edge sweep.
function uncoveredFace(b, k, q, covered) {
  const [u, v] = axes.filter((j) => j !== k);
  const cut = [b[u][0], b[u][1], ...covered.flatMap((r) => r[0])].sort(cmp);
  const parts = [];
  let A = exact(0);
  const numerator = axes.map(() => exact(0)),
    extent = axes.map(() => undefined);
  function admit(l, h, a, z) {
    if (cmp(l, h) >= 0 || cmp(a, z) >= 0) return;
    const mass = mulQ(subQ(h, l), subQ(z, a)),
      box = b.map((_, j) => (j === u ? [l, h] : j === v ? [a, z] : [q, q]));
    A = addQ(A, mass);
    parts.push({
      area: I(mass)[1],
      extent: box,
      face: corners(box),
      centroid: box.map((r) => mulQ(exact(0.5), addQ(...r))),
    });
    for (const j of axes) {
      numerator[j] = addQ(numerator[j], mulQ(mass, mulQ(exact(0.5), addQ(...box[j]))));
      extent[j] = extent[j] ? [min(extent[j][0], box[j][0]), max(extent[j][1], box[j][1])] : box[j];
    }
  }
  for (let i = 1; i < cut.length; i++) {
    const l = cut[i - 1],
      h = cut[i];
    if (cmp(l, h) === 0) continue;
    const spans = covered
      .filter((r) => cmp(r[0][0], l) <= 0 && cmp(r[0][1], h) >= 0)
      .map((r) => r[1])
      .sort((a, b) => cmp(a[0], b[0]));
    let end = b[v][0];
    for (const [a, z] of spans) {
      admit(l, h, end, a);
      end = max(end, z);
    }
    admit(l, h, end, b[v][1]);
  }
  return A.n ? { A, extent, parts, centroid: numerator.map((v) => divQ(v, A)) } : undefined;
}
function squaredDistance(a, b) {
  return a.reduce((s, v, j) => {
    const r = sub(v, b[j]),
      near = I(Math.max(0, r[0], -r[1]));
    return add(s, mul(near, near));
  }, I(0));
}
function diameter(b) {
  return sqrt(
    b.reduce((s, [l, h]) => {
      const w = I(subQ(h, l));
      return add(s, mul(w, w));
    }, I(0)),
  )[1];
}
export function openMatteCompartments(room, obstacles, additional = []) {
  if (
    !obstacles ||
    room.media?.length !== 1 ||
    room.lampRGB?.some(Boolean) ||
    room.media[0].emission ||
    [...(room.roundedBoxes ?? []), ...(room.solids ?? [])].some((b) => b.emission)
  )
    return [];
  const medium = room.media[0];
  if ((medium.phase ?? 'isotropic') !== 'isotropic' || (medium.anisotropy ?? 0) !== 0) return [];
  const air = axes.map((j) => [
    subQ(exact(medium.center[j]), exact(medium.half[j])),
    addQ(exact(medium.center[j]), exact(medium.half[j])),
  ]);
  const { panes, positions, ranked } = compartmentPanels(room);
  const known = new Set(panes.filter((s) => s.kind === 'diffuse').map((s) => s.i));
  const other = obstacles.filter((o) => !known.has(o.receiver));
  const candidates = singleOpeningBoxes(ranked).map(({ lo, hi }) =>
    axes.map((j) => [positions[j][lo[j]], positions[j][hi[j]]]),
  );
  const seen = new Set();
  return [...candidates, ...additional].flatMap((b) => {
    const key = b
      .flat()
      .map((q) => q.n + '/' + q.d)
      .join(',');
    if (seen.has(key)) return [];
    seen.add(key);
    const bounds = corners(b);
    if (b.some(([l, h], j) => cmp(l, air[j][0]) < 0 || cmp(h, air[j][1]) > 0)) return [];
    if (other.some((o) => bounds.every(([l, h], j) => o[j][0] <= h && o[j][1] >= l))) return [];
    const walls = panes.flatMap((s) => {
      const axis = s.axis,
        depth = s.b[axis][0],
        tangents = axes.filter((j) => j !== axis);
      if (cmp(depth, b[axis][0]) < 0 || cmp(depth, b[axis][1]) > 0) return [];
      const box = s.b.map((r, j) => [max(b[j][0], r[0]), min(b[j][1], r[1])]);
      return tangents.every((j) => cmp(box[j][0], box[j][1]) < 0) ? [{ s, box, extent: corners(box) }] : [];
    });
    // Recompute every exposed component from the actual opaque cuts.
    // A proposed control volume need not have a single open face.
    const openings = [];
    for (const k of axes)
      for (const q of b[k]) {
        const uv = axes.filter((j) => j !== k);
        const covered = walls
          .filter(({ s, box }) => s.axis === k && cmp(box[k][0], q) === 0)
          .map((w) => uv.map((j) => w.box[j]));
        const open = uncoveredFace(b, k, q, covered);
        if (open) openings.push({ k, q, area: I(open.A)[1], ...open, face: corners(open.extent) });
      }
    if (!openings.length) return [];
    const parts = openings.flatMap(({ k, q, parts }) => parts.map((piece) => ({ ...piece, k, q })));
    const openingArea = I(openings.map((o) => o.A).reduce(addQ))[1],
      D = diameter(b);
    const sigma = medium.scattering.map((v, j) => add(I(v), I(medium.absorption[j])));
    const price = walls.map(({ s }) => s.color.map((v) => (v ? div(I(v), sub(one, I(v)))[1] : 0)));
    const rho = axes.map((c) => Math.max(0, ...walls.map(({ s }) => s.color[c])));
    const freeFlight = sigma.map((v) => Math.min(1, sub(one, beerEnclosure(times(v[1], D)))[1]));
    const collision = sigma.map((v, c) => {
      if (!medium.scattering[c]) return 0;
      const alpha = Math.min(1, div(I(medium.scattering[c]), v)[1]);
      const free = freeFlight[c],
        gain = times(alpha, free);
      const loss = sub(one, I(gain))[0];
      const flight =
        loss > 0
          ? div(I(times(gain, plus(1, Math.max(0, ...price.map((p) => p[c]))))), I(loss))[1]
          : Infinity;
      const absorption = medium.absorption[c]
        ? div(I(medium.scattering[c]), I(medium.absorption[c]))[1]
        : Infinity;
      return Math.min(flight, absorption);
    });
    const interior = b.map(([l, h]) => [tight(l)[1], tight(h)[0]]);
    const departures = walls.map(({ s, box, extent }, i) => ({
      axis: s.axis,
      plane: box[s.axis][0],
      extent,
      price: price[i],
    }));
    function select(d) {
      if (d.axis === undefined) return;
      const p = d.qbox[d.axis][0],
        tangents = axes.filter((j) => j !== d.axis);
      const l = cmp(p, b[d.axis][0]),
        h = cmp(p, b[d.axis][1]);
      if (
        l < 0 ||
        h > 0 ||
        (!l && d.sign < 0) ||
        (!h && d.sign > 0) ||
        tangents.some((j) => cmp(d.qbox[j][0], b[j][1]) >= 0 || cmp(d.qbox[j][1], b[j][0]) <= 0)
      )
        return;
      const donors = departures.filter((wall) => wall.axis !== d.axis || cmp(wall.plane, p) !== 0);
      function angular(cell, { k, q, face, extent, centroid, area }) {
        const gap = squaredDistance(cell, face)[0];
        const cos = mul(I(d.sign), sub(face[d.axis], I(p)));
        const near = d.sign > 0 ? extent[d.axis][0] : extent[d.axis][1];
        const meanCos = d.sign * cmp(near, p) >= 0 ? mul(I(d.sign), I(subQ(centroid[d.axis], p)))[1] : cos[1];
        const plane = sub(cell[k], I(q)),
          height = Math.max(-plane[0], plane[1]);
        return cos[1] <= 0
          ? 0
          : gap > 0
            ? Math.min(
                1,
                div(I(area), mul(pi, I(gap)))[1],
                div(I(times(area, times(height, Math.max(0, meanCos)))), mul(pi, mul(I(gap), I(gap))))[1],
              )
            : 1;
      }
      return {
        contains(cell) {
          return tangents.every((j) => cell[j][0] > interior[j][0] && cell[j][1] < interior[j][1]);
        },
        directLimit(donor, emitterBox) {
          if (donor.axis !== d.axis || donor.sign === d.sign) return;
          const h = I(subQ(donor.qbox[d.axis][0], p)),
            sq = mul(h, h);
          if (sq[0] <= 0) return;
          const inside = donor.box.map(([l, h], j) => [Math.max(l, bounds[j][0]), Math.min(h, bounds[j][1])]);
          const exists = inside.every(([l, h]) => l <= h);
          let ingress = 0;
          const masks = parts.map((piece) => {
            if (exists && !clearBoxFlight(inside, emitterBox, [piece.face]))
              ingress = plus(ingress, piece.area);
            const mask = possibleMatteScreen(donor.box, piece.face, d, tangents);
            return { piece, mask };
          });
          const K = div(I(1), mul(pi, sq))[1];
          return (cell) => {
            let outside = 0;
            for (const { piece, mask } of masks)
              if (mask && tangents.every((j, t) => cell[j][0] <= mask[t][1] && cell[j][1] >= mask[t][0]))
                outside = plus(outside, angular(cell, piece));
            return axes.map((c) =>
              times(times(d.color[c], donor.color[c]), Math.min(1, plus(outside, times(ingress, K)))),
            );
          };
        },
        geometry(cell) {
          const opening = Math.min(
            1,
            openings.reduce((v, o) => plus(v, angular(cell, o)), 0),
          );
          const material = zero();
          for (const wall of donors) {
            const dst = squaredDistance(cell, wall.extent)[0];
            for (const c of axes)
              if (wall.price[c])
                material[c] = Math.max(
                  material[c],
                  dst > 0 ? div(I(wall.price[c]), mul(pi, I(dst)))[1] : Infinity,
                );
          }
          // Each part is physical. Distance to the bounding rectangle
          // alone vanishes in the gaps between disconnected openings.
          const distance2 = Math.min(...parts.map((part) => squaredDistance(cell, part.face)[0]));
          return { opening, material, distance2 };
        },
      };
    }
    // Inputs are a peak directional radiance, a cosine mean on the opening,
    // and an upper on the isotropic source function throughout the chamber.
    function bind(peak, mean, source) {
      const incident = mean.map((v) => times(openingArea, v)); // entering power / pi
      const scattered = axes.map((c) => {
        if (!incident[c] || !collision[c] || !source[c] || !medium.scattering[c]) return 0;
        const J = times(sigma[c][1], source[c]),
          m = times(0.25, times(collision[c], incident[c]));
        // Superlevel sets of cos(theta)/r² inside a hemisphere have volume
        // 4*pi/(15*lambda^(3/2)). Fill them with the available isotropic mass.
        return lastCollisionMean(m, J);
      });
      const renewal = axes.map((c) => {
        const alpha = medium.scattering[c] ? Math.min(1, div(I(medium.scattering[c]), sigma[c])[1]) : 0;
        const wall = Math.max(0, ...price.map((p) => p[c]));
        return distanceRenewal(
          rho[c],
          alpha,
          freeFlight[c],
          times(openingArea, peak[c]),
          times(incident[c], wall),
          times(incident[c], collision[c]),
        );
      });
      const read = (geometry, color) =>
        axes.map((c) => {
          const cost = renewal[c];
          const at = (x) => (geometry.distance2 > 0 ? div(I(x), I(geometry.distance2))[1] : Infinity);
          const gas = cost ? Math.min(scattered[c], at(cost.scattered)) : scattered[c];
          const direct = times(peak[c], geometry.opening);
          const wall = times(incident[c], geometry.material[c]);
          return times(
            color[c],
            Math.min(peak[c], cost ? at(cost.incident) : Infinity, plus(direct, plus(wall, gas))),
          );
        });
      read.renewal = renewal;
      return read;
    }
    return [
      {
        inner: interior,
        bounds,
        face: openings.length === 1 ? openings[0].face : undefined,
        pieces: parts.map((part) => ({ area: part.area, face: part.face })),
        openingArea,
        axis: openings.length === 1 ? openings[0].k : undefined,
        openFaces: openings.length,
        wallCount: walls.length,
        collision,
        select,
        bind,
      },
    ];
  });
}
// In the modeled room only one planar mirror can intervene between diffuse
// or volume events. A directly seen finite lamp and its unfolded image
// each subtend at most source area / squared physical separation.
export function externalOpeningMoments(room, lamp, mattePeak, mirrorIndex) {
  const mirror = room.rectangles[mirrorIndex];
  const medium = room.media[0],
    e = room.rectangles[lamp],
    s = sheetChart(e);
  const air = medium.center.map((v, j) => [
    subQ(exact(v), exact(medium.half[j])),
    addQ(exact(v), exact(medium.half[j])),
  ]);
  function extent(chart) {
    return axes.map((j) => {
      const w = add(
        I(Math.max(-I(chart.axisU[j])[0], I(chart.axisU[j])[1])),
        I(Math.max(-I(chart.axisV[j])[0], I(chart.axisV[j])[1])),
      );
      return [sub(I(chart.center[j]), w)[0], add(I(chart.center[j]), w)[1]];
    });
  }
  const box = extent(s);
  const n = crossQ(s.axisU, s.axisV),
    area = mul(I(4), sqrt(I(dotQ(n, n))))[1];
  const distance = squaredDistance(corners(air), box)[0];
  const other = squaredDistance(extent(sheetChart(mirror)), box)[0];
  const solid = distance > 0 ? div(I(area), I(distance))[1] : Infinity,
    image = other > 0 ? div(I(area), I(other))[1] : Infinity,
    D = diameter(air);
  const mean = zero(),
    source = zero();
  for (const c of axes) {
    const through = Math.min(1, div(I(plus(solid, times(mirror.material.reflectance[c], image))), pi)[1]);
    const average =
      distance > 0
        ? Math.min(1, div(I(plus(solid, times(mirror.material.reflectance[c], image))), mul(I(4), pi))[1])
        : 1;
    const sigma = add(I(medium.scattering[c]), I(medium.absorption[c]));
    const alpha = medium.scattering[c] ? Math.min(1, div(I(medium.scattering[c]), sigma)[1]) : 0;
    const w = Math.min(1, sub(one, beerEnclosure(times(times(2, D), sigma[1])))[1]);
    const bottom = sub(one, I(times(alpha, w)))[0];
    source[c] =
      bottom > 0 ? Math.min(alpha, div(I(times(alpha, plus(average, mattePeak[c]))), I(bottom))[1]) : alpha;
    mean[c] = Math.min(1, plus(through, plus(mattePeak[c], times(w, source[c]))));
  }
  return { mean, source };
}

// Bind each emitter's normalized incoming field once. All positions on the
// same physical face share the entrance and collision measures.
export function compartmentArrival(room, chambers, domain, lamps, mirrorIndex) {
  const selected = chambers.flatMap((chamber) => {
    const surface = chamber.select(domain);
    return surface ? [{ chamber, surface }] : [];
  });
  if (!selected.length) return;
  const moments = lamps.map((l) => externalOpeningMoments(room, l.id, l.peak, mirrorIndex));
  const ops = selected.map(({ chamber, surface }) => ({
    surface,
    chamber,
    reads: moments.map((m) => chamber.bind([1, 1, 1], m.mean, m.source)),
  }));
  return {
    measures: ops.map(({ chamber }) => ({
      bounds: chamber.bounds,
      openingArea: chamber.openingArea,
      wallCount: chamber.wallCount,
      collision: chamber.collision,
    })),
    moments,
    at(cell, spectra) {
      let high;
      for (const op of ops) {
        if (!op.surface.contains(cell)) continue;
        const g = op.surface.geometry(cell),
          sum = zero();
        for (const [i, read] of op.reads.entries()) {
          if (!spectra[i].some(Boolean)) continue;
          const unit = read(g, domain.color);
          for (const c of axes) sum[c] = plus(sum[c], times(spectra[i][c], unit[c]));
        }
        high = high ? high.map((v, c) => Math.min(v, sum[c])) : sum;
      }
      return high;
    },
  };
}

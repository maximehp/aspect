// Strict contribution after one or more encounters with one planar mirror.
// Other material encounters terminate this component. Two unfolded source
// positions suffice for any number of returns of the isotropically scattering
// air. A second comparison preserves the mirror's finite throughput.
import { firstFlightBlocker } from './convex-flight-clearance.js';
import { projectedSheetMeasure } from './projected-sheet-measure.js';
import { sheetChart } from '../sheet-geometry.js';
import { exact, addQ, subQ, absQ, mulQ, divQ, dotQ, crossQ } from '../authored-scalar.js';
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
import { volumeCollisionResponse } from './volume-collision-response.js';

const dims = [0, 1, 2],
  neg = (a) => [-a[1], -a[0]],
  sub = (a, b) => add(a, neg(b));
const upper = (a, b) => (a === 0 || b === 0 ? 0 : mul(I(a), I(b))[1]);
const sum = (a, b) => (!a ? b : !b ? a : add(I(a), I(b))[1]);
const corners = (v) => Array.from({ length: 8 }, (_, i) => v.map((r, k) => r[(i >> k) & 1]));
export function mirrorAirReturn(
  mirror,
  medium,
  bodyVolume,
  sourceVolume,
  peak,
  sourceGain,
  distance,
  lit,
  power,
  index,
  prepareExternal,
  backingFor,
) {
  if (mirror?.material?.kind !== 'mirror') return;
  const reflectance = mirror.material.reflectance;
  if (reflectance?.length !== 3 || !reflectance.every((r) => Number.isFinite(r) && r >= 0 && r <= 1)) return;
  const c = sheetChart(mirror),
    normal = crossQ(c.axisU, c.axisV),
    squared = dotQ(normal, normal);
  if (!squared.n) return;
  const box = dims.map((j) => {
    const w = addQ(absQ(c.axisU[j]), absQ(c.axisV[j]));
    return [subQ(c.center[j], w), addQ(c.center[j], w)];
  });
  // Every accepted physical flight lies in the homogeneous air before
  // unfolding. The finite mirror must be fully contained in that medium.
  if (
    box.some(
      ([lo, hi], j) =>
        subQ(lo, subQ(exact(medium.center[j]), exact(medium.half[j]))).n < 0n ||
        subQ(addQ(exact(medium.center[j]), exact(medium.half[j])), hi).n < 0n,
    )
  )
    return;
  const bounds = box.map(([l, h]) => [I(l)[0], I(h)[1]]);
  const origin = c.center.map(I);
  const twice = dims.map((i) =>
    dims.map((j) => I(divQ(mulQ(exact(2), mulQ(normal[i], normal[j])), squared))),
  );
  const area = mul(I(4), sqrt(I(squared)))[1],
    normalLength = sqrt(I(squared))[1];
  const n = normal.map(I),
    side = mul(I(2), sqrt(I(dotQ(medium.half.map(exact), medium.half.map(exact)))))[1];
  const sigma = medium.scattering.map((s, i) => add(I(s), I(medium.absorption[i])));
  const albedo = sigma.map((s, i) =>
    medium.scattering[i] ? Math.min(1, div(I(medium.scattering[i]), s)[1]) : 0,
  );
  const free = sigma.map((s) => Math.min(1, sub(I(1), beerEnclosure(mul(s, I(side))[1]))[1]));
  // Both faces of a unit-radiance finite mirror send at most 2*pi*A
  // power. Its first scattering source has height c/2, with an equivalent
  // bright volume bounded by A*(1-exp(-sigma*diameter))/sigma.
  const measure = sigma.map((s, i) =>
    albedo[i] ? Math.min(bodyVolume, div(mul(I(area), I(free[i])), s)[1]) : 0,
  );
  const mirrorGain = volumeCollisionResponse(medium.scattering, medium.absorption, bodyVolume, measure);
  const unfolded = volumeCollisionResponse(
    medium.scattering,
    medium.absorption,
    upper(2, bodyVolume),
    sourceVolume,
  );
  if (!mirrorGain || !unfolded) return;
  const post = mirrorGain.gains(0),
    seed = sourceGain.gains(0);
  const half = albedo.map((c) => upper(0.5, c));
  const returnGain = albedo.map((c, i) =>
    Math.min(upper(c, free[i]), upper(free[i], upper(half[i], sum(1, post[i].all)))),
  );
  const firstScatter = peak.map((v, i) => upper(upper(free[i], v), sum(1, seed[i].all)));
  const surface = peak.map((v, i) => {
    const drive = firstScatter[i],
      r = reflectance[i];
    if (!r || !drive) return 0;
    const loss = sub(I(1), mul(I(r), I(returnGain[i])));
    return loss[0] > 0 ? div(mul(I(r), I(drive)), loss)[1] : Infinity;
  });
  const dual = [crossQ(c.axisV, normal), crossQ(normal, c.axisU)].map((v) =>
    v.map((x) => I(divQ(x, squared))),
  );
  const product = (a, b) => dims.reduce((v, j) => add(v, mul(a[j], b[j])), I(0));
  function reflection(p) {
    const delta = p.map((x, j) => sub(x, origin[j]));
    const image = dims.map((j) => sub(p[j], product(twice[j], delta)));
    return { delta, image };
  }
  const pointBox = (p) => (p?.length === 3 && p.every(Number.isFinite) ? p.map(I) : undefined);
  const limits = dims.map((j) => [
    subQ(exact(medium.center[j]), exact(medium.half[j])),
    addQ(exact(medium.center[j]), exact(medium.half[j])),
  ]);
  const inner = limits.map(([l, h]) => [I(l)[1], I(h)[0]]);
  function inAir(box) {
    return (
      box &&
      box.every((r, j) => {
        const [l, h] = limits[j];
        return (
          (r[0] >= inner[j][0] || subQ(exact(r[0]), l).n >= 0n) &&
          (r[1] <= inner[j][1] || subQ(h, exact(r[1])).n >= 0n)
        );
      })
    );
  }
  function domain(point, queries, terminal) {
    if (!inAir(point)) return;
    const points = queries.map((p) => p.map(I));
    const mirrors = points.map((p) => {
      const { delta, image } = reflection(p);
      return { delta, image, signed: product(n, delta) };
    });
    const side = mirrors.every((q) => q.signed[0] > 0) ? 1 : mirrors.every((q) => q.signed[1] < 0) ? -1 : 0;
    if (!side) return;
    const imageBox = dims.map((j) => [
      Math.min(...mirrors.map((p) => p.image[j][0])),
      Math.max(...mirrors.map((p) => p.image[j][1])),
    ]);
    function reach(region, obstacles, onBlock) {
      const impacts = [];
      for (const y of corners(region)) {
        const height = mul(
          I(side),
          product(
            n,
            y.map((v, j) => sub(I(v), origin[j])),
          ),
        );
        if (!(height[0] > 0)) return false;
        for (const { image, signed } of mirrors) {
          const incoming = mul(I(side), signed);
          const t = div(incoming, add(incoming, height));
          const hit = image.map((v, j) => add(v, mul(t, sub(I(y[j]), v))));
          const rel = hit.map((v, j) => sub(v, origin[j]));
          if (
            dual.some((row) => {
              const h = product(row, rel);
              return h[0] <= -1 || h[1] >= 1;
            })
          )
            return false;
          impacts.push(hit);
        }
      }
      // In either endpoint with the other fixed, every chart coordinate
      // is linear-fractional with one sign of depth. Thus all extrema
      // over both convex domains occur at pairs of physical vertices.
      const hit = dims.map((j) => [
        Math.min(...impacts.map((p) => p[j][0])),
        Math.max(...impacts.map((p) => p[j][1])),
      ]);
      const blocker =
        firstFlightBlocker(region, hit, obstacles, index, undefined, impacts) ??
        firstFlightBlocker(hit, point, obstacles, index, impacts, points, terminal);
      if (blocker) onBlock?.(blocker);
      return !blocker;
    }
    // For every receiving position x, a donor y on the same side is
    // admitted by edge e exactly when e*w(y) <= 1 + d(y)*(1-e*w(x))/d(x).
    // The smallest ratio over a convex receiving domain occurs at a vertex.
    const inward = n.map((v) => mul(I(side), v));
    const planes = [{ normal: inward, origin, bias: 0 }],
      possible = planes.slice();
    for (const row of dual)
      for (const edge of [-1, 1]) {
        const ratios = mirrors.map(({ delta, signed }) =>
          div(sub(I(1), mul(I(edge), product(row, delta))), mul(I(side), signed)),
        );
        for (const [list, slope] of [
          [planes, Math.min(...ratios.map((r) => r[0]))],
          [possible, Math.max(...ratios.map((r) => r[1]))],
        ])
          list.push({
            normal: inward.map((v, j) => sub(mul(I(slope), v), mul(I(edge), row[j]))),
            origin,
            bias: 1,
          });
      }
    function rimClear(region, obstacles, onBlock) {
      // Use only the subrectangle that the projected donor can reach. A
      // possible horizon crossing falls back to the complete physical rim.
      let ranges = [
        [Infinity, -Infinity],
        [Infinity, -Infinity],
      ];
      for (const p of corners(region)) {
        const delta = p.map((v, j) => sub(I(v), origin[j]));
        const height = mul(I(side), product(n, delta));
        if (height[0] <= 0) {
          ranges = [
            [-1, 1],
            [-1, 1],
          ];
          break;
        }
        for (const m of mirrors) {
          const h = mul(I(side), m.signed);
          for (const [j, row] of dual.entries()) {
            const chart = div(
              add(mul(height, product(row, m.delta)), mul(h, product(row, delta))),
              add(h, height),
            );
            ranges[j][0] = Math.min(ranges[j][0], chart[0]);
            ranges[j][1] = Math.max(ranges[j][1], chart[1]);
          }
        }
      }
      ranges = ranges.map((r) => [Math.max(-1, r[0]), Math.min(1, r[1])]);
      if (ranges.some(([l, h]) => l >= h)) return false;
      const hits = ranges[0].flatMap((u) =>
        ranges[1].map((v) =>
          dims.map((j) => add(origin[j], add(mul(I(u), I(c.axisU[j])), mul(I(v), I(c.axisV[j]))))),
        ),
      );
      const hit = dims.map((j) => [
        Math.min(...hits.map((p) => p[j][0])),
        Math.max(...hits.map((p) => p[j][1])),
      ]);
      const blocker =
        firstFlightBlocker(region, hit, obstacles, index, undefined, hits) ??
        firstFlightBlocker(hit, point, obstacles, index, hits, points, terminal);
      if (blocker) onBlock(blocker);
      return !blocker;
    }
    return { imageBox, reach, planes, possible, clear: rimClear, terminal };
  }
  function lowerOver(point, queries, terminal) {
    const d = lit?.reflected && domain(point, queries, terminal);
    if (!d) return [0, 0, 0];
    return lit
      .reflected(corners(d.imageBox), d.reach, d)
      .map((v, i) =>
        v && power[i] && reflectance[i] ? Math.max(0, mul(mul(I(v), I(power[i])), I(reflectance[i]))[0]) : 0,
      );
  }
  function upperOver(point, queries, projection) {
    const { delta, image } = reflection(point);
    const even = unfolded.gains(distance(queries)),
      imageDistance = distance(corners(image)),
      odd = unfolded.gains(imageDistance);
    const signed = dims.reduce((s, k) => add(s, mul(n[k], delta[k])), I(0));
    const plane = div(I(Math.max(0, signed[0], -signed[1])), I(normalLength))[0];
    const gap = Math.max(
      0,
      plane,
      ...dims.map((j) => Math.max(sub(point[j], I(bounds[j][1]))[0], sub(I(bounds[j][0]), point[j])[0])),
    );
    const disk = div(I(area), pi),
      hyp = sqrt(add(mul(I(plane), I(plane)), disk));
    // Centring a disk of equal area on the normal maximizes projected
    // solid angle on any planar set. Rationalization also works far away.
    const diskFraction = hyp[0] > 0 ? div(disk, mul(I(2), mul(hyp, add(hyp, I(plane)))))[1] : 0.5;
    const angular = Math.min(
      0.5,
      diskFraction,
      gap ? div(I(area), mul(mul(I(4), pi), mul(I(gap), I(gap))))[1] : 0.5,
    );
    const maxCos = projection?.cosine[1] ?? 1;
    const fraction = projection ? Math.min(projection.fraction, upper(angular, maxCos)) : angular;
    const first = unfolded.firstInCone(Math.max(gap, imageDistance), fraction);
    return peak.map((v, i) => {
      if (!v || !reflectance[i]) return 0;
      const r = reflectance[i];
      // Two specular contacts require at least one intervening collision.
      const parity = upper(
        v,
        sum(
          upper(r, sum(Math.min(upper(maxCos, odd[i].first), first[i]), odd[i].higher)),
          upper(upper(r, r), even[i].higher),
        ),
      );
      const oneFlight = upper(
        upper(albedo[i], fraction),
        beerEnclosure(Math.max(0, mul(I(gap), sigma[i])[0]))[1],
      );
      const furtherAir = upper(surface[i], upper(half[i], post[i].all));
      const finite = sum(upper(surface[i], oneFlight), furtherAir);
      // On the final flight containing the mirror, partition its incident
      // field into first source, later air before a material, and another
      // mirror visit. The lower and upper distances concern that same flight.
      const afterAir = upper(upper(r, v), upper(seed[i].all, free[i]));
      const afterMirror = upper(upper(r, returnGain[i]), surface[i]);
      const directed = sum(
        sum(upper(upper(r, v), first[i]), upper(oneFlight, sum(afterAir, afterMirror))),
        furtherAir,
      );
      return Math.min(parity, finite, directed);
    });
  }
  // The mirror is wholly inside convex air. Its two physical receiving
  // hemispheres have separate distances to the supporting planes of the
  // volume, measured along the mirror normal.
  const normalized = normal.map((v) => div(I(v), sqrt(I(squared))));
  const airExtent = dims.map((j) => add(I(medium.center[j]), [-medium.half[j], medium.half[j]]));
  const signedDepth = product(
    normalized,
    airExtent.map((r, j) => sub(r, origin[j])),
  );
  const heights = [Math.max(0, -signedDepth[0]), Math.max(0, signedDepth[1])];
  let backing;
  function collectVolume(op, gap = 0) {
    const both = heights.map((h) => op.matteGain(gap, h, h, side, true));
    const full = dims.map((i) => sum(both[0][i], both[1][i]));
    backing ??= backingFor?.() ?? false;
    if (!backing) return full;
    const front = backing.frontHeight(airExtent);
    const toward = op.matteGain(gap, front, front, side, true),
      all = op.gains(0);
    return full.map((v, i) => {
      // Before meeting the backing, the projected mean length of a ray is
      // at most twice the gap. Concavity of Beer loss bounds its emission.
      // Only the cosine fraction escaping an edge can see the rest of this
      // flight. A tilt correction covers both cosine hemispheres.
      const near = Math.min(
        free[i],
        sub(I(1), beerEnclosure(upper(upper(2, backing.height), sigma[i][1])))[1],
      );
      const rear = sum(near, upper(backing.score, free[i]));
      return Math.min(v, sum(toward[i], upper(sum(1, all[i].all), rear)));
    });
  }
  const projected = projectedSheetMeasure(c);
  function matteAccess(patch, axis, orientation) {
    const projection = projected(patch, axis, orientation);
    const edge = add(I(medium.center[axis]), mul(I(orientation), I(medium.half[axis])));
    const height = Math.max(0, mul(I(orientation), sub(edge, patch[axis]))[1]);
    const mass = mirrorGain.matteGain(0, height, height, side, false);
    const clear = Math.min(1, upper(4, projection.fraction));
    // Reverse the path from the receiver to the first mirror: the first
    // flight is either clear, or first scatters at an isotropic air point.
    const volume = mass.map((v, i) => upper(half[i], v));
    const access = volume.map((v) => Math.min(1, sum(clear, v)));
    // After a clear visit another scatter must occur on the next chord
    // before the next matte. A planar mirror cannot revisit itself directly.
    const mixed = volume.map((v, i) =>
      Math.min(
        access[i],
        sum(v, upper(clear, upper(albedo[i], free[i]))),
        upper(albedo[i], sub(I(1), beerEnclosure(upper(upper(2, side), sigma[i][1])))[1]),
      ),
    );
    return { projection, height, access, mixed, volume };
  }
  let external;
  return {
    matteAccess,
    collectVolume,
    get firstReflectedPower() {
      const clear = this.externalDrive?.firstReflectedPower;
      if (!clear) return;
      // Before the first contact, scattered exterior light can reach both
      // faces. Their total cosine étendue is 2*pi times the physical area.
      const measure = mul(pi, I(area))[1];
      const cosine = collectVolume(sourceGain, distance(corners(bounds)));
      return clear.map((v, i) =>
        sum(
          v,
          upper(
            measure,
            upper(reflectance[i], Math.min(upper(2, firstScatter[i]), upper(peak[i], cosine[i]))),
          ),
        ),
      );
    },
    get externalDrive() {
      return (external ??= prepareExternal?.({
        bounds,
        area,
        domain,
        returnGain,
        post,
        free,
        dark: distance(corners(bounds)) > 0,
        reflectance,
      }));
    },
    at(p) {
      const point = pointBox(p);
      if (inAir(point)) return upperOver(point, [p]);
    },
    // Along a partly exterior chord only its in-medium portion scatters.
    // The radial and aperture majorants hold on that intersection as well.
    pencilUpper(box, points) {
      return upperOver(box, points);
    },
    lower: (p) => lowerOver(pointBox(p), [p]),
    // A matte sheet can collect the same radiance by changing the angular
    // measure from c/(4*pi) to its projected cosine divided by pi.
    collectMatte(patch, axis, orientation, terminal) {
      if (!inAir(patch) || albedo.some((v) => !v)) {
        const { projection, height, access } = matteAccess(patch, axis, orientation);
        const direct = this.externalDrive?.matteUpper(projection, height, side, access);
        if (!direct) return;
        return [dims.map(() => 0), direct.map((v, i) => sum(v, upper(surface[i], access[i])))];
      }
      const points = corners(patch),
        projection = projected(patch, axis, orientation),
        cosine = projection.cosine[0];
      const target = cosine ? terminal : undefined;
      const strict = [
        cosine ? lowerOver(patch, points, target) : [0, 0, 0],
        upperOver(patch, points, projection),
      ];
      const drive = this.externalDrive?.hull(points, target, false, projection);
      if (!drive) return;
      return [0, 1].map((edge) =>
        dims.map((i) => {
          const coll = add(I(strict[edge][i]), I(drive[edge][i]));
          const factor = edge ? 1 : cosine;
          if (!factor || (!strict[edge][i] && !drive[edge][i])) return 0;
          const gain = div(mul(I(4), sigma[i]), I(medium.scattering[i]));
          return Math.max(0, mul(mul(gain, I(factor)), coll)[edge]);
        }),
      );
    },
    hull(points, terminal) {
      const box = dims.map((j) => [
        Math.min(...points.map((p) => p[j])),
        Math.max(...points.map((p) => p[j])),
      ]);
      if (!inAir(box)) return;
      const high = upperOver(box, points);
      if (high) return [lowerOver(box, points, terminal), high];
    },
    returnGain,
    mirrorRadianceUpper: surface,
    area,
  };
}

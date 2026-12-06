// A killed lateral walk in the overlap of two finite opaque sheets.
// A diffuse departure erases direction. A complete diffuse-to-glossy-to-
// diffuse cycle is rotation invariant and both slope marginals are bounded
// by the cosine law by reciprocity of the passive rough conductor.
import { interval as I, add, mul, div, sqrt, pi, logRatio, beerEnclosure } from '../elementary-interval.js';
import { subQ, absQ } from '../authored-scalar.js';
const axes = [0, 1, 2],
  one = I(1),
  sub = (a, b) => add(a, [-b[1], -b[0]]);
const times = (a, b) => (a && b ? mul(I(a), I(b))[1] : 0);
const plus = (a, b) => (a && b ? add(I(a), I(b))[1] : a || b);
function cutoff(h, d) {
  const h2 = mul(I(h), I(h)),
    b2 = mul(I(d), I(d)),
    norm = sqrt(add(h2, b2));
  const tail = div(h2, mul(norm, add(norm, I(d))))[1];
  const span = div(add(I(d), norm), I(h));
  const log = logRatio(one, span, sub(span, one));
  const moment = mul(h2, sub(log, div(I(d), norm)))[1];
  return { tail, moment };
}
function diffuseStart(h, d, first, other, rough, free) {
  const loss = sub(one, mul(I(first), I(other)))[0];
  if (!(loss > 0) || !(d > 0)) return { escape: first, air: first };
  const launches = div(mul(I(first), add(one, I(other))), I(loss))[1];
  const b = rough ? d / 2 : d,
    limit = cutoff(h, b);
  const variance = rough
    ? div(mul(I(first), mul(add(one, sqrt(I(other))), add(one, sqrt(I(other))))), I(loss))[1]
    : launches;
  const distance = rough ? sub(I(d), I(b))[0] : d;
  const large = times(launches, limit.tail),
    small = div(I(times(variance, limit.moment)), mul(I(distance), I(distance)))[1];
  return {
    escape: Math.min(first, times(2, plus(large, small))),
    air: Math.min(first, times(launches, free)),
  };
}
// Upper density of GGX against cosine measure in a cone 0<=ci<=cut.
// The half normal is closest to the normal when the azimuths oppose.
function grazing(alpha, co, cut) {
  const a = I(alpha),
    aa = mul(a, a),
    ss = sub(one, aa),
    C = [0, cut];
  const sin = sqrt(sub(one, mul(co, co)));
  const ch2 = mul(I(0.5), add(one, add(mul(co, C), sin)));
  const den = add(aa, mul(ss, [Math.max(0, sub(one, ch2)[0]), 1]));
  const outgoing = add(co, sqrt(add(aa, mul(ss, mul(co, co)))));
  return den[0] > 0 ? div(aa, mul(mul(den, den), mul(a, outgoing)))[1] : Infinity;
}
export function gapEscape(h, d, r, s, alpha, targetGloss, co, sigma) {
  if (!(d > h && r > 0)) return { escape: r, air: r };
  const free = Math.min(1, sub(one, beerEnclosure(times(2, times(sigma, h))))[1]);
  if (!targetGloss) return diffuseStart(h, d, r, s, !!alpha, free);
  const b = d / 2,
    r2 = add(mul(I(h), I(h)), mul(I(b), I(b))),
    mu = div(I(h), sqrt(r2))[1];
  const reach = Math.min(1, times(grazing(alpha, co, mu), div(mul(I(h), I(h)), r2)[1]));
  const then = diffuseStart(h, sub(I(d), I(b))[0], s, r, true, free);
  // Split at a physical cosine set by optical thickness. Any positive
  // interior cut is valid; the grazing area and long-path cost compete.
  const tau = times(sigma, h),
    cut = Math.min(1, Math.cbrt(tau));
  const air =
    cut > 0
      ? Math.min(
          1,
          plus(
            times(grazing(alpha, co, cut), times(cut, cut)),
            sub(one, beerEnclosure(div(I(tau), I(cut))[1]))[1],
          ),
        )
      : 0;
  return {
    escape: times(r, Math.min(1, plus(reach, then.escape))),
    air: times(r, Math.min(1, plus(air, then.air))),
  };
}
// A volume collision is a new isotropic departure anywhere between the
// planes. Bound the visits until the next collision or surface absorption
// on infinite planes. The finite square can only shorten that history.
export function prepareGapVolume(h, r, s, alpha, targetGloss, sigma, omega) {
  const diffuse = targetGloss ? s : r,
    opposite = targetGloss ? r : s;
  const loss = sub(one, mul(I(r), I(s)))[0];
  if (!(loss > 0) || !Number.isFinite(h)) return;
  const count = (a, b) => div(mul(I(a), add(one, I(b))), I(loss))[1];
  const launches = count(diffuse, opposite);
  // A volume flight faces either surface with probability one half. From
  // the rough side the first redirected flight has a non-cosine incident law.
  const afterVolume = alpha
    ? times(0.5, times(plus(1, opposite), launches))
    : times(0.5, plus(launches, count(opposite, diffuse)));
  function volumeWallCost(cosineMean) {
    const rerouted = alpha ? times(opposite, Math.min(0.5, sqrt(I(times(0.5, cosineMean)))[1])) : 0;
    return plus(times(afterVolume, cosineMean), rerouted);
  }
  const tau = times(sigma, h),
    half = times(0.5, tau);
  const pDiffuse = sigma ? Math.min(1, sub(one, beerEnclosure(times(2, tau)))[1]) : 0;
  // Concavity puts the maximal isotropic collision probability at h/2.
  // Integrate min(1,tau/(2 mu)) against uniform cosine there.
  let pIso = half >= 1 ? 1 : 0;
  if (half > 0 && half < 1)
    pIso = Math.min(1, times(half, plus(1, logRatio(I(half), one, sub(one, I(half)))[1])));
  const pNext = Math.min(1, plus(pIso, volumeWallCost(pDiffuse)));
  const recovery = sub(one, mul(I(omega), I(pNext)))[0];
  if (!(recovery > 0)) return;
  const volumeVisits = omega ? div(I(omega), I(recovery))[1] : 0;
  const fromDiffuse = times(Math.min(1, times(launches, pDiffuse)), volumeVisits);
  return (d, co) => {
    if (!(d > h)) return r;
    // A directed glossy first flight has no transverse sign symmetry.
    // Allocate half the physical margin to it and restart at its endpoint.
    const margin = targetGloss ? d / 2 : d;
    const b = alpha ? margin / 2 : margin;
    const { tail, moment } = cutoff(h, b);
    const cosineMean = Math.min(1, plus(tail, div(I(moment), mul(I(b), I(b)))[1]));
    // An isotropic slope coordinate is Cauchy. Integrating its capped
    // square on both hemispheres costs at most 2h/(pi b) at any height.
    const isoMean = Math.min(1, div(I(times(2, h)), mul(pi, I(b)))[1]);
    const volumeCost = plus(isoMean, volumeWallCost(cosineMean));
    const perAxis = plus(times(launches, cosineMean), times(fromDiffuse, volumeCost));
    // Two coordinates. A complete reset block has at most two flights
    // in the rough case, so (x+y)^2 <= 2(x^2+y^2) bounds its variance.
    const factor = alpha ? 4 : 2;
    const diffuseRisk = Math.min(diffuse, times(factor, perAxis));
    if (!targetGloss) return diffuseRisk;
    const norm2 = add(mul(I(h), I(h)), mul(I(margin), I(margin)));
    const mu = div(I(h), sqrt(norm2))[1];
    const long = Math.min(1, times(grazing(alpha, co, mu), div(mul(I(h), I(h)), norm2)[1]));
    const cut = Math.min(1, Math.cbrt(tau));
    const firstAir =
      cut > 0
        ? Math.min(
            1,
            plus(
              times(grazing(alpha, co, cut), times(cut, cut)),
              sub(one, beerEnclosure(div(I(tau), I(cut))[1]))[1],
            ),
          )
        : 0;
    const airRisk = Math.min(omega, times(factor, times(volumeVisits, volumeCost)));
    return Math.min(r, times(r, plus(long, plus(diffuseRisk, times(firstAir, airRisk)))));
  };
}
function gapAxis(s) {
  const { axisU, axisV } = s.chart;
  return [axisU, axisV].every((a) => a.filter((v) => v.n).length === 1)
    ? s.geom.normal.findIndex((v) => v.n)
    : -1;
}
export function parallelGapComparisons(s, sides, obstacles, sigma, albedo, room) {
  const a = gapAxis(s);
  if (a < 0) return [];
  const uv = axes.filter((j) => j !== a),
    sgn = BigInt(s.side) * s.geom.normal[a].n > 0n ? 1 : -1;
  return sides.flatMap((t) => {
    if (s === t || gapAxis(t) !== a || (!!s.law && !!t.law)) return [];
    const sign = BigInt(t.side) * t.geom.normal[a].n > 0n ? 1 : -1;
    const H = subQ(t.chart.center[a], s.chart.center[a]);
    if (sign === sgn || BigInt(sgn) * H.n <= 0n) return [];
    const h = I(absQ(H))[1];
    const slab = axes.map((j) =>
      j === a
        ? [Math.min(s.geom.box[a][0], t.geom.box[a][0]), Math.max(s.geom.box[a][1], t.geom.box[a][1])]
        : [
            Math.max(I(s.geom.range[j][0])[1], I(t.geom.range[j][0])[1]),
            Math.min(I(s.geom.range[j][1])[0], I(t.geom.range[j][1])[0]),
          ],
    );
    if (uv.some((j) => slab[j][1] - slab[j][0] <= 2 * h)) return [];
    const hazards = obstacles.filter(
      (o) =>
        o.receiver !== s.id &&
        o.receiver !== t.id &&
        o.every(([l, r], j) => l <= slab[j][1] && r >= slab[j][0]),
    );
    const rough = s.law
      ? room.rectangles[s.id].material.roughness
      : t.law
        ? room.rectangles[t.id].material.roughness
        : 0;
    const volume = axes.map((i) =>
      prepareGapVolume(h, s.color[i], t.color[i], rough, !!s.law, sigma[i][1], albedo[i]),
    );
    function margin(cell) {
      let d = Math.min(
        ...uv.flatMap((j) => [sub(I(cell[j][0]), I(slab[j][0]))[0], sub(I(slab[j][1]), I(cell[j][1]))[0]]),
      );
      for (const o of hazards)
        d = Math.min(
          d,
          Math.max(
            0,
            ...uv.flatMap((j) => [sub(I(cell[j][0]), I(o[j][1]))[0], sub(I(o[j][0]), I(cell[j][1]))[0]]),
          ),
        );
      return Math.max(0, d);
    }
    function footprint(source) {
      const dz = sub(source[a], slab[a]),
        gap = Math.max(0, dz[0], -dz[1]);
      if (!(gap > 0)) return Infinity;
      return Math.max(
        ...uv.map((j) => {
          const v = sub(source[j], slab[j]);
          return div(I(times(h, Math.max(-v[0], v[1]))), I(gap))[1];
        }),
      );
    }
    return [
      {
        other: t.id,
        h,
        prepare(source, windows) {
          const erosion = Math.max(
            footprint(source),
            ...windows.filter((f) => f(slab) > 0).map((f) => footprint(f.virtualBox)),
          );
          return {
            other: t.id,
            h,
            erosion,
            at(cell, wo, peak) {
              const d = margin(cell);
              if (d <= h) return;
              const c = s.law?.direction(wo)?.[a];
              const raw = c ? (sgn > 0 ? c : [-c[1], -c[0]]) : [0, 1];
              const co = [Math.max(0, raw[0]), Math.min(1, raw[1])];
              return axes.map((i) => {
                const use = (dist, B) => {
                  const risk = gapEscape(h, dist, s.color[i], t.color[i], rough, !!s.law, co, sigma[i][1]);
                  const initial = plus(times(B, risk.escape), times(peak[i].air, risk.air));
                  return volume[i] ? Math.min(initial, times(B, volume[i](dist, co))) : initial;
                };
                const bright = use(d, 1),
                  dark = Number.isFinite(erosion) ? sub(I(d), I(erosion))[0] : 0;
                return dark > h ? Math.min(bright, use(dark, Math.max(peak[i].air, peak[i].matte))) : bright;
              });
            },
          };
        },
      },
    ];
  });
}

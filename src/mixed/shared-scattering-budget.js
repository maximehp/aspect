// Competing absorption in walls and in the participating medium, including
// a possible specular turn. The incoming power is used once.
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
import { cubeRootUpper } from './volume-collision-response.js';
import { maximumBoxMean } from './box-flight-mass.js';
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const product = (a, b) => (a && b ? mul(I(a), I(b))[1] : 0);
function cube(v) {
  const x = I(v);
  return mul(x, mul(x, x));
}
export function matteMeanLength(volume) {
  return cubeRootUpper(div(mul(I(48), volume), mul(I(25), pi))[1]);
}
// Rearranging paths through a domain of given volume bounds mean flight
// with any starting point; Beer survival then uses its concavity. A mirrored
// path unfolds into two disjoint segments of a single physical half-ray.
export function angularFlightLimits(box, mirror, sigma) {
  const V = box.reduce((s, r) => mul(s, sub(I(r[1]), I(r[0]))), I(mirror ? 2 : 1));
  const widths = box.map(([l, h]) => sub(I(h), I(l)));
  const volumeLength = Math.min(
    cubeRootUpper(div(mul(I(3), V), mul(I(4), pi))[1]),
    (mirror ? 2 : 1) * maximumBoxMean(widths),
  );
  const matteLength = matteMeanLength(V);
  const collision = (L) =>
    sigma.map((s) => (s[1] ? Math.min(1, sub(I(1), beerEnclosure(product(s[1], L)))[1]) : 0));
  return { volumeLength, matteLength, volume: collision(volumeLength), matte: collision(matteLength) };
}
// Bounds on total scattering energy / incoming energy. For a wall
// absorption share 1-x, its reemission is at most price*(1-x). Each
// scattering emission pays the air-absorption ratio 1/ratio.
export function totalScatterRatio(exterior, wall, air, price, ratio) {
  if (!ratio || (!exterior && !wall)) return 0;
  if (!Number.isFinite(price)) return ratio;
  const q = product(wall, price);
  const debit = Number.isFinite(ratio) && q ? div(I(q), I(ratio)) : I(0);
  const den = add(sub(I(1), I(air)), debit);
  return den[0] > 0 ? Math.min(ratio, div(add(I(exterior), I(q)), den)[1]) : ratio;
}
// x is the fraction of the entering power absorbed in the volume. A last
// surface emitter pays at most wall*(1-x); a last collision pays at most
// min(cap,full*cbrt(x)). The maximum lies at the endpoint, the
// intersection with the cap or the single stationary point.
export function wallAndAir(wall, full, cap) {
  if (!wall) return Math.min(full, cap);
  if (!cap || !full) return wall;
  if (!Number.isFinite(wall)) return Infinity;
  if (!Number.isFinite(full)) return add(I(wall), I(cap))[1];
  const sat = cap >= full ? I(1) : div(I(cap), I(full));
  // In t=cbrt(x), the unsaturated objective is wall*(1-t³)+full*t.
  // When its derivative stays positive right up to the cap (or t=1),
  // every such wall shares the same maximizing air allocation.
  const end = Math.min(1, sat[1]);
  const slope = mul(mul(I(3), I(wall)), mul(I(end), I(end)));
  if (slope[1] <= full) {
    const share = cube(Math.max(0, Math.min(1, sat[0])));
    return add(mul(I(wall), sub(I(1), share)), I(Math.min(full, cap)))[1];
  }
  const stationary = sqrt(div(I(full), mul(I(3), I(wall))));
  if ([...stationary, ...sat].some(Number.isNaN)) return add(I(wall), I(Math.min(full, cap)))[1];
  const t = stationary.map((v, e) => Math.min(1, sat[e], v));
  const x = [Math.max(0, cube(Math.max(0, t[0]))[0]), Math.min(1, cube(t[1])[1])];
  const walls = mul(I(wall), sub(I(1), x));
  return Math.min(
    add(I(wall), I(Math.min(full, cap)))[1],
    add(walls, I(Math.min(cap, product(full, t[1]))))[1],
  );
}

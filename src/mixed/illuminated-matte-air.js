// Positive volume emission above a continuously illuminated Lambertian
// material. One correlated volume integral supplies each receiving face.
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
import { exact, subQ } from '../authored-scalar.js';
import { planarAirOpening } from './planar-air-return.js';
import { solarDonorStrips } from './illuminated-diffuse-transfer.js';
import { clearBoxFlight } from './convex-flight-clearance.js';

const axes = [0, 1, 2];
const sub = (a, b) => add(a, [-b[1], -b[0]]),
  scale = (s, r) => mul(I(s), r);
const sq = (a) => mul(a, a);
const cone = scale(0.5, sub(I(1), div(I(1), sqrt(I(2)))));

// A possible shadow on the receiver satisfies p=b+lambda*(b-q), with
// the same nonnegative lambda on both tangent axes. Enlarging the shadow
// to the product of the two exact interval projections only loses light.
export function possibleMatteScreen(prism, block, target, uv) {
  if (!clearBoxFlight(prism, target.box, [block])) {
    const k = target.axis,
      plane = I(target.qbox[k][0]);
    const q = scale(target.sign, sub(prism[k], plane)),
      b = scale(target.sign, sub(block[k], plane));
    if (b[1] <= 0 || b[0] >= q[1]) return;
    const gap = sub(I(q[0]), I(b[1]))[0],
      far = sub(I(q[1]), I(b[0]))[1];
    const lo = far > 0 && b[0] > 0 ? Math.max(0, div(I(b[0]), I(far))[0]) : 0;
    const hi = gap > 0 ? div(I(b[1]), I(gap))[1] : Infinity;
    const bounds = uv.map((j) => {
      const delta = sub(block[j], prism[j]);
      if (Number.isFinite(hi)) return add(block[j], mul([lo, hi], delta));
      return [
        delta[0] < 0 ? -Infinity : add(I(block[j][0]), scale(lo, I(delta[0])))[0],
        delta[1] > 0 ? Infinity : add(I(block[j][1]), scale(lo, I(delta[1])))[1],
      ];
    });
    if (uv.every((j, i) => bounds[i][0] <= target.box[j][1] && bounds[i][1] >= target.box[j][0]))
      return bounds;
  }
}

export function illuminatedMatteAir(source, medium, air, obstacles) {
  const strips = solarDonorStrips(source);
  if (!strips?.length) return;
  const gate = source.gateGeometry,
    { x, z } = source.clearSolarDomain,
    y = source.axis,
    sign = source.sign;
  const plane = I(source.qbox[y][0]);
  const sourceBlocks = obstacles.filter((b) => b.receiver !== source.receiver);
  const prisms = [],
    planar = [];
  for (const { l, h, bottom, top } of strips) {
    const patch = source.box.map((r) => r.slice());
    patch[x] = [l, h];
    patch[z] = [bottom, top];
    const light = source.solarDrive(patch);
    if (!light) continue;
    const surface = planarAirOpening(source, patch, light, medium, air, sourceBlocks);
    if (surface) planar.push(surface);
    const dx = h - l,
      dz = top - bottom;
    // The box of height a retains a disk of radius a below each point.
    // a maximizes a*(dx-2a)*(dz-2a), then physical clearances restrict it.
    let rise = (dx * dz) / (2 * (dx + dz + Math.sqrt(dx * dx - dx * dz + dz * dz)));
    for (const b of sourceBlocks) {
      if (b[x][1] < l || b[x][0] > h || b[z][1] < bottom || b[z][0] > top) continue;
      const H = scale(sign, sub(b[y], plane));
      if (H[1] > 0) rise = Math.min(rise, H[0]);
    }
    if (!(rise > 0 && Number.isFinite(rise))) continue;
    const prism = patch.map((r) => r.slice());
    prism[x] = [add(I(l), I(rise))[1], sub(I(h), I(rise))[0]];
    prism[z] = [add(I(bottom), I(rise))[1], sub(I(top), I(rise))[0]];
    const end = add(plane, scale(sign, I(rise)));
    prism[y] = sign > 0 ? [plane[1], end[0]] : [end[1], plane[0]];
    for (const j of axes)
      prism[j] = [Math.max(prism[j][0], I(air[j][0])[1]), Math.min(prism[j][1], I(air[j][1])[0])];
    if (prism.some((r) => r[0] >= r[1])) continue;
    const height = scale(gate.sign, sub(patch[x], gate.box[x]));
    const length = add(scale(light.metric, add(height, I(light.spill))), mul(I(rise), sqrt(I(2))));
    // sigma times the first isotropic source equals sigma_s times the
    // incident angular mean. This excludes every unscattered flight.
    const emission = medium.scattering.map((s, c) =>
      Math.max(
        0,
        mul(
          scale(s, I(light.unit[c])),
          mul(cone, beerEnclosure(Math.max(0, mul(gate.sigma[c], length)[1]))),
        )[0],
      ),
    );
    if (emission.some(Boolean)) prisms.push({ prism, emission });
  }
  if (!prisms.length && !planar.length) return;
  return {
    emitter: source.emitter,
    power: source.power,
    prisms: prisms.length,
    collect(target) {
      const uv = axes.filter((j) => j !== target.axis),
        origin = target.box.map((r) => I(r[0] + (r[1] - r[0]) / 2));
      const rows = [];
      for (const { prism, emission } of prisms) {
        const axis = target.axis,
          flight = scale(target.sign, sub(prism[axis], I(target.qbox[axis][0])));
        // The exact zero-height endpoint has zero volume.
        if (
          BigInt(target.sign) * subQ(exact(prism[axis][target.sign > 0 ? 0 : 1]), target.qbox[axis][0]).n <
            0n ||
          flight[1] <= 0
        )
          continue;
        const center = prism.map(([l, h]) => scale(0.5, add(I(l), I(h))));
        const width = prism.map(([l, h]) => sub(I(h), I(l)));
        const volume = width.reduce(mul, I(1)),
          variances = width.map((w) => div(sq(w), I(12)));
        const H = scale(target.sign, sub(center[axis], I(target.qbox[axis][0])));
        if (H[0] <= 0) continue;
        const xy = uv.map((j) => sub(center[j], origin[j]));
        const r2 = xy.reduce(
          (v, u) => add(v, sq(u)),
          add(sq(H), variances.reduce(add, scale(2, variances[axis]))),
        );
        const mass = emission.map((v, c) =>
          Math.max(0, div(mul(scale(v, I(target.color[c])), mul(H, volume)), pi)[0]),
        );
        const screens = obstacles.flatMap((b) => {
          if (b.receiver === target.receiver) return [];
          if (
            b.receiver === source.receiver &&
            BigInt(sign) * subQ(target.qbox[y][sign > 0 ? 0 : 1], source.qbox[y][0]).n >= 0n
          )
            return [];
          const r = possibleMatteScreen(prism, b, target, uv);
          return r ? [r] : [];
        });
        rows.push({ screens, mass, xy, r2 });
      }
      const same =
        source.axis === target.axis &&
        sign === target.sign &&
        subQ(source.qbox[y][0], target.qbox[y][0]).n === 0n;
      const windows = same ? planar : [];
      if (!rows.length && !windows.length) return;
      return {
        planar: windows.length,
        prisms: rows.length,
        screens: rows.reduce((n, r) => n + r.screens.length, 0),
        read(p) {
          const sums = axes.map(() => [I(0), I(0)]),
            xy = uv.map((j) => sub(I(p[j]), origin[j]));
          const offset = sq(xy[0]),
            shift = add(offset, sq(xy[1]));
          for (const row of rows) {
            if (row.screens.some((b) => uv.every((j, t) => p[j] >= b[t][0] && p[j] <= b[t][1]))) continue;
            // Height-weighted E[r²] has the two additional normal variances
            // already included in r2. All visible volume enters one Jensen bound.
            const d2 = sub(add(row.r2, shift), scale(2, add(mul(row.xy[0], xy[0]), mul(row.xy[1], xy[1]))));
            for (const c of axes)
              if (row.mass[c]) {
                sums[c][0] = add(sums[c][0], I(row.mass[c]));
                sums[c][1] = add(sums[c][1], scale(row.mass[c], d2));
              }
          }
          const volume = sums.map(([m, d], c) => {
            if (m[0] <= 0) return 0;
            const r2 = div(d, m);
            if (!(r2[1] > 0 && Number.isFinite(r2[1]))) return 0;
            const r = sqrt(I(r2[1]));
            return Math.max(
              0,
              div(mul(m, beerEnclosure(Math.max(0, mul(gate.sigma[c], r)[1]))), mul(I(r2[1]), r))[0],
            );
          });
          if (!windows.length) return volume;
          const fromPlane = [0, 0, 0];
          for (const window of windows) {
            const rgb = window.read(p);
            if (rgb)
              for (const c of axes)
                if (rgb[c]) fromPlane[c] = Math.max(0, add(I(fromPlane[c]), I(rgb[c]))[0]);
          }
          return volume.map((v, c) => Math.max(v, mul(I(target.color[c]), I(fromPlane[c]))[0]));
        },
      };
    },
  };
}

// Physical supply that has entered through a pane, visited the room
// mirror, and reflected at the pane at least once before redistribution.
import { exact, addQ, subQ, absQ, crossQ } from '../authored-scalar.js';
import { interval as I, add, mul, div, sqrt, beerEnclosure } from '../elementary-interval.js';
import { exactBoxGeometry } from '../rounded-box.js';
import { sheetChart } from '../sheet-geometry.js';
import { excludesPlateReturn } from './pane-room-return.js';
const zero = () => [0, 0, 0],
  band = () => [zero(), zero()],
  axes = [0, 1, 2];
const rgb = (v) => v?.length === 3 && v.every((x) => Number.isFinite(x) && x >= 0);
const minus = (a, b) => add(a, [-b[1], -b[0]]),
  clip = (a, b) => [Math.max(a[0], b[0]), Math.min(a[1], b[1])];
const mag = (r) => [Math.max(0, r[0], -r[1]), Math.max(-r[0], r[1])];
const valid = (u, v, d) =>
  [u, v].every((x) => Number.isFinite(x) && Math.abs(x) <= 1) &&
  d?.length === 3 &&
  d.every(Number.isFinite) &&
  d.some(Boolean);
function extent(s, j) {
  const h = addQ(absQ(s.axisU[j]), absQ(s.axisV[j]));
  return [I(subQ(s.center[j], h))[0], I(addQ(s.center[j], h))[1]];
}
const empty = (r) => r.some(([l, h]) => l > h);
const scaled = (v, w) => (v && w ? mul(I(v), I(w))[1] : 0);
function flatZero(excluded, reverseExcluded) {
  const result = {
    excluded,
    reverseExcluded,
    sourceExcluded: true,
    firstReflectionUpper: Object.freeze(zero()),
    read: (u, v, w) => (valid(u, v, w) ? band() : undefined),
    withPower: (v) => (rgb(v) ? result : undefined),
  };
  return result;
}
export function paneReturnSupply(room, emitter, aperture, reflector, getFlight) {
  const source = room.rectangles[emitter],
    p = room.rectangles[aperture],
    m = room.rectangles[reflector];
  if (
    !rgb(source?.emission?.[0]?.rgb) ||
    source.emission.length !== 1 ||
    source.emission[0].powers?.some(Boolean) ||
    p?.material?.kind !== 'thinGlass' ||
    !Number.isFinite(p.material.ior) ||
    p.material.ior < 1 ||
    !rgb(p.material.transmittance) ||
    p.material.transmittance.some((x) => x > 1) ||
    m?.material?.kind !== 'mirror' ||
    !rgb(m.material.reflectance) ||
    m.material.reflectance.some((x) => x > 1)
  )
    return;
  const A = sheetChart(p),
    B = sheetChart(m),
    n = crossQ(A.axisU, A.axisV),
    b = crossQ(B.axisU, B.axisV);
  if (!n.some((x) => x.n) || !b.some((x) => x.n)) return;
  const excluded = excludesPlateReturn(A, B),
    reverseExcluded = excludesPlateReturn(B, A);
  if (excluded || p.material.ior === 1 || !m.material.reflectance.some(Boolean))
    return flatZero(excluded, reverseExcluded);
  if (crossQ(n, b).some((x) => x.n)) return;
  const flight = getFlight(),
    beam = flight?.entry.planeBeam;
  if (!beam) return;
  const { k, uv, sign, frame, plate } = beam,
    delta = I(subQ(B.center[k], A.center[k]));
  const height = mul(I(sign), delta);
  if (height[1] < 0) return flatZero(false, reverseExcluded);
  if (height[0] <= 0) return;
  const rect = frame.map(([l, h]) => [l[0], h[1]]),
    mirror = uv.map((j) => extent(B, j));
  const middle = rect.map((r, i) => clip(r, mirror[i]));
  if (empty(middle)) return flatZero(false, reverseExcluded);
  const displacement = beam.slopes
    .map((s) => mul(s, delta))
    .map((s, i) => {
      const r = rect[i],
        m = middle[i],
        h = mul(I(0.5), minus(I(r[1]), I(r[0])))[1];
      // Both endpoints are on the same finite pane. Their midpoint in its
      // plane is the perpendicular projection of the mirror encounter.
      return clip(clip(clip(s, minus(m, r)), minus(r, m)), [-h, h]);
    });
  if (empty(displacement)) return flatZero(false, reverseExcluded);
  const slope = displacement.map((r) => mul(I(sign), div(r, height)));
  const first = rect.map((r, i) =>
    clip(clip(r, minus(middle[i], displacement[i])), minus(r, mul(I(2), displacement[i]))),
  );
  if (empty(first)) return flatZero(false, reverseExcluded);
  const sl = slope.map(mag),
    norm2 = sl.reduce((v, r) => add(v, mul(r, r)), I(1));
  const cos = div(I(1), sqrt(norm2));
  cos[0] = Math.max(0, cos[0]);
  cos[1] = Math.min(1, cos[1]);
  const projected = Math.min(
    flight.entry.projectedAngle,
    div(mul(...slope.map(([l, h]) => minus(I(h), I(l)))), mul(norm2, norm2))[1],
  );
  const cut = beam.cut(first);
  if (!cut) return;
  const R = plate.range(cos, true);
  // For each polarization the same plate first transmits, then reflects.
  // R(1-R) peaks at R=1/2. The mirror preserves the two intensities here.
  const r = Math.max(R[0], Math.min(0.5, R[1])),
    TR = mul(I(r), minus(I(1), I(r)))[1];
  const silver = m.material.reflectance.slice(),
    tint = p.material.transmittance.slice();
  const sigma = flight.sigma;
  const gateClear =
    (room.solids ?? []).every(
      (s) =>
        s.material?.kind !== 'dielectric' ||
        s.vertices.every((p) => subQ(exact(p[k]), A.center[k]).n * BigInt(sign) > 0n),
    ) &&
    (room.roundedBoxes ?? []).every((b) => {
      if (b.material?.kind !== 'dielectric') return true;
      const sphere = exactBoxGeometry(b);
      if (!sphere.halfSize.every((h) => !subQ(h, sphere.radius).n)) return false;
      const near = sign > 0 ? subQ(sphere.center[k], sphere.radius) : addQ(sphere.center[k], sphere.radius);
      return subQ(near, A.center[k]).n * BigInt(sign) > 0n;
    });
  const inside =
    gateClear &&
    [A, B].every((sheet) =>
      axes.every((j) => {
        const h = addQ(absQ(sheet.axisU[j]), absQ(sheet.axisV[j]));
        return (
          subQ(subQ(sheet.center[j], h), flight.box[j][0]).n >= 0n &&
          subQ(flight.box[j][1], addQ(sheet.center[j], h)).n >= 0n
        );
      }),
    );
  const survival = (c, h) => (inside ? beerEnclosure(Math.max(0, mul(sigma[c], I(h))[0]))[1] : 1);
  const length = mul(mul(I(2), height), sqrt(norm2))[0];
  const firstUnit = silver.map((v, c) =>
    Math.min(
      flight.entry.power[c],
      scaled(cut.area[1], scaled(projected, scaled(TR, scaled(v, scaled(tint[c], survival(c, length)))))),
    ),
  );
  const Ac = A.center.map(I),
    U = A.axisU.map(I),
    V = A.axisV.map(I);
  function withPower(value) {
    if (!rgb(value)) return;
    const power = value.slice();
    return {
      excluded: false,
      reverseExcluded,
      sourceExcluded: false,
      firstReflectionUpper: Object.freeze(firstUnit.map((v, c) => scaled(v, power[c]))),
      read(u, v, d) {
        if (!valid(u, v, d)) return;
        if (d[k] * sign <= 0) return band();
        const values = uv.map((j) => d[j] / d[k]);
        if (!values.every(Number.isFinite)) return band();
        const shift = values.map((x) => mul(delta, add(I(x), I(0))));
        if (empty(shift.map((s, i) => clip(s, displacement[i])))) return band();
        const coord = uv.map((j) => add(Ac[j], add(mul(I(u), U[j]), mul(I(v), V[j]))));
        if (
          empty(coord.map((x, i) => clip(minus(x, shift[i]), middle[i]))) ||
          empty(coord.map((x, i) => clip(minus(x, mul(I(2), shift[i])), rect[i])))
        )
          return band();
        const slopes = shift.map((r) => div(mul(I(sign), r), height)),
          norm = sqrt(slopes.reduce((s, x) => add(s, mul(mag(x), mag(x))), I(1)));
        const mu = div(I(1), norm),
          upper = plate.range([Math.max(0, mu[0]), Math.min(1, mu[1])])[1];
        const chord = mul(mul(I(2), height), norm)[0];
        return [
          zero(),
          power.map((x, c) =>
            scaled(x, scaled(tint[c], scaled(silver[c], scaled(survival(c, chord), upper)))),
          ),
        ];
      },
      withPower,
    };
  }
  return withPower(source.emission[0].rgb);
}

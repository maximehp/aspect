// A common free prism admits all chords between two congruent physical
// subdomains. The minimum projected solid angle over that footprint is
// attained at a corner, by monotonicity of the even two-plane kernel.
import { exact, subQ } from '../authored-scalar.js';
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
import { sheetChart } from '../sheet-geometry.js';
import { clearMatteInterior } from './clear-matte-interior.js';
import { projectedAperturePrimitive } from './projected-aperture-primitive.js';
const axes = [0, 1, 2],
  sub = (a, b) => add(a, [-b[1], -b[0]]);
export function clearParallelReturn(room, d, other, source, obstacles, sigma) {
  const k = d.axis,
    uv = axes.filter((j) => j !== k);
  if (other.axis !== k || other.sign === d.sign) return;
  const h = mul(I(d.sign), I(subQ(other.qbox[k][0], d.qbox[k][0])));
  if (h[0] <= 0) return;
  const slab = [Math.min(d.box[k][0], other.box[k][0]), Math.max(d.box[k][1], other.box[k][1])];
  const masks = [];
  for (const o of obstacles) {
    if (o.receiver === d.receiver || o.receiver === other.receiver || o[k][1] < slab[0] || o[k][0] > slab[1])
      continue;
    if (o.receiver !== undefined) {
      const sheet = sheetChart(room.rectangles[o.receiver]);
      if (
        !sheet.axisU[k].n &&
        !sheet.axisV[k].n &&
        [d, other].some((t) => subQ(sheet.center[k], t.qbox[k][0]).n === 0n)
      )
        continue;
    }
    masks.push(uv.map((j) => o[j]));
  }
  const qbox = d.qbox.map((r, j) =>
    j === k
      ? r
      : [
          exact(Math.max(source.box[j][0], I(d.qbox[j][0])[1], I(other.qbox[j][0])[1])),
          exact(Math.min(source.box[j][1], I(d.qbox[j][1])[0], I(other.qbox[j][1])[0])),
        ],
  );
  const face = clearMatteInterior({ ...d, qbox }, masks, other);
  if (!face) return;
  const widths = uv.map((j) => sub(I(face[j][1]), I(face[j][0])));
  const slopes = widths.map((w) => [0, Math.max(0, div(w, h)[0])]);
  const F = div(projectedAperturePrimitive(slopes, [0, 0, 1]), pi)[0];
  const far = sqrt(widths.reduce((s, w) => add(s, mul(w, w)), mul(h, h)));
  const incoming = sigma.map((s, c) => {
    const T = beerEnclosure(Math.max(0, mul(s, far)[1]));
    return Math.max(0, mul(mul(I(F), T), I(other.color[c]))[0]);
  });
  const loop = incoming.map((v, c) =>
    v
      ? Math.max(
          0,
          mul(mul(I(v), I(d.color[c])), mul(I(F), beerEnclosure(Math.max(0, mul(sigma[c], far)[1]))))[0],
        )
      : 0,
  );
  const contains = (cell) => uv.every((j) => cell[j][0] >= face[j][0] && cell[j][1] <= face[j][1]);
  return { face, incoming, loop, contains };
}

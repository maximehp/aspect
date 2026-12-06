// An authored Lambertian sheet or a rectangular subdomain of it.
import { sheetChart } from '../sheet-geometry.js';
import { exact, addQ, subQ, absQ, crossQ } from '../authored-scalar.js';
import { interval as I } from '../elementary-interval.js';
const axes = [0, 1, 2];
const cmp = (a, b) => a.n * b.d - b.n * a.d;
export function axialMatteDomain(room, index, side, patch) {
  const rec = room.rectangles[index],
    material = rec?.material ?? { kind: 'diffuse', color: rec?.color };
  if (
    !rec ||
    rec.emission ||
    material.kind !== 'diffuse' ||
    ![1, -1].includes(side) ||
    material.color?.length !== 3 ||
    !material.color.every((c) => Number.isFinite(c) && c >= 0 && c <= 1)
  )
    return;
  const c = sheetChart(rec);
  if (![c.axisU, c.axisV].every((v) => v.filter((q) => q.n).length === 1)) return;
  const N = crossQ(c.axisU, c.axisV),
    a = N.findIndex((q) => q.n);
  if (a < 0) return;
  const orientation = side * (N[a].n > 0n ? 1 : -1);
  const full = axes.map((j) => {
    const w = addQ(absQ(c.axisU[j]), absQ(c.axisV[j]));
    return [subQ(c.center[j], w), addQ(c.center[j], w)];
  });
  if (
    patch &&
    (patch.length !== 3 ||
      patch.some(
        (r, j) =>
          r?.length !== 2 ||
          !r.every(Number.isFinite) ||
          r[0] > r[1] ||
          cmp(exact(r[0]), full[j][0]) < 0n ||
          cmp(exact(r[1]), full[j][1]) > 0n,
      ))
  )
    return;
  const inner = patch ?? full.map(([l, h]) => [I(l)[1], I(h)[0]]);
  const qbox = patch ? patch.map((r) => r.map(exact)) : full;
  const box = qbox.map(([l, h]) => [I(l)[0], I(h)[1]]);
  return {
    receiver: index,
    side,
    axis: a,
    sign: orientation,
    box,
    qbox,
    color: material.color,
    accepts(p) {
      return (
        p?.length === 3 &&
        p.every(Number.isFinite) &&
        p.every(
          (x, j) =>
            (x >= inner[j][0] && x <= inner[j][1]) ||
            (cmp(exact(x), qbox[j][0]) >= 0n && cmp(exact(x), qbox[j][1]) <= 0n),
        )
      );
    },
  };
}

// Every corner of a finite rectangular light must be obscured. For a
// parallel rectangular screen, each tip projects an axial rectangle. Their
// intersection hides the entire convex source through this physical face.
import { interval as I, add, mul, div } from '../elementary-interval.js';
import { subQ } from '../authored-scalar.js';
const sub = (a, b) => add(a, [-b[1], -b[0]]);
export function parallelSheetUmbra(sheet, emitter, axis, plane, sign, x, z) {
  if (!sheet?.axial || sheet.normal !== axis) return;
  const h = mul(I(sign), I(subQ(sheet.qbox[axis][0], plane)));
  if (h[0] <= 0) return;
  const origin = I(sheet.qbox[axis][0]);
  const scale = emitter.points.map((p) => {
    const den = mul(I(sign), sub(p[axis], origin));
    return den[0] > 0 ? div(h, den) : undefined;
  });
  if (!scale.every(Boolean)) return;
  const edges = [x, z].map((j) =>
    sheet.qbox[j].map((q, e) => {
      const side = I(q);
      const tips = scale.map((t, i) => add(side, mul(t, sub(side, emitter.points[i][j])))[1 - e]);
      return e ? Math.min(...tips) : Math.max(...tips);
    }),
  );
  return edges.every(([l, h]) => l < h) ? edges : undefined;
}

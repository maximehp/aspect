// Signs attained by the true shape relative to a plane. In local coordinates
// the fillet is its core plus a Euclidean ball. Transform the plane covector
// by the inverse transpose, retaining the ball's support as a squared radical.
import { exact, addQ, subQ, mulQ, divQ, absQ, dotQ, crossQ } from './authored-scalar.js';
import { exactBoxGeometry } from './rounded-box.js';
import { sheetChart } from './sheet-geometry.js';

export function supportForm(s) {
  if (!s.axes) return sheetChart(s);
  const { center, axes, radius, halfSize } = exactBoxGeometry(s);
  const cofactors = axes.map((_, k) => crossQ(axes[(k + 1) % 3], axes[(k + 2) % 3]));
  const determinant = dotQ(axes[0], cofactors[0]);
  return {
    center,
    dual: cofactors.map((a) => a.map((x) => divQ(x, determinant))),
    radius,
    core: halfSize.map((h) => subQ(h, radius)),
  };
}
export function planeExtrema(form, row) {
  const n = row.slice(0, 3).map((v) => exact({ n: v, d: 1n }));
  const center = addQ(dotQ(n, form.center), { n: row[3], d: 1n });
  let extent, ball2;
  if (form.dual) {
    const local = form.dual.map((v) => dotQ(v, n));
    extent = dotQ(local.map(absQ), form.core);
    ball2 = mulQ(mulQ(form.radius, form.radius), dotQ(local, local));
  } else {
    extent = addQ(absQ(dotQ(n, form.axisU)), absQ(dotQ(n, form.axisV)));
    ball2 = exact(0);
  }
  function signWithBall(h) {
    if (h.n > 0n) return 1;
    const d = subQ(ball2, mulQ(h, h)).n;
    return d < 0n ? -1 : d > 0n ? 1 : 0;
  }
  return [-signWithBall(subQ(extent, center)), signWithBall(addQ(extent, center))];
}

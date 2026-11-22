// Normalized projected area of a spherical cap clipped to a hemisphere.
// The two endpoints are where the small circle crosses the receiving horizon.
import { exactBoxGeometry } from './rounded-box.js';
import { transferIntegral } from './light-work.js';
import { capExpression } from './cap-arithmetic.js';
import { exact, dotQ, addQ, subQ, mulQ, divQ } from './authored-scalar.js';
import { sheetForms } from './optical-incidence.js';
import { supportForm, planeExtrema } from './shape-support.js';

export function sphereExpression(receiver, source, shapes) {
  if (receiver.axes || !source.axes) return null;
  const g = exactBoxGeometry(source);
  if (
    g.halfSize.some((h) => subQ(h, g.radius).n) ||
    g.axes.some((a, i) => g.axes.some((b, j) => subQ(dotQ(a, b), exact(i === j ? 1 : 0)).n))
  )
    return null;
  const src = supportForm(source),
    dst = supportForm(receiver);
  const sheet = sheetForms(receiver);
  const planes = [sheet.support, ...sheet.sides];
  // Exclude surface intersection. A separating face or edge plane suffices.
  if (
    !planes.some((l) => {
      const [a, b] = planeExtrema(src, l),
        [c, d] = planeExtrema(dst, l);
      return (a > 0 && d <= 0) || (b < 0 && c >= 0);
    })
  )
    return null;
  for (const shape of shapes) {
    if (shape === receiver || shape === source) continue;
    const obstacle = supportForm(shape);
    const barrier = shape.axes ? null : sheetForms(shape);
    const candidates = barrier ? [...planes, barrier.support, ...barrier.sides] : planes;
    if (
      !candidates.some((l) => {
        const [a, b] = planeExtrema(src, l),
          [c, d] = planeExtrema(dst, l),
          [e, f] = planeExtrema(obstacle, l);
        return (
          (e > 0 && b <= 0 && d <= 0) ||
          (f < 0 && a >= 0 && c >= 0) ||
          (e >= 0 && b < 0 && d < 0) ||
          (f <= 0 && a > 0 && c > 0)
        );
      })
    )
      return null;
  }
  const N = sheet.support.slice(0, 3).map((n) => ({ n, d: 1n }));
  const H = addQ(dotQ(N, g.center), { n: sheet.support[3], d: 1n });
  const height2 = divQ(mulQ(H, H), dotQ(N, N)),
    radius2 = mulQ(g.radius, g.radius);
  transferIntegral();
  return {
    kind: 'spherical-cap',
    positiveSide: H.n >= 0n,
    normal: N,
    partial: subQ(height2, radius2).n < 0n,
    exactCenter: g.center,
    radius2,
    height2,
  };
}
export function sphereGain(law, p, n) {
  const front = dotQ(law.normal, n.map(exact)).n > 0n;
  if (law.partial) return capExpression(law, p, front);
  if (front !== law.positiveSide) return null;
  const d = law.exactCenter.map((x, k) => subQ(x, exact(p[k]))),
    d2 = dotQ(d, d);
  const g2 = divQ(mulQ(mulQ(law.radius2, law.radius2), law.height2), mulQ(d2, mulQ(d2, d2)));
  return (ctx) => ctx.sqrt(ctx.from(g2));
}

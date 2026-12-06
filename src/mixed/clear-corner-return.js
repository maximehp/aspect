// Two perpendicular Lambertian faces ending at the same edge. An empty
// rectangular prism admits every chord between its two physical ports.
// The projected minimum over each receiving face closes every round trip.
import { subQ } from '../authored-scalar.js';
import { interval as I, add, mul } from '../elementary-interval.js';
import { minimumPupil } from './sheet-pupil.js';
import { openIntervals } from './illuminated-diffuse-transfer.js';
const sub = (a, b) => add(a, [-b[1], -b[0]]);
export function clearCornerReturn(a, b, blocks, sigma) {
  const i = a.axis,
    j = b.axis,
    k = 3 - i - j;
  if (i === j || ![a, b].every((s) => s.axis !== undefined)) return;
  const ends = (sheet, owner) => sheet.qbox[owner.axis][Number(owner.sign < 0)];
  if (subQ(ends(a, b), b.qbox[j][0]).n || subQ(ends(b, a), a.qbox[i][0]).n) return;
  const origin = [I(a.qbox[i][0]), I(b.qbox[j][0])];
  const signed = (r, s, p) => mul(I(s), sub(r, p));
  const reach = Math.min(
    signed(I(b.qbox[i][Number(a.sign > 0)]), a.sign, origin[0])[0],
    signed(I(a.qbox[j][Number(b.sign > 0)]), b.sign, origin[1])[0],
  );
  const common = [
    Math.max(I(a.qbox[k][0])[1], I(b.qbox[k][0])[1]),
    Math.min(I(a.qbox[k][1])[0], I(b.qbox[k][1])[0]),
  ];
  if (!(reach > 0 && common[1] > common[0])) return;
  const masks = blocks.flatMap((o) => {
    const x = signed(o[i], a.sign, origin[0]),
      y = signed(o[j], b.sign, origin[1]);
    if (x[1] <= 0 || y[1] <= 0) return [];
    return [{ begin: Math.max(0, x[0], y[0]), range: o[k] }];
  });
  const widths = [reach, ...masks.map((m) => m.begin).filter((v) => v > 0 && v < reach)];
  let best,
    merit = 0;
  for (const width of widths) {
    for (const span of openIntervals(
      ...common,
      masks.filter((m) => m.begin < width).map((m) => m.range),
    )) {
      const score = width * (span[1] - span[0]);
      if (score > merit) {
        best = { width, span };
        merit = score;
      }
    }
  }
  if (!best) return;
  const { width, span } = best;
  const inset = (p, s) => {
    const near = add(p, mul(I(s), mul(I(0.5), I(width)))),
      far = add(p, mul(I(s), I(width)));
    return s > 0 ? [near[1], far[0]] : [far[1], near[0]];
  };
  const face = a.box.map((r) => r.slice()),
    otherFace = b.box.map((r) => r.slice());
  face[j] = inset(origin[1], b.sign);
  otherFace[i] = inset(origin[0], a.sign);
  face[k] = otherFace[k] = [add(I(span[0]), I(0))[1], sub(I(span[1]), I(0))[0]];
  if ([face[j], otherFace[i], face[k]].some((r) => r[1] <= r[0])) return;
  const lower = (x, y) => Math.max(0, mul(I(x), I(y))[0]);
  const forward = minimumPupil(face, i, j, b.sign, otherFace, (p) => signed(p[i], a.sign, origin[0]), sigma);
  const reverse = minimumPupil(otherFace, j, i, a.sign, face, (p) => signed(p[j], b.sign, origin[1]), sigma);
  const incoming = b.color.map((rho, c) => lower(rho, forward[c]));
  const loop = incoming.map((v, c) => lower(v, lower(a.color[c], reverse[c])));
  return { face, otherFace, incoming, loop };
}

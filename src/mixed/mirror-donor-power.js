// Opposite endpoints have independent linear cosine weights. Keep their
// first moments when applying convex Beer and inverse-distance loss.
import { interval as I, add, mul, div, sqrt, beerEnclosure } from '../elementary-interval.js';
import { possibleFlightOrigin } from './convex-flight-clearance.js';
import { openIntervals } from './illuminated-diffuse-transfer.js';
const axes = [0, 1, 2],
  sub = (a, b) => add(a, [-b[1], -b[0]]);
const dot = (a, b) => axes.reduce((s, j) => add(s, mul(a[j], b[j])), I(0));
const diff = (a, b) => a.map((v, j) => sub(v, b[j]));
const scale = (a, b) => a.map((v) => mul(v, b));
const plus = (a, b) => a.map((v, j) => add(v, b[j]));
function centroidShift(u, v, n, height) {
  return scale(plus(scale(u, dot(u, n)), scale(v, dot(v, n))), div(I(1), mul(I(3), height)));
}
export function clearMirrorDonorPower(sheet, n, area, mirrorBox, tips, d, strip, screens, index, sigma, rho) {
  const b = strip.box,
    z = strip.longitudinal,
    cuts = [];
  for (const o of screens) {
    if (o.receiver === d.receiver || o.receiver === index) continue;
    const cut = possibleFlightOrigin(b, mirrorBox, o, z, tips);
    if (cut) cuts.push(cut);
  }
  const result = [-1, 1].map(() => ({ power: [0, 0, 0], directions: undefined })),
    m = sheet.center.map(I),
    U = sheet.axisU.map(I),
    V = sheet.axisV.map(I);
  const reflection = axes.map((j) => axes.map((k) => sub(mul(I(2), mul(n[j], n[k])), I(j === k ? 1 : 0))));
  const donorNormal = axes.map((j) => I(j === d.axis ? d.sign : 0));
  const H = mul(I(d.sign), sub(m[d.axis], I(d.qbox[d.axis][0])));
  if (H[0] <= 0 || mul(I(d.sign), sub(mirrorBox[d.axis], I(d.qbox[d.axis][0])))[0] < 0) return result;
  const sm = centroidShift(U, V, donorNormal, H),
    third = div(I(1), I(3));
  for (const [lo, hi] of openIntervals(...b[z], cuts)) {
    const patch = b.map((r, j) => (j === z ? [lo, hi] : r));
    const signed = dot(n, diff(patch, m)),
      side = signed[0] > 0 ? 1 : signed[1] < 0 ? -1 : 0;
    if (!side) continue;
    const centre = patch.map(([l, h]) => mul(I(0.5), add(I(l), I(h))));
    centre[d.axis] = I(d.qbox[d.axis][0]);
    const tangents = axes.filter((j) => j !== d.axis);
    const [u, v] = tangents.map((j) =>
      axes.map((k) => (k === j ? mul(I(0.5), sub(I(patch[j][1]), I(patch[j][0]))) : I(0))),
    );
    const sn = scale(n, I(side)),
      D = dot(sn, diff(centre, m));
    if (D[0] <= 0) continue;
    const sd = centroidShift(u, v, sn, D),
      c = diff(m, centre);
    const variance = [U, V, u, v].reduce((s, v) => add(s, dot(v, v)), I(0));
    const r2 = add(add(dot(c, c), mul(third, variance)), mul(I(2), sub(dot(c, diff(sm, sd)), dot(sm, sd))));
    const areaDonor = tangents.reduce((a, j) => mul(a, sub(I(patch[j][1]), I(patch[j][0]))), I(1));
    const hi2 = I(r2[1]);
    if (!(hi2[0] > 0)) continue;
    const factor = div(mul(mul(area, areaDonor), mul(H, D)), mul(hi2, hi2));
    const face = result[side > 0 ? 1 : 0];
    if (!strip.unit.some((v, j) => v && rho[j])) continue;
    // Every admitted ray reflects away from its virtual donor. The mirror
    // plane contains all mirror endpoints, so the normal offset depends
    // only on the donor. Reflection preserves the physical chord length.
    const chord = diff(mirrorBox, patch);
    const length = sqrt(
      chord.reduce((s, r) => {
        const lo = Math.max(0, r[0], -r[1]),
          hi = Math.max(-r[0], r[1]);
        return add(s, mul([lo, hi], [lo, hi]));
      }, I(0)),
    );
    const donorOffset = diff(patch, m);
    const outgoing = axes.map((j) => {
      if (length[0] <= 0) return [-1, 1];
      const virtual = add(sub(mirrorBox[j], m[j]), dot(reflection[j], donorOffset));
      const v = div(virtual, length);
      return [Math.max(-1, v[0]), Math.min(1, v[1])];
    });
    face.directions = face.directions
      ? outgoing.map(([l, h], j) => [Math.min(l, face.directions[j][0]), Math.max(h, face.directions[j][1])])
      : outgoing;
    for (const j of axes) {
      if (!strip.unit[j] || !rho[j]) continue;
      const tau = mul(sigma[j], sqrt(hi2));
      const flux = mul(factor, mul(I(rho[j]), mul(I(strip.unit[j]), beerEnclosure(Math.max(0, tau[1])))));
      face.power[j] = Math.max(0, add(I(face.power[j]), flux)[0]);
    }
  }
  return result;
}

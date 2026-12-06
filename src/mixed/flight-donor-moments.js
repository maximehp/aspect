import { interval as I, add, mul, div } from '../elementary-interval.js';
import { openIntervals } from './illuminated-diffuse-transfer.js';
const zero = I(0),
  sub = (a, b) => add(a, [-b[1], -b[0]]);

// If Y can be hidden from X by B, Y=B+lambda(B-X) for one
// nonnegative lambda. Intersect the necessary lambda range on all
// three coordinates before projecting it onto either donor coordinate.
export function projectedShadow(box, block, eye, axes) {
  let low = 0,
    high = Infinity;
  const slope = block.map((b, j) => sub(b, eye[j]));
  for (let j = 0; j < 3; j++) {
    const gap = sub(box[j], block[j]);
    for (const [a, b] of [
      [gap[0], slope[j][1]],
      [-gap[1], -slope[j][0]],
    ]) {
      if (a > 0) {
        if (b <= 0) return;
        low = Math.max(low, div(I(a), I(b))[0]);
      } else if (b < 0) high = Math.min(high, div(I(-a), I(-b))[1]);
    }
  }
  if (low > high) return;
  const cuts = [];
  for (const j of axes) {
    const [a, b] = slope[j],
      origin = I(box[j][0]),
      width = sub(I(box[j][1]), origin);
    const l =
      a < 0 && !Number.isFinite(high)
        ? 0
        : div(sub(add(I(block[j][0]), mul(I(a), I(a < 0 ? high : low))), origin), width)[0];
    const h =
      b > 0 && !Number.isFinite(high)
        ? 1
        : div(sub(add(I(block[j][1]), mul(I(b), I(b > 0 ? high : low))), origin), width)[1];
    if (l >= 1 || h <= 0) return;
    cuts.push([l > 0 ? l : 0, h < 1 ? h : 1]);
  }
  return cuts;
}
function primitive(x) {
  const a = I(x),
    b = mul(a, a);
  return [a, mul(I(0.5), b), div(mul(a, b), I(3))];
}
// Integrate by parts in u. At a physical shadow endpoint only the
// jump of the free v moments matters. Coincident changes act together.
// This keeps area, centroid and radial variance without a visibility mesh.
export function freeMoments(cuts) {
  if (cuts.some(([u, v]) => u[0] === 0 && u[1] === 1 && v[0] === 0 && v[1] === 1)) return;
  const events = new Map([
    [0, []],
    [1, []],
  ]);
  for (const cut of new Set(cuts))
    for (const x of cut[0]) {
      if (!events.has(x)) events.set(x, []);
      events.get(x).push(cut);
    }
  const active = new Set();
  let before = [zero, zero, zero],
    mass = zero;
  const first = [zero, zero],
    second = [zero, zero];
  for (const x of [...events.keys()].sort((a, b) => a - b)) {
    for (const cut of events.get(x)) if (!active.delete(cut)) active.add(cut);
    const after = [zero, zero, zero];
    if (x < 1)
      for (const [l, h] of openIntervals(
        0,
        1,
        Array.from(active, (c) => c[1]),
      )) {
        const a = primitive(l),
          b = primitive(h);
        for (let j = 0; j < 3; j++) after[j] = add(after[j], sub(b[j], a[j]));
      }
    const jump = before.map((a, j) => sub(a, after[j])),
      u = primitive(x);
    mass = add(mass, mul(u[0], jump[0]));
    for (let j = 0; j < 2; j++) {
      first[j] = add(first[j], mul(u[1 - j], jump[j]));
      second[j] = add(second[j], mul(u[2 - 2 * j], jump[2 * j]));
    }
    before = after;
  }
  if (!(mass[0] > 0)) return;
  const mean = first.map((a) => div(a, mass));
  const variance = second.map((a, j) => Math.min(0.25, sub(div(a, mass), mul(mean[j], mean[j]))[1]));
  if (![...mean.flat(), ...variance].every(Number.isFinite) || variance.some((x) => x < 0)) return;
  return { fraction: Math.min(1, mass[0]), mean, variance };
}
export function remainingDonor(row, hits, p, v) {
  const axes = [0, 1, 2].filter((j) => j !== row.axis);
  const cuts = [];
  for (const {
    span: [l, h],
    box,
  } of hits) {
    const eye = p.map((x, j) => add(x, mul([l, h], v[j])));
    const cut = projectedShadow(row.box, box, eye, axes);
    if (cut) cuts.push(cut);
  }
  const free = freeMoments(cuts);
  if (!free) return;
  const centre = row.centre.slice();
  let variance = zero;
  for (const [k, j] of axes.entries()) {
    const w = row.widths[k];
    centre[j] = add(I(row.box[j][0]), mul(w, free.mean[k]));
    variance = add(variance, mul(mul(w, w), I(free.variance[k])));
  }
  return { centre, variance: I(variance[1]), fraction: free.fraction };
}

// A moving shadow may cover every donor point at some time while
// covering very little area at any one time. At height H above the
// donor the perspective scale is H/(H-z). Both its maximum and its
// spread over blocker heights decrease with H. Translation cancels
// from the width of a zero-thickness shadow.
export function movingDonor(row, hits, p, v, span) {
  const { axis, sign, centre, widths } = row;
  const transverse = [0, 1, 2].filter((j) => j !== axis);
  const abs = ([l, h]) => Math.max(-l, h);
  let covered = zero;
  for (const hit of hits) {
    const l = Math.max(span[0], hit.span[0]),
      h = Math.min(span[1], hit.span[1]);
    if (l >= h) continue;
    const eye = p.map((x, j) => add(x, mul([l, h], v[j])));
    const H = mul(I(sign), sub(eye[axis], centre[axis]))[0];
    const z = mul(I(sign), sub(hit.box[axis], centre[axis]));
    if (z[1] <= 0) continue;
    const near = sub(I(H), I(z[1])),
      far = sub(I(H), I(Math.max(0, z[0])));
    if (!(near[0] > 0)) return;
    const scale = div(I(H), near);
    const spread = div(mul(scale, sub(I(z[1]), I(Math.max(0, z[0])))), far);
    let fraction = I(1);
    for (const [k, j] of transverse.entries()) {
      const b = hit.box[j],
        width = sub(I(b[1]), I(b[0]));
      const projected = add(mul(scale, width), mul(spread, I(abs(sub(b, eye[j])))));
      fraction = mul(fraction, I(Math.min(1, div(projected, widths[k])[1])));
    }
    covered = add(covered, fraction);
    if (!(covered[1] < 1)) return;
  }
  const fraction = sub(I(1), covered)[0];
  if (!(fraction > 0)) return;
  // Any surviving fraction f has marginal density <= 1/(f width).
  // Sliding it against an edge shifts its mean by at most (1-f)w/2.
  // Bound the second moment by the full integral divided by f, capped
  // by the squared half width. This gives one squared-distance majorant
  // throughout the flight even when the surviving supports are disjoint.
  let variance = zero;
  for (const [k, j] of transverse.entries()) {
    const r = abs(sub(add(p[j], mul(span, v[j])), centre[j]));
    const w = widths[k],
      shift = mul(mul(I(r), w), sub(I(1), I(fraction)));
    const second = mul(mul(w, w), I(Math.min(0.25, div(I(1), mul(I(12), I(fraction)))[1])));
    variance = add(variance, add(shift, second));
  }
  return { centre, variance: I(variance[1]), fraction };
}

// Whole-boundary L1 norm of the fixed lamp supply equals its intensity
// times the angular integral of the first surface's reflectance. Enclose
// that scalar for every material superlevel set. Used only in error proofs.
import { integerRoot, exact, addQ, subQ, mulQ, divQ, absQ, dotQ } from '../../src/authored-scalar.js';
import { planarLampAngles } from './lamp-solid-angle.js';
import { supportForm } from '../../src/shape-support.js';
const zero = exact(0),
  one = exact(1),
  twoPi = exact('710/113'),
  fourPi = addQ(twoPi, twoPi);
const min = (a, b) => (subQ(a, b).n < 0n ? a : b),
  max = (a, b) => (subQ(a, b).n > 0n ? a : b);
const sum = (arr) => arr.reduce(addQ, zero);
const square = (x) => mulQ(x, x);
export function sqrtUpper(x) {
  if (!x.n) return zero;
  const unit = 1n << 64n,
    scaled = x.n * unit * unit;
  const a = (scaled + x.d - 1n) / x.d;
  const root = integerRoot(a);
  return exact({ n: root * root * x.d === scaled ? root : root + 1n, d: unit });
}
function extent(form, k) {
  if (!form.dual) return addQ(absQ(form.axisU[k]), absQ(form.axisV[k]));
  const coeff = form.dual.map((a) => a[k]);
  return addQ(dotQ(coeff.map(absQ), form.core), mulQ(form.radius, sqrtUpper(dotQ(coeff, coeff))));
}
export function coordinateBounds(form, eye = [zero, zero, zero]) {
  return form.center.map((x, k) => {
    const c = subQ(x, eye[k]),
      r = extent(form, k);
    return [subQ(c, r), addQ(c, r)];
  });
}
function enclosure(boxes) {
  return [0, 1, 2].map((k) =>
    boxes.reduce(([lo, hi], b) => [min(lo, b[k][0]), max(hi, b[k][1])], boxes[0][k]),
  );
}
function solidAngleUpper(b) {
  const nearest = b.map(([lo, hi]) => max(zero, max(lo, subQ(zero, hi))));
  const d2 = sum(nearest.map(square));
  if (!d2.n) return fourPi;
  let cap = twoPi,
    area = zero;
  for (let k = 0; k < 3; k++) {
    const h = nearest[k];
    if (!h.n) continue;
    const transverse = b.filter((_, j) => j !== k);
    const r2 = sum(transverse.map(([a, z]) => max(square(a), square(z))));
    // The box lies in a circular cone with this direction cosine.
    cap = min(cap, mulQ(twoPi, subQ(one, divQ(h, sqrtUpper(addQ(square(h), r2))))));
    // Only the front faces of a convex box contribute. Bound the
    // solid-angle Jacobian on each by 1 / squared nearest distance.
    area = addQ(
      area,
      divQ(
        transverse.reduce((z, [a, b]) => mulQ(z, subQ(b, a)), one),
        d2,
      ),
    );
  }
  return min(area, cap);
}
export function lampPowerCertificate(pose) {
  if (pose.lampRGB.every((x) => !x))
    return { lower: [zero, zero, zero], upper: [zero, zero, zero], planar: [] };
  const eye = pose.lightPosition.map(exact);
  const bodies = pose.shapes.map((s) => {
    const bounds = coordinateBounds(supportForm(s), eye);
    return { color: s.color, bounds, omega: solidAngleUpper(bounds) };
  });
  const union = (items) =>
    items.length
      ? min(solidAngleUpper(enclosure(items.map((v) => v.bounds))), sum(items.map((v) => v.omega)))
      : zero;
  const enclosing = pose.lampRGB.map((power, k) => {
    const levels = [...new Set(bodies.map((g) => g.color[k]).filter((v) => v > 0))].sort((a, b) => a - b);
    let previous = zero,
      mass = zero;
    for (const value of levels) {
      const group = bodies.filter((g) => g.color[k] >= value);
      let omega = union(group);
      for (let j = 0; j < 3; j++) {
        const positive = group.filter((g) => g.bounds[j][1].n > 0n),
          negative = group.filter((g) => g.bounds[j][0].n < 0n);
        omega = min(omega, addQ(min(twoPi, union(positive)), min(twoPi, union(negative))));
      }
      const level = exact(value);
      mass = addQ(mass, mulQ(subQ(level, previous), omega));
      previous = level;
    }
    return mulQ(mass, exact(power));
  });
  const planar = planarLampAngles(pose),
    solids = bodies.filter((_, i) => pose.shapes[i].axes);
  if (!planar) return { planar: null, lower: [zero, zero, zero], upper: enclosing, enclosing };
  // Replacing the first sheet hit by a native curved hit can add at most
  // that solid's own reflectance, or remove at most the excess sheet albedo.
  const upper = [],
    lower = [];
  for (const [k, power] of pose.lampRGB.entries()) {
    const rho = (a) => exact(pose.shapes[a.owner].color[k]);
    const dark = sum(planar.map((a) => mulQ(rho(a), a.lower)));
    const bright = sum(planar.map((a) => mulQ(rho(a), a.upper)));
    const maximum = planar.reduce((x, a) => max(x, rho(a)), zero);
    const added = sum(solids.map((s) => mulQ(exact(s.color[k]), s.omega)));
    const removed = sum(solids.map((s) => mulQ(max(zero, subQ(maximum, exact(s.color[k]))), s.omega)));
    lower.push(mulQ(exact(power), max(zero, subQ(dark, removed))));
    upper.push(min(enclosing[k], mulQ(exact(power), addQ(bright, added))));
  }
  return {
    planar,
    lower,
    upper,
    enclosing,
    native: bodies.flatMap((s, owner) => (pose.shapes[owner].axes ? [{ owner, omega: s.omega }] : [])),
  };
}
export function lampPowerUpper(pose) {
  return lampPowerCertificate(pose).upper;
}

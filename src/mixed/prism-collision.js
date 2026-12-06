// A cap launch with small transverse speed cannot escape through any
// lateral face. Until it travels the separation of non-neighbouring walls,
// every reflection belongs to a single dihedral wedge. Unfolding that wedge
// preserves volume and the axial component. Count possible images together.
import { crossQ, dotQ } from '../authored-scalar.js';
import { interval as I, add, mul, div, sqrt, beerEnclosure } from '../elementary-interval.js';
const one = I(1);
const sub = (x, y) => add(x, [-y[1], -y[0]]);
const dot = (a, b) => a.reduce((v, x, j) => add(v, mul(x, b[j])), I(0));
const delta = (a, b) => a.map((v, j) => sub(v, b[j]));
// Both normals lie in the transverse plane. A support gap in either
// direction also bounds transverse travel for tilted or split faces.
function clearance(a, b) {
  const origin = a.origin.map(I);
  return Math.min(...b.points.map((p) => dot(a.normal, delta(origin, p.map(I)))[0]));
}
// In the unfolded transverse plane a line sweeps less than pi about
// the apex. Each crossed sector after the first costs the wedge angle.
function doubleImages(a, b) {
  const q = dotQ(a.raw, b.raw);
  if (!q.n) return 1; // orthogonal reflections commute
  if (q.n > 0n) return 2;
  const c = dot(a.normal, b.normal)[0];
  if (c >= -0.5) return 4;
  if (c >= -0.707) return 6;
  if (c >= -0.866) return 10;
  return Infinity;
}
export function prismCollision(cap, faces, eta, sigma) {
  let depth;
  const sides = [];
  for (const [i, f] of faces.entries()) {
    if (f === cap) continue;
    if (!dotQ(cap.raw, f.raw).n) sides.push(i);
    else if (depth !== undefined || crossQ(cap.raw, f.raw).some((x) => x.n)) return;
    else depth = dot(cap.normal, delta(cap.origin.map(I), f.origin.map(I)))[0];
  }
  if (!(depth > 0) || sides.length < 3) return;
  let separation = Infinity,
    images = 1 + sides.length,
    local = 2;
  const neighbors = new Map(sides.map((i) => [i, new Set()]));
  for (const [k, i] of sides.entries())
    for (const j of sides.slice(0, k)) {
      const distance = Math.max(clearance(faces[i], faces[j]), clearance(faces[j], faces[i]));
      if (distance > 0) {
        separation = Math.min(separation, distance);
        continue;
      }
      if ([...neighbors.get(i)].some((h) => neighbors.get(j).has(h))) return;
      neighbors.get(i).add(j);
      neighbors.get(j).add(i);
      const extra = doubleImages(faces[i], faces[j]);
      if (!Number.isFinite(extra)) return;
      images += extra;
      local = Math.max(local, 3 + extra);
    }
  if (!Number.isFinite(separation)) return;
  const inverse = div(one, mul(eta, eta));
  const critical = sub(one, inverse)[0];
  return (mu) => {
    const speed2 = mul(sub(one, mul(I(mu), I(mu))), inverse);
    if (!(speed2[1] < critical)) return;
    const speed = sqrt([0, Math.max(0, speed2[1])])[1];
    const travel = speed ? div(I(separation), I(speed))[0] : Infinity;
    const length = Math.min(depth, travel);
    // At any collision, walls within half the separation form a clique.
    // Every other image requires at least this much transverse travel.
    const near = travel === Infinity ? Infinity : mul(I(0.5), I(travel))[0];
    return sigma.map((s) => {
      const extinction = (d) => beerEnclosure(Math.max(0, mul(s, I(d))[0]));
      const lost = Math.max(0, sub(one, extinction(length))[0]);
      const count = near >= length ? local : add(I(local), mul(I(images - local), extinction(near)))[1];
      return { lost, count };
    });
  };
}

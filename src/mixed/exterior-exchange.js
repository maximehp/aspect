// The exterior halfspace is vacuum. A clear hull between two distinct
// convex Lambertian bodies permits every outward face-to-face chord.
// Settle all alternating visits on each such pair. Different last faces
// give disjoint positive histories, including at a curved receiving rim.
import { interval as I, add, mul, div } from '../elementary-interval.js';
import { clearBoxFlight } from './convex-flight-clearance.js';
import { convexPupilFloor } from './projected-boundary-mass.js';
const axes = [0, 1, 2],
  blank = () => [0, 0, 0];
const product = (a, b) => (a && b ? Math.max(0, mul(I(a), I(b))[0]) : 0);
const sum = (a, b) => (a && b ? add(I(a), I(b))[0] : a || b);
const sub = (a, b) => add(a, [-b[1], -b[0]]);
export function apertureCorners(centre, [u, v]) {
  return [
    [-1, -1],
    [1, -1],
    [1, 1],
    [-1, 1],
  ].map(([a, b]) => centre.map((x, j) => add(x, add(mul(I(a), u[j]), mul(I(b), v[j])))));
}
function faces(body, retained) {
  const result = [];
  for (const axis of axes)
    for (const sign of [-1, 1]) {
      const f = body.measure.fullFlatFace(axis, sign);
      if (!f) continue;
      const points = apertureCorners(f.cell, f.tangents);
      const box = axes.map((j) => [
        Math.min(...points.map((p) => p[j][0])),
        Math.max(...points.map((p) => p[j][1])),
      ]);
      result.push({ points, box, normal: f.normal, pupil: convexPupilFloor(points, f.normal, retained) });
    }
  return result;
}
function facing(f, box) {
  return axes.reduce((s, j) => add(s, mul(f.normal[j], sub(box[j], f.points[0][j]))), I(0))[1] > 0;
}
// Incoming gain a from the other face, reverse gain b. Include the
// first donation and the first return of the local drive, then all cycles.
function returned(local, other, a, b) {
  const first = product(a, sum(other, product(b, local)));
  if (!first) return 0;
  const loss = sub(I(1), I(product(a, b)))[1];
  return loss > 0 ? div(I(first), I(loss))[0] : first;
}
export function exteriorExchange(bodies, obstacles, retained) {
  const domains = bodies.map((body) => faces(body, retained)),
    incoming = bodies.map(() => []),
    pairs = [];
  let openings = 0;
  for (let i = 0; i < bodies.length; i++)
    for (let j = 0; j < i; j++) {
      const a = bodies[i].box,
        b = bodies[j].box;
      if (
        !clearBoxFlight(
          a,
          b,
          obstacles.filter((o) => o !== a && o !== b),
        )
      )
        continue;
      openings++;
      const left = domains[i].filter((f) => facing(f, b)),
        right = domains[j].filter((f) => facing(f, a));
      for (const f of left) incoming[j].push(f);
      for (const g of right) incoming[i].push(g);
      for (const f of left)
        for (const g of right) {
          const toF = g.pupil.across(f.points, f.normal),
            toG = f.pupil.across(g.points, g.normal);
          if (toF || toG) pairs.push({ i, j, f, g, toF, toG });
        }
    }
  const work = {
    openings,
    pairs: pairs.length,
    mutual: pairs.filter((p) => p.toF && p.toG).length,
    faces: domains.reduce((s, a) => s + a.length, 0),
  };
  const active = new Set(incoming.flat());
  work.donors = active.size;
  if (retained) work.measures = retained.work;
  function illuminate(terms) {
    const values = new Map();
    for (const [i, group] of domains.entries())
      for (const f of group) {
        if (!active.has(f)) continue;
        const drive = terms[i].primary.floor(f.box, f.normal, f.points);
        const base = bodies[i].color.map((r) => product(r, drive));
        values.set(f, { base, total: base.slice() });
      }
    for (const { i, j, f, g, toF, toG } of pairs) {
      const F = values.get(f),
        G = values.get(g);
      for (const c of axes) {
        const a = product(bodies[i].color[c], toF),
          b = product(bodies[j].color[c], toG);
        F.total[c] = sum(F.total[c], returned(F.base[c], G.base[c], a, b));
        G.total[c] = sum(G.total[c], returned(G.base[c], F.base[c], b, a));
      }
    }
    return (f) => values.get(f).total;
  }
  function collect(i, cell, n, light, vertices) {
    const total = blank();
    for (const f of incoming[i]) {
      const L = light(f);
      if (!L.some(Boolean)) continue;
      const gain = vertices ? f.pupil.across(vertices, n) : f.pupil.at(cell, n);
      if (!gain) continue;
      for (const c of axes) total[c] = sum(total[c], product(L[c], gain));
    }
    return total.map((x, c) => product(x, bodies[i].color[c]));
  }
  return { work, illuminate, collect };
}

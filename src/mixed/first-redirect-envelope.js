// The undisturbed beam is the only exterior light allowed above M.
// At each angular reset a fraction p can still see that beam. Bound
// every other history, including returns to the same source opening, by M.
import { interval as I, add, mul, div, sqrt, beerEnclosure } from '../elementary-interval.js';

const axes = [0, 1, 2],
  one = I(1);
const sub = (a, b) => add(a, [-b[1], -b[0]]);
function mix(t, hi, lo) {
  return add(I(lo), mul(I(t), sub(I(hi), I(lo))))[1];
}
// A finite family of positive affine maps f(M)=a+bM. Their least
// common super-solution in [0,1] is bounded by the largest a/(1-b).
export function resetEnvelope(rows, T) {
  let M = 0;
  const maps = rows.map(({ p, rho }) => [mul(I(rho), I(p)), mul(I(rho), sub(one, I(p)))]);
  const [a, b] = maps[0],
    q = sub(one, I(T));
  maps.push([add(I(T), mul(q, a)), mul(q, b)]);
  for (const [x, y] of maps) {
    const den = sub(one, y);
    M = Math.max(M, den[0] > 0 ? div(x, den)[1] : 1);
  }
  M = Math.min(1, M);
  const reset = rows.map(({ p, rho }) => Math.min(rho, mul(I(rho), I(mix(p, 1, M)))[1]));
  return { M, air: reset[0], outside: Math.max(...reset) };
}
export function firstRedirectEnvelope(medium, gate, k, source, first, resets, collect) {
  // Only apply the direct-flight law to redirectors strictly across
  // the unique gate from the source. Otherwise retain the unit bound.
  const side = sub(source[k], gate.origin[k]);
  if (
    first.some(({ box }) => {
      const h = sub(box[k], gate.origin[k]);
      return !((side[0] > 0 && h[1] < 0) || (side[1] < 0 && h[0] > 0));
    })
  )
    return;
  // Used only under airLinePower's containment proof. Both ends
  // belong to the convex gas box. A successful last connector
  // cannot traverse another displacing solid.
  const sigma = axes.map((c) => add(I(medium.absorption[c]), I(medium.scattering[c])));
  const rows = first.map(({ id, gate: visible, box }) => {
    if (!visible) return { id, transmission: [0, 0, 0] };
    const d = sub(source[k], box[k]);
    if (d[0] <= 0 && d[1] >= 0) return { id, transmission: [1, 1, 1] };
    const t =
      d[0] > 0
        ? div(sub(gate.origin[k], box[k]), d)
        : div(sub(box[k], gate.origin[k]), sub(box[k], source[k]));
    const stop = box.map((v, j) => {
      const r = add(v, mul(t, sub(source[j], v)));
      return [Math.max(r[0], gate.box[j][0]), Math.min(r[1], gate.box[j][1])];
    });
    if (stop.some(([l, h]) => !(l <= h))) return { id, transmission: [1, 1, 1] };
    const distance = Math.max(
      0,
      sqrt(
        stop.reduce((s, p, j) => {
          const q = sub(p, box[j]),
            r = I(Math.max(0, q[0], -q[1]));
          return add(s, mul(r, r));
        }, I(0)),
      )[0],
    );
    return {
      id,
      distance,
      start: stop,
      end: box,
      transmission: sigma.map((s) => Math.min(1, beerEnclosure(Math.max(0, mul(s, I(distance))[0]))[1])),
    };
  });
  collect?.({ rows, resets, k, source });
  return axes.map((c) => {
    const laws = resets.map((r) => ({ rho: r.rho[c], p: r.p[c] }));
    const T = Math.min(1, Math.max(0, ...rows.map((r) => r.transmission[c])));
    const result = resetEnvelope(laws, T);
    const entries = rows.map((r) => ({
      id: r.id,
      distance: r.distance,
      T: r.transmission[c],
      value: Math.min(result.M, mix(Math.min(1, r.transmission[c]), 1, result.air)),
    }));
    return { ...result, entries };
  });
}
// Price a successful connector at absolute intensity before returning
// to excess above G. Passivity also gives the nonexpansive scaled bound.
export function depletedExcess(x, G, A, reflect, T) {
  if (!x) return 0;
  const incoming = mul(I(reflect), add(I(G), I(x)))[1];
  if (incoming <= G) return 0;
  return Math.min(x, Math.max(0, sub(I(mix(T, incoming, A)), I(G))[1]));
}

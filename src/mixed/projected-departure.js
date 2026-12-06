// Transport a region upper comparison through one more diffuse flight.
// The whole-domain maximum loses the spatial deficit of its projected
// pupils. Integrate that deficit once before choosing the next receiver.
import { interval as I, add, mul, div, sqrt, pi, angle } from '../elementary-interval.js';
import { rectanglePupil } from './sheet-pupil.js';
const axes = [0, 1, 2],
  one = I(1),
  zero = I(0),
  sub = (a, b) => add(a, [-b[1], -b[0]]);
const sq = (x) => mul(x, x),
  near = (x) => Math.max(0, x[0], -x[1]),
  far = (x) => Math.max(-x[0], x[1]);
const plus = (a, b) => (a && b ? add(I(a), I(b))[1] : a || b);
const times = (a, b) => (a && b ? mul(I(a), I(b))[1] : 0);
const distance = (p, q, end) => p.reduce((v, x, j) => add(v, sq(I(end(sub(x, q[j]))))), zero);
// The integral of H/D^3 over a planar rectangle is its solid angle.
function projectedMass(box, a, q) {
  const delta = sub(q.center[a], box[a]),
    H = [near(delta), far(delta)];
  const d = distance(q.center, box, near)[0];
  if (!(H[0] > 0 && d > 0)) return Infinity;
  const k2 = div(sq(I(q.radius)), I(d));
  const cosine = sqrt(I(Math.max(0, sub(one, k2)[0])));
  if (!(cosine[0] > 0)) return Infinity;
  const [j, l] = axes.filter((x) => x !== a);
  let omega = zero;
  for (const s of [0, 1])
    for (const t of [0, 1]) {
      const u = sub(I(box[j][s]), q.center[j]),
        v = sub(I(box[l][t]), q.center[l]);
      const length = sqrt(add(sq(H), add(sq([near(u), far(u)]), sq([near(v), far(v)]))));
      if (!(length[0] > 0)) return Infinity;
      const term = angle(div(mul(u, v), mul(H, length)));
      omega = s === t ? add(omega, term) : sub(omega, term);
    }
  // Use the actual normal height in the numerator. In the solid
  // angle, keep the full height interval for all four signed terms.
  const height = I(far(sub(q.center[a], box[a])));
  return div(mul(omega, mul(sq(I(q.radius)), add(height, I(q.radius)))), mul(H, cosine))[1];
}
export function projectedDeparture(aperture, domain, color, peak, rest, pencils) {
  const a = domain.axis,
    box = aperture.box;
  if (a === undefined || !aperture.inner || !peak) return;
  const mass = rest.map((x) => times(x, aperture.area));
  for (const q of pencils) {
    const integrated = projectedMass(box, a, q);
    const price =
      Number.isFinite(integrated) && integrated >= 0
        ? Math.min(integrated, times(q.projected, aperture.area))
        : times(q.projected, aperture.area);
    for (const c of axes) {
      const v = plus(times(aperture.area, q.base[c]), times(price, q.disk[c]));
      mass[c] = plus(mass[c], Math.min(times(q.cap[c], aperture.area), times(v, q.transmission[c])));
    }
  }
  const deficit = mass.map((x, c) =>
    Math.max(0, sub(mul(I(peak[c]), I(aperture.minimumArea)), I(times(color[c], x)))[0]),
  );
  return {
    peak: peak.slice(),
    deficit: deficit.slice(),
    onto(target, rho) {
      const b = target?.axis;
      if (b === undefined) return;
      const plane = box[a],
        sign = target.sign;
      return (cell, work) => {
        if (
          !axes.every(
            (j) =>
              cell[j]?.[0] >= target.box[j][0] && cell[j][1] <= target.box[j][1] && cell[j][0] <= cell[j][1],
          )
        )
          return;
        const h = mul(I(domain.sign), sub(cell[a], plane)),
          v = mul(I(sign), sub(box[b], cell[b]));
        if (h[1] <= 0 || v[1] <= 0) return [0, 0, 0];
        const pupil = rectanglePupil(box, a, b, sign, cell, h)[1];
        let low = zero;
        if (h[0] > 0 && v[0] > 0) {
          const D = distance(box, cell, far);
          low = div(mul(h, v), mul(pi, sq(D)));
        }
        const flat = peak.map((x, c) => times(rho[c], times(x, pupil)));
        if (work) Object.assign(work, { flat, pupil, minimum: low[0] });
        return peak.map((x, c) =>
          Math.min(flat[c], times(rho[c], Math.max(0, sub(I(times(x, pupil)), mul(low, I(deficit[c])))[1]))),
        );
      };
    },
  };
}

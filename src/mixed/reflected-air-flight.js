// Transfer the certified incident power of a finite mirror into the first
// air collision after reflection. The outgoing cone and physical clearance
// belong to the mirror; any accepting matte can collect the same measure.
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
import { exact, subQ } from '../authored-scalar.js';
import { sheetChart } from '../sheet-geometry.js';
import { possibleMatteScreen } from './illuminated-matte-air.js';

const axes = [0, 1, 2];
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const dot = (u, v) => axes.reduce((s, j) => add(s, mul(u[j], v[j])), I(0));
const relative = (p, o) => p.map((v, j) => sub(v, o[j]));
const extrema = (r) => [Math.min(...r.map((a) => a[0])), Math.max(...r.map((a) => a[1]))];

// Before a moving support can enter a slab it must close the gap along
// its normal. All slab inequalities have to hold at the same distance.
function beforeContact(a, slab, velocity) {
  if (a[1] < slab[0]) return velocity[1] <= 0 ? Infinity : div(sub(I(slab[0]), I(a[1])), I(velocity[1]))[0];
  if (a[0] > slab[1]) return velocity[0] >= 0 ? Infinity : div(sub(I(a[0]), I(slab[1])), I(-velocity[0]))[0];
  return 0;
}

export function reflectedAirFlight(
  face,
  side,
  sheet,
  normal,
  box,
  tips,
  obstacles,
  index,
  medium,
  sigma,
  rectangles,
) {
  if (!face.directions || !face.power.some(Boolean) || !medium.scattering.some(Boolean)) return;
  const origin = sheet.center.map(I),
    directions = face.directions;
  const inward = normal.map((v) => mul(I(side), v));
  const sideOf = (p) => dot(relative(p, origin), inward);
  const screens = obstacles.filter(
    (o) =>
      o.receiver !== index &&
      (o.vertices ? Math.max(...o.vertices.map((v) => sideOf(v)[1])) : sideOf(o)[1]) >= 0,
  );
  let length = Infinity;
  for (const j of axes) {
    const lo = sub(I(medium.center[j]), I(medium.half[j]))[1];
    const hi = add(I(medium.center[j]), I(medium.half[j]))[0];
    if (directions[j][0] < 0)
      length = Math.min(length, div(sub(I(box[j][0]), I(lo)), I(-directions[j][0]))[0]);
    if (directions[j][1] > 0)
      length = Math.min(length, div(sub(I(hi), I(box[j][1])), I(directions[j][1]))[0]);
  }
  for (const o of screens) {
    let free = Math.max(...axes.map((j) => beforeContact(box[j], o[j], directions[j])));
    if (o.local && free < length) {
      const { origin, rows, limits } = o.local;
      for (const [j, row] of rows.entries()) {
        const span = extrema(tips.map((v) => dot(relative(v, origin), row)));
        free = Math.max(free, beforeContact(span, limits[j], dot(row, directions)));
      }
    }
    length = Math.min(length, free);
  }
  if (!(length > 0 && Number.isFinite(length))) return;
  const support = box.map((v, j) => add(v, mul([0, length], directions[j])));
  const power = face.power.map((p, c) => {
    if (!p || !medium.scattering[c]) return 0;
    const collision = sub(I(1), beerEnclosure(Math.max(0, mul(I(length), sigma[c])[0])));
    return Math.max(0, mul(I(p), mul(div(I(medium.scattering[c]), sigma[c]), collision))[0]);
  });
  const fourPi2 = mul(I(4), mul(pi, pi));
  return {
    length,
    power,
    directions,
    support,
    collect(d) {
      const uv = axes.filter((j) => j !== d.axis);
      const height = Math.max(0, mul(I(d.sign), sub(support[d.axis], I(d.qbox[d.axis][0])))[0]);
      if (!height) return;
      const masks = screens.flatMap((o) => {
        if (o.receiver === d.receiver) return [];
        if (o.receiver !== undefined) {
          const plane = sheetChart(rectangles[o.receiver]);
          // The box used by the shadow operation encloses rounded chart
          // vertices. On a shared room boundary use the authored plane.
          const exterior = axes.some((j) => {
            if (plane.axisU[j].n || plane.axisV[j].n) return false;
            return [-1, 1].some((sign) => {
              const k = sign > 0 ? 0 : 1,
                e = BigInt(sign);
              return (
                e * subQ(exact(support[j][k]), plane.center[j]).n > 0n &&
                e * subQ(d.qbox[j][k], plane.center[j]).n >= 0n
              );
            });
          });
          if (exterior) return [];
        }
        const b = possibleMatteScreen(support, o, d, uv);
        return b ? [b] : [];
      });
      const mass = power.map((v, c) =>
        Math.max(0, div(mul(mul(I(v), I(d.color[c])), I(height)), fourPi2)[0]),
      );
      return {
        masks: masks.length,
        lower(cell) {
          if (
            sideOf(cell)[0] <= 0 ||
            masks.some((b) => uv.every((j, k) => cell[j][0] <= b[k][1] && cell[j][1] >= b[k][0]))
          )
            return [0, 0, 0];
          const r2 = support.reduce((a, r, j) => {
            const v = sub(r, cell[j]),
              m = I(Math.max(-v[0], v[1]));
            return add(a, mul(m, m));
          }, I(0));
          const r = sqrt(r2);
          return mass.map((m, c) =>
            m
              ? Math.max(0, div(mul(I(m), beerEnclosure(Math.max(0, mul(r, sigma[c])[1]))), mul(r2, r))[0])
              : 0,
          );
        },
      };
    },
  };
}

// An affine radiance operation on all oriented flights between two continuous
// domains. A pair of physical points defines the line, including at a jump in
// the terminal field. The terminal can supply either RGB or an RGB enclosure.
import { interval as I, add, mul, sqrt, beerEnclosure } from '../elementary-interval.js';
import { clearBoxFlight } from './convex-flight-clearance.js';

const dims = [0, 1, 2];
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const corners = (v) => Array.from({ length: 8 }, (_, i) => v.map((r, j) => r[(i >> j) & 1]));
const rgb = (v) => v?.length === 3 && v.every((x) => Number.isFinite(x) && x >= 0);
const inside = (p, box) => p?.length === 3 && p.every((v, j) => v >= box[j][0] && v <= box[j][1]);
const accumulate = (s, v, edge) => (v ? Math.max(0, add(I(s), I(v))[edge]) : s);
export function airFlightTransfer(a, b, air, insideRoom, obstacles, sources, mirrors, boundary, bind) {
  const valid = (box) =>
    box?.length === 3 &&
    box.every((r, j) => {
      if (r?.length !== 2 || !r.every(Number.isFinite) || r[1] < r[0]) return false;
      const off = sub(r, I(air.center[j]));
      return Math.max(-off[0], off[1]) < air.half[j];
    });
  if (!valid(a) || !valid(b) || !obstacles) return;
  const points = [...corners(a), ...corners(b)];
  if (!points.every(insideRoom) || !clearBoxFlight(a, b, obstacles)) return;
  const length = sqrt(
    a.reduce((s, r, j) => {
      const d = sub(r, b[j]),
        abs = [Math.max(0, d[0], -d[1]), Math.max(-d[0], d[1])];
      return add(s, mul(abs, abs));
    }, I(0)),
  );
  if (!(length[0] > 0)) return;
  const supply = sources.map((source, j) => {
    const r = source.sourceOver(points);
    const extra = mirrors.length ? [mirrors[j].hull(points), boundary[j].hull(points)] : [];
    if (extra.some((x) => !x)) return;
    return [0, 1].map((edge) =>
      dims.map((i) => {
        const first = edge ? r.direct[i] : r.directLower[i],
          later = edge ? r.later[i] : r.laterLower[i];
        return extra.reduce((s, v) => accumulate(s, v[edge][i], edge), accumulate(first, later, edge));
      }),
    );
  });
  if (supply.some((v) => !v)) return;
  const transmission = dims.map((i) => {
    if (!air.absorption[i] && !air.scattering[i]) return I(1);
    const optical = mul(length, add(I(air.absorption[i]), I(air.scattering[i])));
    return [beerEnclosure(optical[1])[0], beerEnclosure(Math.max(0, optical[0]))[1]];
  });
  const start = a.map((r) => r.slice()),
    end = b.map((r) => r.slice());
  return bind((powers, mix) => {
    const source = [0, 1].map((edge) =>
      mix(
        supply.map((s) => s[edge]),
        powers,
        edge,
      ),
    );
    return {
      source: source.map((r) => r.slice()),
      transmission: transmission.map((r) => r.slice()),
      apply(incoming) {
        if (typeof incoming !== 'function')
          throw TypeError('Expected a directional terminal radiance function');
        return (from, to) => {
          if (!inside(from, start) || !inside(to, end)) return;
          const value = incoming(to, from);
          const bounds = rgb(value) ? [value, value] : value;
          if (bounds?.length !== 2 || !bounds.every(rgb) || !bounds[0].every((v, i) => v <= bounds[1][i]))
            return;
          // T is shared by the terminal and scattering terms. At either
          // endpoint of the source interval, the extrema are at one Beer endpoint.
          return [0, 1].map((edge) =>
            dims.map((i) => {
              const s = source[edge][i],
                v = bounds[edge][i];
              if (s === v) return s;
              const t = transmission[i][v > s ? edge : 1 - edge];
              if (t === 0) return s;
              if (t === 1) return v;
              return Math.max(0, add(mul(I(t), I(v)), mul(sub(I(1), I(t)), I(s)))[edge]);
            }),
          );
        };
      },
    };
  });
}

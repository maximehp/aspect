import { excludesPlateReturn } from './pane-room-return.js';
import { interval as I, add, mul } from '../elementary-interval.js';
import { flightEdges } from './flight-admission.js';

// If no earlier reflecting plane can feed an ordered pair, the remaining
// incoming field consists only of physical sources, bodies, matte and air.
// Straight plate transmission keeps the same neighbour.
export function closedPlanePorts(planes) {
  return planes.map((a, i) => {
    const ports = new Map();
    planes.forEach((b, j) => {
      if (i === j || !a.g.chart || !b.g.chart || !excludesPlateReturn(a.g.chart, b.g.chart)) return;
      const height = (box) =>
        b.g.unit.reduce((s, v, k) => {
          const x = b.g.origin[k];
          return add(s, mul(v, add(box[k], [-x[1], -x[0]])));
        }, I(0));
      const h = height(a.g.box);
      const outside = flightEdges(b.g).filter((edge) => edge(a.g.box)[1] < 0);
      const admits = (box) => {
        const k = height(box);
        if ((h[0] > 0 && k[1] < 0) || (h[1] < 0 && k[0] > 0)) return false;
        return !outside.some((edge) => edge(box)[1] < 0);
      };
      if (planes.some((p, k) => k !== i && k !== j && admits(p.g.box))) return;
      ports.set(j, admits);
    });
    return ports;
  });
}

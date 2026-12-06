// Outside the near-source interval a point-lamp cosine law varies on the
// scale of its distance to the source projection. Double the cell extent
// with that distance. These are coupled receiving functions on live sheets.
import { dot, sub } from '../../../src/cpu-geometry.js';

export function sourceTailCharts(world, source) {
  return (chart) => {
    if (chart.dead || chart.axes || chart.uvQuad || chart.polarSheet || !chart.bounds) return [chart];
    const face = world.faces[chart.owner],
      delta = sub(source, face.center);
    const height = dot(delta, face.normal) * chart.sign;
    if (height <= 0) return [chart];
    const cuts = [face.dualU, face.dualV].map((dual, k) => {
      const [lo, hi] = chart.bounds.slice(2 * k, 2 * k + 2),
        foot = dot(delta, dual);
      const unit = height * Math.hypot(...dual),
        far = Math.max(Math.abs(foot - lo), Math.abs(foot - hi));
      const edges = [lo, hi];
      if (unit === 0) return edges;
      for (let d = 4 * unit; d < far; d *= 2) {
        for (const x of [foot - d, foot + d])
          if (x > lo + 0.02 * (hi - lo) && x < hi - 0.02 * (hi - lo)) edges.push(x);
      }
      return [...new Set(edges)].sort((a, b) => a - b);
    });
    if (cuts.every((e) => e.length === 2)) return [chart];
    const [u, v] = cuts;
    return u.slice(1).flatMap((r, i) => v.slice(1).map((t, j) => ({ ...chart, bounds: [u[i], r, v[j], t] })));
  };
}

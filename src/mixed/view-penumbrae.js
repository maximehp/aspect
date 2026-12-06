// Pull a material chart's separating line back through a plane projection.
// Its numerator is linear in the view and its denominator has fixed sign in
// a visible region. Store the original material expression and arithmetic.
export function viewLightExpressions(shape, view, poly, zones, paths, stats) {
  const dot = (a, b) => a.reduce((s, x, k) => s + x * b[k], 0);
  const h = dot(
    shape.n,
    shape.c.map((v, k) => v - view.eye[k]),
  );
  const points = poly.map(([x, y]) => {
    const d = view.f.map((v, k) => v + x * view.r[k] + y * view.v[k]);
    const t = h / dot(shape.n, d);
    return d.map((v, k) => view.eye[k] + v * t);
  });
  const guard = 0.00004 * Math.max(1, ...points.flat().map(Math.abs));
  if (!Number.isFinite(guard) || !h) return null;
  let best = null;
  const nodes = Array.from({ length: paths }, (_, path) => {
    const header = 4 * (shape.i * paths + path);
    let node = zones[header];
    if (node < 0) return -1;
    const a = zones[header + 1] % 4,
      b = zones[header + 2],
      box = 4 * zones[header + 3];
    if (
      points.some(
        (p) =>
          p[a] < zones[box] + guard ||
          p[a] > zones[box + 1] - guard ||
          p[b] < zones[box + 2] + guard ||
          p[b] > zones[box + 3] - guard,
      )
    )
      return -1;
    while (zones[4 * node + 3] >= 0) {
      stats.materialZoneTests++;
      const i = 4 * node,
        l = zones.subarray(i, i + 3);
      const values = points.map((p) => l[0] * p[a] + l[1] * p[b] + l[2]);
      const lo = Math.min(...values),
        hi = Math.max(...values);
      if (lo > guard * 0.5) {
        node = zones[i + 3];
        continue;
      }
      if (hi < -guard * 0.5) {
        node = zones[i + 4];
        continue;
      }
      for (const gap of [guard, -guard]) {
        const score = Math.min(hi - gap, gap - lo);
        if (score < guard * 0.01 || (best && best.score >= score)) continue;
        const k = (l[0] * view.eye[a] + l[1] * view.eye[b] + l[2] - gap) / h;
        const line = [view.r, view.v, view.f].map((v) => l[0] * v[a] + l[1] * v[b] + k * dot(v, shape.n));
        const n = Math.hypot(line[0], line[1]);
        if (n > 1e-14) best = { score, line: line.map((x) => Math.fround(x / n)) };
      }
      return -1;
    }
    return zones[4 * node] >= 0 ? node : -1;
  });
  return { nodes, best };
}

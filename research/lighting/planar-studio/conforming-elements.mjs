// Let the long sides of a narrow element follow the subdivisions already
// present on neighbouring materials of the same sheet. Otherwise one quadratic
// trace can inadvertently span the full extension of a small contact.
export function conformingElements(w, packet) {
  let charts = packet.charts;
  for (;;) {
    const edges = new Map();
    const key = (c, k, side) => [c.owner, c.sign, k, Math.round(c.bounds[2 * k + side] * 1e11)].join(',');
    for (const c of charts) {
      if (c.axes || c.dead || c.uvQuad) continue;
      for (let k = 0; k < 2; k++)
        for (let s = 0; s < 2; s++) {
          const id = key(c, k, s),
            rows = edges.get(id) ?? [];
          rows.push([s, ...c.bounds.slice(2 - 2 * k, 4 - 2 * k)]);
          edges.set(id, rows);
        }
    }
    let splits = 0;
    charts = charts.flatMap((c) => {
      if (c.axes || c.dead || c.uvQuad) return [c];
      const f = w.faces[c.owner],
        b = c.bounds;
      const size = [f.axisU, f.axisV].map((v, k) => Math.hypot(...v) * (b[2 * k + 1] - b[2 * k]));
      const long = Number(size[1] > size[0]),
        short = 1 - long;
      if (size[long] < 2 * size[short]) return [c];
      const lo = b[2 * long],
        hi = b[2 * long + 1],
        middle = (lo + hi) / 2;
      let cut = null;
      for (let side = 0; side < 2; side++)
        for (const [s, a, z] of edges.get(key(c, short, side))) {
          if (s === side || a >= hi || z <= lo) continue;
          for (const x of [a, z])
            if (
              x > lo + 1e-10 &&
              x < hi - 1e-10 &&
              (cut === null || Math.abs(x - middle) < Math.abs(cut - middle))
            )
              cut = x;
        }
      if (cut === null) return [c];
      const lower = b.slice(),
        upper = b.slice();
      lower[2 * long + 1] = upper[2 * long] = cut;
      splits++;
      return [
        { ...c, bounds: lower },
        { ...c, bounds: upper },
      ];
    });
    if (!splits) return { ...packet, charts };
  }
}

// A finite panel between a lit carrier and a receiver. In projective floor
// coordinates, incidence on each panel edge is multi-affine in the lamp,
// gate, receiver and translation parameters. Its extrema lie at corners.

export function projectedReturnEdge(config, panel, I) {
  if (!panel.sides || panel.le || !['diffuse', 'glossy'].includes(panel.m.kind)) return;
  const { add, diff, minus, point, linear, product, scalar } = I;
  const { lamp, gate, floor, f, half, gateCenter, axis, travel, receiverBox } = config;
  const ranges = [...receiverBox, travel],
    dims = [0, 1, 2, 3].filter((k) => ranges[k][0] < ranges[k][1]);
  const count = 1 << dims.length,
    channels = panel.sides.length + 1;
  const grid = Array.from({ length: channels }, () => []);
  const height = (p, n, origin) => linear(minus(p, point(origin)), n);
  const hr = height(receiverBox, panel.n, panel.center);
  const sign = hr[1] < 0 ? 1 : hr[0] > 0 ? -1 : 0;
  if (!sign) return;
  function gateCorner(j) {
    return gateCenter.map((c, k) =>
      add(
        add([c, c], scalar([half[0], half[0]], (j & 4 ? 1 : -1) * gate.u[k])),
        scalar([half[1], half[1]], (j & 8 ? 1 : -1) * gate.v[k]),
      ),
    );
  }
  function lampCorner(j, t) {
    const v = lamp.vertices[[0, 1, 3, 2][j & 3]];
    return point(v).map((p, k) => add(p, scalar([t, t], axis[k])));
  }
  for (let v = 0; v < count; v++) {
    const args = ranges.map(([l]) => l);
    dims.forEach((k, b) => {
      args[k] = ranges[k][(v >> b) & 1];
    });
    const r = point(args.slice(0, 3)),
      H = scalar(height(r, panel.n, panel.center), sign);
    for (let j = 0; j < 16; j++) {
      const x = gateCorner(j),
        q = lampCorner(j, args[3]),
        d = minus(x, q);
      const D = scalar(linear(d, f), -1),
        B = height(x, f, floor.center);
      if (D[0] <= 0 || B[0] <= 0) return;
      const plane = (n, o) => add(product(D, height(x, n, o)), product(B, linear(d, n)));
      const h = scalar(plane(panel.n, panel.center), sign);
      grid[0].push(h);
      for (let k = 0; k < panel.sides.length; k++) {
        const n = panel.sides[k],
          o = panel.vertices[k];
        grid[k + 1].push(diff(product(h, height(r, n, o)), product(H, plane(n, o))));
      }
    }
  }
  const stats = { constraints: channels, corners: count * 16, bytes: 0 };
  if (grid.some((values) => values.every(([, hi]) => hi < 0))) return { clear: true, stats };
  if (grid.every((values) => values.every(([lo]) => lo > 0))) return { dark: true, stats };

  // On F>=0 an inequality G is redundant if G-mF>=0 for one m>=0.
  // The same scalar must satisfy every vertex of the entire physical box.
  function implied(F, G) {
    if (F === G || G.every(([lo]) => lo > 0)) return true;
    let low = 0,
      high = Infinity;
    for (let j = 0; j < F.length; j++) {
      const a = F[j][1],
        b = G[j][0];
      if (a < 0) low = Math.max(low, b / a);
      else if (a > 0) high = Math.min(high, b / a);
      else if (b <= 0) return false;
    }
    if (low > high || high < 0) return false;
    const m = Number.isFinite(high) ? (low + high) * 0.5 : low + 1;
    return G.every((g, j) => diff(g, scalar(F[j], m))[0] > 0);
  }
  const active = grid.findIndex((F) => grid.every((G) => implied(F, G)));
  if (active < 0) return { stats };
  // Store the multilinear (Walsh) coefficients in source and gate
  // coordinates for every receiver/translation corner. Interpolating
  // these quantities is exact for the projective incidence polynomial.
  const F = grid[active],
    coeff = new Float64Array(count * 16),
    upper = new Float64Array(16);
  let rounding = 0;
  for (let i = 0; i < count; i++) {
    for (let m = 0; m < 16; m++) {
      let a = [0, 0];
      for (let j = 0; j < 16; j++) {
        let sign = 1;
        for (let k = 0; k < 4; k++) if (m & (1 << k) && !(j & (1 << k))) sign = -sign;
        a = add(a, scalar(F[16 * i + j], sign / 16));
      }
      coeff[16 * i + m] = (a[0] + a[1]) * 0.5;
      upper[m] = Math.max(upper[m], ...a.map(Math.abs));
      rounding = Math.max(rounding, a[1] - a[0]);
    }
  }
  const guards = 32 * rounding + 1e-12 * (1 + upper.reduce((s, v) => s + v, 0));
  const linearTerms = [1, 2, 4, 8].sort((a, b) => upper[b] - upper[a]);
  const lowerSlope = (m) => {
    const a = Array.from({ length: count }, (_, j) => coeff[16 * j + m]);
    return Math.max(0, Math.min(...a), -Math.max(...a)) - guards;
  };
  // For the retained affine part, the volume on one side of a hyperplane
  // in a unit box is the inclusion-exclusion sum of translated simplices.
  // Select the number of slopes by its uniform truncation and roundoff cost.
  let main,
    areaError = Infinity;
  const factorial = [1, 1, 2, 6, 24];
  for (let n = 1; n <= 4; n++) {
    const keep = linearTerms.slice(0, n),
      slopes = keep.map(lowerSlope);
    if (slopes.some((v) => v <= 0)) continue;
    const omitted = upper.reduce((s, v, i) => s + (i !== 0 && !keep.includes(i) ? v : 0), guards);
    const width = keep.reduce((s, i) => s + upper[i], 0);
    const condition = (2 ** n * (2 * width) ** n) / (factorial[n] * slopes.reduce((p, v) => p * 2 * v, 1));
    const error = omitted / (2 * Math.max(...slopes)) + 1024 * Number.EPSILON * (1 + condition);
    if (error < areaError) {
      main = keep;
      areaError = error;
    }
  }
  if (!main) return { stats };
  areaError = Math.min(1, areaError);
  Object.assign(stats, { active, main, areaError, bytes: coeff.byteLength });
  function read(t, r) {
    const args = [...r, t],
      v = new Float64Array(16);
    const unit = dims.map((k) => (args[k] - ranges[k][0]) / (ranges[k][1] - ranges[k][0]));
    for (let j = 0; j < count; j++) {
      let w = 1;
      for (let b = 0; b < unit.length; b++) w *= j & (1 << b) ? unit[b] : 1 - unit[b];
      for (let k = 0; k < 16; k++) v[k] += w * coeff[16 * j + k];
    }
    // Reconstruct all 16 extrema in four butterfly stages. Near a change
    // of support a strict bound is required before emitting an exact zero.
    const ends = v.slice();
    for (let bit = 1; bit < 16; bit *= 2)
      for (let k = 0; k < 16; k++)
        if (!(k & bit)) {
          const a = ends[k],
            b = ends[k + bit];
          ends[k] = a - b;
          ends[k + bit] = a + b;
        }
    const lo = Math.min(...ends),
      hi = Math.max(...ends);
    if (lo > guards) return 0;
    if (hi < -guards) return 1;
    if (lo >= -guards) return;
    const widths = main.map((k) => 2 * Math.abs(v[k])),
      n = widths.length;
    const half = widths.reduce((a, b) => a + b, 0) * 0.5;
    const limit = half - Math.abs(v[0]);
    let small = 0;
    if (limit > 0) {
      for (let mask = 0; mask < 1 << n; mask++) {
        let offset = 0,
          sign = 1;
        for (let j = 0; j < n; j++)
          if (mask & (1 << j)) {
            offset += widths[j];
            sign = -sign;
          }
        if (limit > offset) small += sign * (limit - offset) ** n;
      }
      small /= factorial[n] * widths.reduce((a, b) => a * b, 1);
    }
    const area = v[0] > 0 ? small : 1 - small;
    // A corner with negative incidence contains an open subbox. Its
    // probability follows from multilinear convex weights, even when
    // the affine approximation alone would round down to black.
    const span = hi - lo + 2 * guards;
    const lit = Math.min(1, (-lo - guards) / (4 * span)) ** 4;
    const blocked = Math.max(0, Math.min(1, (hi - guards) / (4 * span))) ** 4;
    return Math.max(lit, Math.min(1 - blocked, area));
  }
  return { stats, read, areaError };
}

// Each coefficient multiplies the exact mean of its continuous polynomial on
// the overlap of two rectangles. Clipping at the physical rim preserves constants.
import { dot, sub } from '../../../../src/cpu-geometry.js';
import { contactSegments } from '../contact-charts.mjs';
function crosses([a, b]) {
  let lo = 0,
    hi = 1;
  for (let k = 0; k < 2; k++) {
    const d = b[k] - a[k];
    if (!d) {
      if (Math.abs(a[k]) > 1) return false;
      continue;
    }
    const u = (-1 - a[k]) / d,
      v = (1 - a[k]) / d;
    lo = Math.max(lo, Math.min(u, v));
    hi = Math.min(hi, Math.max(u, v));
  }
  return hi >= lo;
}
export function eligibleSides(w, packet) {
  const result = [],
    lines = contactSegments(w);
  for (const [i, f] of w.faces.entries()) {
    if (lines[i].some(crosses)) continue;
    // A coincident optical layer may change ownership inside the sheet.
    if (
      w.faces.some(
        (g, j) =>
          j !== i &&
          Math.abs(dot(f.normal, g.normal)) > 1 - 1e-10 &&
          Math.abs(dot(f.normal, sub(g.center, f.center))) < 1e-9 &&
          [f.dualU, f.dualV].every(
            (t) =>
              Math.abs(dot(t, sub(g.center, f.center))) <
              1 + Math.abs(dot(t, g.axisU)) + Math.abs(dot(t, g.axisV)) - 1e-9,
          ),
      )
    )
      continue;
    const dual = [f.dualU, f.dualV],
      extent = (s, n) => s.axes.reduce((z, a, k) => z + s.halfSize[k] * Math.abs(dot(a, n)), 0);
    if (
      w.shapes.slice(w.faces.length).some((s) => {
        const d = sub(s.center, f.center);
        return (
          Math.abs(dot(d, f.normal)) <= extent(s, f.normal) + 1e-8 &&
          dual.every((t) => Math.abs(dot(t, d)) <= 1 + extent(s, t))
        );
      })
    )
      continue;
    for (const sign of [1, -1]) {
      const cs = packet.charts.filter((c) => c.owner === i && c.sign === sign);
      if (!cs.length || cs.some((c) => c.dead || c.uvQuad) || packet.dark[i][Number(sign < 0)].length)
        continue;
      let gap = Infinity;
      for (const [j, g] of w.faces.entries()) {
        if (i === j || Math.abs(dot(g.normal, f.normal)) < 1 - 1e-10) continue;
        const d = sub(g.center, f.center),
          h = sign * dot(d, f.normal),
          width = Math.min(...[f.axisU, f.axisV, g.axisU, g.axisV].map((x) => Math.hypot(...x)));
        if (
          h <= 1e-7 ||
          h > 0.12 * width ||
          dual.some(
            (t) => Math.abs(dot(t, d)) > 1 + Math.abs(dot(t, g.axisU)) + Math.abs(dot(t, g.axisV)),
          )
        )
          continue;
        gap = Math.min(gap, h);
      }
      if (Number.isFinite(gap))
        result.push({ owner: i, sign, gap, half: dual.map((a) => (gap * Math.hypot(...a)) / 8) });
    }
  }
  return result;
}
const cheb = [[1], [0, 1]],
  choose = (a, b) => {
    let z = 1;
    for (let k = 1; k <= b; k++) z = (z * (a - k + 1)) / k;
    return z;
  };
function means(p, m, a, constant = 1, linear = 0) {
  while (cheb.length <= p) {
    const q = cheb.at(-1),
      prev = cheb.at(-2),
      row = [0, ...q.map((x) => 2 * x)];
    for (let k = 0; k < prev.length; k++) row[k] -= prev[k];
    cheb.push(row);
  }
  const powers = [constant];
  for (let k = 1; k <= p; k++) {
    let z = m ** k;
    for (let j = 2; j <= k; j += 2) z += (choose(k, j) * m ** (k - j) * a ** j) / (j + 1);
    let odd = 0;
    if (linear) for (let j = 1; j <= k; j += 2) odd += (choose(k, j) * m ** (k - j) * a ** j) / (j + 2);
    powers.push(constant * z + linear * odd);
  }
  return cheb.slice(0, p + 1).map((row) => row.reduce((s, x, j) => s + x * powers[j], 0));
}
export function bindMeans(packet) {
  const maps = new Map(),
    G = 16,
    cell = (x) => Math.max(0, Math.min(G - 1, Math.floor(((x + 1) * G) / 2)));
  for (const d of packet.boxMeans ?? []) {
    const bins = Array.from({ length: G * G }, () => []);
    maps.set(2 * d.owner + Number(d.sign < 0), { bins, ...d });
    for (const c of packet.charts)
      if (c.owner === d.owner && c.sign === d.sign) {
        const [a, b, e, f] = c.bounds,
          [x, y] = d.half;
        for (let i = cell(a - x); i <= cell(b + x); i++)
          for (let j = cell(e - y); j <= cell(f + y); j++) bins[i * G + j].push(c);
      }
  }
  return function stencil(c, u, v) {
    const desc = maps.get(2 * c.owner + Number(c.sign < 0));
    if (!desc || c.axes) return null;
    const [l, r, b, t] = c.bounds,
      x = (l + r + u * (r - l)) / 2,
      y = (t + b + v * (t - b)) / 2,
      [a, h] = desc.half,
      out = [];
    const depth = desc.edgeMass
      ? Math.max(0, Math.min((1 - Math.abs(x)) / (8 * a), (1 - Math.abs(y)) / (8 * h)))
      : 0;
    const relative = desc.edgeMass
      ? Math.max(1 / 16, (1 - depth / Math.hypot(1, depth)) ** desc.edgeMass)
      : 1;
    const xl = Math.max(-1, x - relative * a),
      xr = Math.min(1, x + relative * a),
      yb = Math.max(-1, y - relative * h),
      yt = Math.min(1, y + relative * h),
      area = (xr - xl) * (yt - yb);
    const slope = (q, lo, hi) => (desc.linearRim ? (12 * (q - (lo + hi) / 2)) / (hi - lo) ** 2 : 0);
    const sx = slope(x, xl, xr),
      sy = slope(y, yb, yt);
    for (const g of desc.bins[cell(x) * G + cell(y)]) {
      const [L, R, B, T] = g.bounds,
        lo = Math.max(L, xl),
        hi = Math.min(R, xr),
        bot = Math.max(B, yb),
        top = Math.min(T, yt);
      if (lo >= hi || bot >= top) continue;
      out.push([
        g,
        means(
          g.degree,
          (lo + hi - L - R) / (R - L),
          (hi - lo) / (R - L),
          1 + (sx * (lo + hi - xl - xr)) / 2,
          (sx * (hi - lo)) / 2,
        ),
        means(
          g.degree,
          (bot + top - B - T) / (T - B),
          (top - bot) / (T - B),
          1 + (sy * (bot + top - yb - yt)) / 2,
          (sy * (top - bot)) / 2,
        ),
        ((hi - lo) * (top - bot)) / area,
      ]);
    }
    return out;
  };
}

// For a uniform rectangular lamp, the projected tangent coordinate is the
// sum of two uniforms. Between its four corner intercepts the exposed area
// fraction is quadratic. Integrate twice, locally in physical metres.
function leftFraction(edge, shift, x, mid, w) {
  const lo = edge.min + shift,
    hi = edge.max + shift,
    B = edge.B,
    S = edge.S;
  if (mid <= lo) return [1, 0, 0];
  if (mid >= hi) return [0, 0, 0];
  if (mid < lo + S)
    return [1 - (((x - lo) / B) * ((x - lo) / S)) / 2, -((x - lo) / B) * (w / S), -0.5 * (w / B) * (w / S)];
  if (mid > hi - S)
    return [(((hi - x) / B) * ((hi - x) / S)) / 2, -((hi - x) / B) * (w / S), 0.5 * (w / B) * (w / S)];
  return [(hi - x - S / 2) / B, -w / B, 0];
}
export function shutterWidthPrimitive(limbs, depth, j) {
  const [L, R] = depth,
    span = R - L;
  const shifts = limbs.map((e, i) => (j === i ? -1 : 1) * e.error);
  const ends = [L, R];
  for (const [i, e] of limbs.entries()) {
    const lo = e.min + shifts[i];
    for (const x of [lo, lo + e.S, lo + e.B, e.max + shifts[i]]) if (x > L && x < R) ends.push(x);
  }
  const knots = [...new Set(ends)].sort((a, b) => a - b),
    cells = [];
  let full = 0;
  for (let k = 1; k < knots.length; k++) {
    const l = knots[k - 1],
      h = knots[k],
      w = h - l,
      m = l + w / 2;
    const a = leftFraction(limbs[0], shifts[0], l, m, w),
      b = leftFraction(limbs[1], shifts[1], l, m, w);
    const f = a[0] + (1 - b[0]),
      g = (a[1] - b[1]) / 2,
      v = (a[2] - b[2]) / 3;
    const mass = Math.max(0, w * (f + g + v));
    cells.push({ l, h, f, g, v, mass, before: full });
    full += mass;
  }
  let after = 0;
  for (let i = cells.length - 1; i >= 0; i--) {
    cells[i].after = after;
    after += cells[i].mass;
  }
  function locate(x) {
    let lo = 0,
      hi = cells.length - 1;
    while (lo < hi) {
      const m = (lo + hi) >> 1;
      if (x < cells[m].h) hi = m;
      else lo = m + 1;
    }
    return lo;
  }
  // Mean cumulative width over [a,b] on one physical segment, exactly
  // cubic in x. No subtraction of close fourth powers or tiny slope divisor.
  function average(cell, a, b, below) {
    const w = cell.h - cell.l,
      t = (a - cell.l + (b - a) / 2) / w,
      r = (b - a) / (2 * w),
      { f, g, v } = cell;
    const shift = r * r * (g / 3 + v * t);
    if (below) return cell.before + w * (t * (f + t * (g + t * v)) + shift);
    const end = 1,
      d = end - t;
    return cell.after + w * (d * (f + g * (end + t) + v * (end * end + end * t + t * t)) - shift);
  }
  function read(c, s, below) {
    const r = Math.abs(s),
      l = c - r,
      h = c + r,
      empty = below ? h <= L : l >= R;
    if (empty || !active.length || (below ? h <= active[0].l : l >= active.at(-1).h)) return 0;
    if (below ? l >= R : h <= L) return Math.max(0, Math.min(span, full + (j ? 1 : -1) * 2e-10));
    const a = Math.max(L, l),
      b = Math.min(R, h);
    let result;
    if (h === l) result = average(cells[locate(c)], c, c, below);
    else {
      let sum = full * (below ? Math.max(0, h - R) : Math.max(0, L - l));
      for (let i = locate(a); i < cells.length; i++) {
        const cell = cells[i],
          left = Math.max(a, cell.l),
          right = Math.min(b, cell.h);
        if (right > left) sum += (right - left) * average(cell, left, right, below);
        if (right >= b) break;
      }
      result = sum / (h - l);
    }

    return Math.min(span, Math.max(0, result + (j ? 1 : -1) * 2e-10));
  }
  const active = cells.filter((q) => q.f !== 0 || q.g !== 0 || q.v !== 0);
  // For a fixed physical incidence slope the only events are a lamp-corner
  // intercept entering or leaving the depth interval. On each piece,
  // d(mean W)/dc = (W(c+s)-W(c-s))/(2s). Integrate its cubic exactly.
  function compile(l, h, s, below) {
    s = Math.abs(s);
    const events = [l, h];
    for (const k of knots) for (const x of [k - s, k + s]) if (x > l && x < h) events.push(x);
    const sorted = [...new Set(events)].sort((a, b) => a - b),
      parts = [];
    function cubic(x, delta) {
      const mid = x + delta / 2;
      if (mid <= L || mid >= R) return [mid >= R === below ? full : 0, 0, 0, 0];
      const cell = cells[locate(mid)],
        w = cell.h - cell.l,
        t = (x - cell.l) / w;
      const { f, g, v } = cell,
        sign = below ? 1 : -1,
        dt = delta / w;
      return [
        average(cell, x, x, below),
        sign * delta * (f + t * (2 * g + 3 * v * t)),
        sign * delta * dt * (g + 3 * v * t),
        sign * delta * dt * dt * v,
      ];
    }
    for (let i = 1; i < sorted.length; i++) {
      const a = sorted[i - 1],
        b = sorted[i],
        w = b - a;
      if (w <= 0) continue;
      let coefficients;
      if (!s) coefficients = cubic(a, w);
      else if (w <= 64 * s) {
        const u = cubic(a + s, w),
          v = cubic(a - s, w);
        coefficients = [read(a, s, below), ...u.map((x, k) => ((x - v[k]) * w) / (2 * s * (k + 1)))];
      }
      parts.push({ a, b, w, coefficients });
    }
    function evaluate(c) {
      if (below ? c + s <= active[0]?.l : c - s >= active.at(-1)?.h) return 0;
      if (c < l || c > h || !parts.length) return read(c, s, below);
      let lo = 0,
        hi = parts.length - 1;
      while (lo < hi) {
        const m = (lo + hi) >> 1;
        if (c < parts[m].b) hi = m;
        else lo = m + 1;
      }
      const { a, w, coefficients } = parts[lo];
      if (!coefficients) return read(c, s, below);
      const t = (c - a) / w;
      let value = coefficients.at(-1);
      for (let i = coefficients.length - 2; i >= 0; i--) value = value * t + coefficients[i];
      return Math.min(span, Math.max(0, value + (j ? 1 : -1) * 4e-10));
    }
    return {
      evaluate,
      terms: parts.reduce((n, p) => n + (p.coefficients?.length ?? 0), 0),
      events: parts.length,
    };
  }
  // Exposed width on a physical donor interval. Integrating the local
  // quadratic avoids subtracting two nearly equal cumulative widths.
  function width(left, right, work) {
    if (!(L <= left && left <= right && right <= R)) return;
    if (left === right) return 0;
    let mass = 0, touched = false;
    for (let i = locate(left); i < cells.length && cells[i].l < right; i++) {
      const cell = cells[i];
      if (work) work.widthCells = (work.widthCells || 0) + 1;
      const a = Math.max(left, cell.l), b = Math.min(right, cell.h);
      if (a >= b || (cell.f === 0 && cell.g === 0 && cell.v === 0)) continue;
      touched = true;
      const span = cell.h - cell.l, length = b - a;
      const t = (a - cell.l + length / 2) / span, d = length / span;
      mass += length * (cell.f + 2 * cell.g * t + cell.v * (3 * t * t + d * d / 4));
    }
    if (!touched) return 0;
    return Math.max(0, Math.min(right - left, mass + (j ? 1 : -1) * 2e-10));
  }
  return { read, compile, width, cells: cells.length, support: active.map((q) => [q.l, q.h]) };
}

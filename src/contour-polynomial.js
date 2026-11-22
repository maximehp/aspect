export function roots(cuts, A, B, C) {
  if (!A) {
    if (B) {
      const t = -C / B;
      if (t > -1 && t < 1) cuts.push(t);
    }
    return;
  }
  const d = B * B - 4 * A * C;
  if (d < 0) return;
  const q = -(B + (B >= 0 ? 1 : -1) * Math.sqrt(d)) / 2;
  for (const t of [q / A, q ? C / q : 0]) if (t > -1 && t < 1) cuts.push(t);
}
export function crossingRoots(poly) {
  const c = poly.slice();
  while (c.length > 1 && c.at(-1) === 0) c.pop();
  if (c.length < 2) return [];
  if (c.length <= 3) {
    const out = [];
    roots(out, c[2] ?? 0, c[1], c[0]);
    return out;
  }
  const evaluate = (t) => c.reduceRight((a, v) => a * t + v, 0);
  const stops = [-1, ...crossingRoots(c.slice(1).map((v, i) => v * (i + 1))).sort((a, b) => a - b), 1],
    out = [];
  for (let i = 1; i < stops.length; i++) {
    let a = stops[i - 1],
      b = stops[i],
      lo = evaluate(a),
      hi = evaluate(b);
    if (i > 1 && lo === 0) out.push(a);
    if (Math.sign(lo) * Math.sign(hi) >= 0) continue;
    for (let j = 0; j < 55; j++) {
      const t = (a + b) / 2,
        m = evaluate(t);
      if (!m) {
        a = b = t;
        break;
      }
      if (Math.sign(m) === Math.sign(lo)) a = t;
      else b = t;
    }
    out.push((a + b) / 2);
  }
  return out;
}
// Arithmetic on one real contour parameter. Products use T_i T_j =
// (T_(i+j) + T_|i-j|)/2. No interpolation nodes enter these coefficients.
export function multiply(a, b) {
  const c = new Float64Array(a.length + b.length - 1);
  for (let i = 0; i < a.length; i++)
    for (let j = 0; j < b.length; j++) {
      const t = (a[i] * b[j]) / 2;
      c[i + j] += t;
      c[Math.abs(i - j)] += t;
    }
  return c;
}
export function integral(c) {
  let v = 0;
  for (let i = 0; i < c.length; i += 2) v += (2 * c[i]) / (1 - i * i);
  return v;
}
export function chebyshev(p) {
  const [a = 0, b = 0, c = 0, d = 0, e = 0] = p;
  return [a + c / 2 + (3 * e) / 8, b + (3 * d) / 4, c / 2 + e / 2, d / 4, e / 8].slice(0, p.length);
}
function scalarRange(p, positiveFloor) {
  const derivative = p.slice(1).map((v, i) => v * (i + 1)),
    events = [-1, 1, ...crossingRoots(derivative)];
  const vals = events.map((x) => p.reduceRight((s, v) => s * x + v, 0));
  const guard = 128 * Number.EPSILON * p.reduce((s, v) => s + Math.abs(v), 0);
  const min = Math.max(positiveFloor, Math.min(...vals) - guard),
    max = Math.max(...vals) + guard;
  if (!(min > 0)) return null;
  const a = Math.sqrt(max),
    b = Math.sqrt(min),
    q = (a - b) / (a + b),
    inv = 1 / (a * b);
  const tol = 4e-15;
  const order =
    q === 0 ? 0 : Math.max(0, Math.ceil(Math.log((tol * (1 - q)) / (2 * Math.max(1, inv))) / Math.log(q)));
  if (order > 72) return null;
  const z = chebyshev(p),
    half = (max - min) / 2;
  z[0] -= (max + min) / 2;
  for (let i = 0; i < z.length; i++) z[i] /= half || 1;
  return { a, b, q, inv, order, z };
}
export function reciprocalAndLog(p, positiveFloor = 0) {
  const range = scalarRange(p, positiveFloor);
  if (!range) return null;
  const { a, b, q, inv, order, z } = range;
  const n = 1 + order * (p.length - 1),
    inverse = new Float64Array(n),
    log = new Float64Array(n);
  inverse[0] = inv;
  log[0] = 2 * Math.log((a + b) / 2);
  let last = [1],
    current = z,
    weight = 1;
  for (let i = 1; i <= order; i++) {
    weight *= -q;
    for (let j = 0; j < current.length; j++) {
      inverse[j] += 2 * inv * weight * current[j];
      log[j] -= (2 * weight * current[j]) / i;
    }
    if (i === order) break;
    const next = multiply(current, z);
    for (let j = 0; j < next.length; j++) next[j] = 2 * next[j] - (last[j] ?? 0);
    last = current;
    current = next;
  }
  return { inverse, log };
}

// The Legendre generating function gives the reciprocal square root on the
// same positive denominator interval. All coefficients refer to the arc.
export function inverseRoot(p, positiveFloor) {
  const range = scalarRange(p, positiveFloor);
  if (!range) return null;
  const { a, b, q, order, z } = range,
    constant = 2 / (a + b);
  const series = new Float64Array(1 + order * (p.length - 1));
  series[0] = constant;
  let last = [1],
    current = z,
    weight = constant;
  for (let i = 1; i <= order; i++) {
    weight *= -q;
    for (let j = 0; j < current.length; j++) series[j] += weight * current[j];
    if (i === order) break;
    const next = multiply(current, z);
    for (let j = 0; j < next.length; j++) next[j] = ((2 * i + 1) * next[j] - i * (last[j] ?? 0)) / (i + 1);
    last = current;
    current = next;
  }
  return series;
}

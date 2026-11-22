// Green moments on a rational conic. Only scalar endpoint functions of its
// native contour parameter are expanded, to a denominator-dependent precision.
import { multiply, integral, chebyshev, reciprocalAndLog } from './contour-polynomial.js';
const product = (a, b) => {
  const c = Array(a.length + b.length - 1).fill(0);
  for (let i = 0; i < a.length; i++) for (let j = 0; j < b.length; j++) c[i + j] += a[i] * b[j];
  return c;
};
const wrench = (a, b) =>
  chebyshev([a[0] * b[1] - b[0] * a[1], 2 * (a[0] * b[2] - b[0] * a[2]), a[1] * b[2] - b[1] * a[2]]);
const combine = (a, b, k) =>
  Float64Array.from({ length: Math.max(a.length, b.length) }, (_, i) => (a[i] ?? 0) + k * (b[i] ?? 0));
export function addArcMoments({ x: X, y: Y, w: W }, h, mom) {
  const xx = product(X, X),
    yy = product(Y, Y),
    ww = product(W, W),
    D = xx.map((v, k) => v + yy[k]),
    G = D.map((v, k) => v + h * h * ww[k]);
  const wmin = Math.min(
    W[0] - W[1] + W[2],
    W[0] + W[1] + W[2],
    W[2] > 0 && Math.abs(W[1]) <= 2 * W[2] ? W[0] - (W[1] * W[1]) / (4 * W[2]) : Infinity,
  );
  const w = reciprocalAndLog(W, Math.max(0, wmin)),
    g = reciprocalAndLog(G, h * h * Math.max(0, wmin) ** 2),
    d = reciprocalAndLog(D);
  if (!w || !g) return false;
  const xy = wrench(X, Y),
    wx = wrench(W, X),
    wy = wrench(W, Y);
  const log = combine(g.log, w.log, -2),
    radial = log.slice();
  radial[0] -= 2 * Math.log(h);
  const winv2 = multiply(w.inverse, w.inverse),
    px = multiply(chebyshev(X), w.inverse),
    py = multiply(chebyshev(Y), w.inverse);
  const dxLog = multiply(multiply(wx, winv2), log),
    dyLog = multiply(multiply(wy, winv2), log);
  const integrate = (a, b) => integral(multiply(a, b));
  mom.area += integrate(xy, winv2) / 2;
  mom.difference += (integrate(px, dyLog) + integrate(py, dxLog)) / 2;
  mom.I[0][0] += integrate(xy, g.inverse) / (2 * h * h);
  if (d) mom.J[0][0] += integrate(multiply(xy, d.inverse), radial) / 2;
  else {
    // The logarithmic divided difference is regular when the arc crosses
    // the perpendicular foot. Evaluate its atanhc form without dividing by D.
    const base = reciprocalAndLog(
      D.map((v, i) => v + 2 * h * h * ww[i]),
      2 * h * h * wmin * wmin,
    );
    if (!base) return false;
    const max = D.reduce((a, x) => a + Math.abs(x), 0),
      q = max / (max + 2 * h * h * wmin * wmin);
    const order = q === 0 ? 0 : Math.max(0, Math.ceil(Math.log(1e-15 * (1 - q * q)) / Math.log(q * q)));
    const z = multiply(chebyshev(D), base.inverse);
    if (!Number.isFinite(order) || order * (z.length - 1) > 1200) return false;
    const square = multiply(z, z),
      factor = multiply(xy, base.inverse);
    let power = [1],
      v = integral(factor);
    for (let k = 1; k <= order; k++) {
      power = multiply(power, square);
      v += integrate(factor, power) / (2 * k + 1);
    }
    mom.J[0][0] += v;
  }
  mom.J[1][0] += integral(dyLog) / 2;
  mom.J[0][1] -= integral(dxLog) / 2;
  mom.J[1][1] += integrate(py, dyLog) / 2;
  const x = multiply(wx, g.inverse),
    y = multiply(wy, g.inverse),
    pxn = [[1]],
    pyn = [[1]];
  for (let i = 1; i <= 3; i++) {
    pxn.push(multiply(pxn.at(-1), px));
    pyn.push(multiply(pyn.at(-1), py));
  }
  for (let i = 0; i <= 3; i++)
    for (let j = 0; i + j <= 3; j++) {
      const monomial = multiply(pxn[i], pyn[j]);
      mom.bx[i][j] += integrate(monomial, y);
      mom.by[i][j] -= integrate(monomial, x);
    }
  return true;
}

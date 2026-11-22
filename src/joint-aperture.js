// Two independent distance laws integrated over a physical visible aperture.
// Green's identity gives all scalar polynomial moments on the native contour.
// The homogeneous Taylor recursion integrates their product to a requested
// error on an analytic disk. The moment inequality also works outside a disk.
import { chebyshev, multiply, reciprocalAndLog } from './contour-polynomial.js';
import { cross, dot, sub } from './cpu-geometry.js';
import { at } from './angular-aperture.js';

function trim(c) {
  let n = c.length;
  while (n > 1 && Math.abs(c[n - 1]) < 1e-19) n--;
  return c.subarray ? c.subarray(0, n) : c.slice(0, n);
}
const momentOfT = (i) => (i % 2 ? 0 : 2 / (1 - i * i));
// Multiplication by W in the Chebyshev basis has only five diagonals.
// Positive W makes every leading block invertible. Solve Wg=Xf directly;
// the two omitted coefficients of Wg give the uniform residual of this solve.
function rationalCoordinate(w, minimum) {
  const factors = [],
    sizes = new Map();
  function coefficient(i, j) {
    let v = i === j ? w[0] : 0;
    for (let k = 1; k <= 2; k++) v += (w[k] / 2) * ((i === j + k) + (i === Math.abs(j - k)));
    return v;
  }
  function factor(n) {
    for (let i = factors.length; i < n; i++) {
      const two = i > 1 ? coefficient(i, i - 2) / factors[i - 2][2] : 0;
      const one = i ? (coefficient(i, i - 1) - (i > 1 ? two * factors[i - 2][3] : 0)) / factors[i - 1][2] : 0;
      const diag =
        coefficient(i, i) - (i > 1 ? two * factors[i - 2][4] : 0) - (i ? one * factors[i - 1][3] : 0);
      factors.push([
        two,
        one,
        diag,
        coefficient(i, i + 1) - (i ? one * factors[i - 1][4] : 0),
        coefficient(i, i + 2),
      ]);
    }
  }
  return (x, f) => {
    let n = Math.max(8, f.length + 6);
    for (;;) {
      factor(n);
      let g = sizes.get(n);
      if (!g) {
        g = new Float64Array(n);
        sizes.set(n, g);
      } else g.fill(0);
      for (let j = 0; j < f.length; j++) {
        g[j] += x[0] * f[j];
        for (let k = 1; k <= 2; k++) {
          const v = (x[k] * f[j]) / 2;
          g[j + k] += v;
          g[Math.abs(j - k)] += v;
        }
      }
      for (let i = 1; i < n; i++) g[i] -= factors[i][1] * g[i - 1] + (i > 1 ? factors[i][0] * g[i - 2] : 0);
      for (let i = n - 1; i >= 0; i--)
        g[i] =
          (g[i] - (i + 1 < n ? factors[i][3] * g[i + 1] : 0) - (i + 2 < n ? factors[i][4] * g[i + 2] : 0)) /
          factors[i][2];
      const residual = (Math.abs(w[1] * g[n - 1] + w[2] * g[n - 2]) + Math.abs(w[2] * g[n - 1])) / 2;
      if (residual <= 2e-16 * minimum || n >= 192) {
        if (residual > 2e-16 * minimum) return null;
        let end = n;
        while (end > 1 && Math.abs(g[end - 1]) < 1e-19) end--;
        return g.slice(0, end);
      }
      n = Math.min(192, n + Math.max(5, Math.ceil(n / 3)));
    }
  };
}
function prepareArc(arc, center, half, sign) {
  const w = arc.w;
  const coord = (p, k) => p.map((a, i) => (a - center[k] * w[i]) / half[k]);
  const x = coord(arc.x, 0),
    y = coord(arc.y, 1);
  if (w[1] === 0 && w[2] === 0 && x[2] === 0 && y[2] === 0) {
    const a = (x[0] - x[1]) / w[0],
      b = (y[0] - y[1]) / w[0],
      c = (x[0] + x[1]) / w[0],
      d = (y[0] + y[1]) / w[0];
    const wedge = sign * (a * d - b * c),
      xp = [1],
      yp = [1],
      row = [];
    return {
      advance(n, acc) {
        if (n) {
          xp.push(xp[n - 1] * a);
          yp.push(yp[n - 1] * b);
        }
        for (let i = n; i >= 0; i--) {
          const j = n - i;
          row[i] = (xp[i] * yp[j] + (i ? i * c * row[i - 1] : 0) + (j ? j * d * row[i] : 0)) / (n + 1);
          acc[i] += (wedge * row[i]) / (n + 2);
        }
      },
    };
  }
  const wr = [x[0] * y[1] - y[0] * x[1], 2 * (x[0] * y[2] - y[0] * x[2]), x[1] * y[2] - x[2] * y[1]];
  const inv = w[1] || w[2] ? reciprocalAndLog(w)?.inverse : [1 / w[0]];
  if (!inv) return null;
  const a = trim(multiply(chebyshev(x), inv)),
    b = trim(multiply(chebyshev(y), inv));
  const density = trim(multiply(chebyshev(wr), multiply(inv, inv)));
  const weights = [];
  function integrate(c) {
    let v = 0;
    for (let i = 0; i < c.length; i++) {
      if (i >= weights.length) {
        let h = 0;
        for (let j = 0; j < density.length; j++)
          h += 0.5 * density[j] * (momentOfT(i + j) + momentOfT(Math.abs(i - j)));
        weights.push(h * sign);
      }
      v += weights[i] * c[i];
    }
    return v;
  }
  const xc = chebyshev(x),
    yc = chebyshev(y),
    wc = chebyshev(w);
  const minimum = Math.min(
    w[0] - w[1] + w[2],
    w[0] + w[1] + w[2],
    w[2] > 0 && Math.abs(w[1]) < 2 * w[2] ? w[0] - w[1] ** 2 / (4 * w[2]) : Infinity,
  );
  const apply = rationalCoordinate(wc, minimum),
    row = [[1]];
  return {
    advance(m, acc) {
      if (m)
        for (let i = m; i >= 0; i--) {
          const prev = row[i ? i - 1 : 0];
          row[i] = apply(i ? xc : yc, prev) ?? trim(multiply(i ? a : b, prev));
        }
      for (let i = 0; i <= m; i++) acc[i] += integrate(row[i]) / (m + 2);
    },
  };
}
export function apertureMoments(poly, bounds, lines, shadow) {
  const center = [(bounds[0] + bounds[1]) / 2, (bounds[2] + bounds[3]) / 2],
    half = [(bounds[1] - bounds[0]) / 2, (bounds[3] - bounds[2]) / 2];
  if (half.some((v, k) => v <= 1e-12 * (1 + Math.abs(center[k])))) return null;
  if (
    !shadow.length &&
    poly.length === 4 &&
    poly.every(([x, y]) => (x === bounds[0] || x === bounds[1]) && (y === bounds[2] || y === bounds[3])) &&
    new Set(poly.map((p) => p.join(','))).size === 4
  ) {
    const rows = [];
    return {
      center,
      half,
      rows,
      through(order) {
        for (let k = rows.length; k <= order; k++)
          rows.push(
            Array.from({ length: k + 1 }, (_, i) => (i % 2 || (k - i) % 2 ? 0 : 4 / ((i + 1) * (k - i + 1)))),
          );
      },
    };
  }
  const arcs = [
    ...lines.map((a) => prepareArc(a, center, half, 1)),
    ...shadow.map((a) => prepareArc(a, center, half, -1)),
  ];
  if (arcs.some((a) => !a)) return null;
  const rows = [];
  return {
    center,
    half,
    rows,
    through(order) {
      for (let m = rows.length; m <= order; m++) {
        const row = new Float64Array(m + 1);
        for (const arc of arcs) arc.advance(m, row);
        rows.push(row);
      }
    },
  };
}
function norm2(d, u, v) {
  const q = dot(d, d);
  return [
    [1],
    [(2 * dot(d, v)) / q, (2 * dot(d, u)) / q],
    [dot(v, v) / q, (2 * dot(v, u)) / q, dot(u, u) / q],
  ];
}
const l1 = (p) => p.reduce((s, x) => s + Math.abs(x), 0);
const absDisk = (q) => {
  const a = l1(q[1]),
    b = l1(q[2]);
  return 2 / (a + Math.hypot(a, 2 * Math.sqrt(b)));
};
function scalar(c, a, b, row, m) {
  let s = 0;
  for (let j = 0; j < row.length; j++)
    s += row[j] * (c * m.rows[a][j] + b[0] * m.rows[a + 1][j] + b[1] * m.rows[a + 1][j + 1]);
  return s;
}
export function jointTransfer(eye, p, n, face, normal, m, relative = 1e-4) {
  const center = at(face, ...m.center),
    u = face.axisU.map((x) => x * m.half[0]),
    v = face.axisV.map((x) => x * m.half[1]);
  const l = sub(center, eye),
    r = sub(center, p),
    ll = dot(l, l),
    rr = dot(r, r);
  if (!ll || !rr) return null;
  const A = norm2(l, u, v),
    B = norm2(r, u, v),
    c = dot(n, r),
    b = [dot(n, v), dot(n, u)];
  const scale =
    (Math.abs(dot(normal, l) * dot(normal, r)) * Math.hypot(...cross(u, v))) /
    (Math.PI * ll ** 1.5 * rr ** 2);
  if (!scale) return { lower: 0, upper: 0, error: 0 };
  m.through(3);
  const mass = scalar(c, 0, b, [1], m);
  if (!(mass > 0)) return null;
  const mean = (q) => q.reduce((z, row, a) => z + scalar(c, a, b, row, m), 0) / mass;
  const qa = mean(A),
    qb = mean(B);
  if (!(qa > 0 && qb > 0)) return null;
  // Joint convexity of s^-3/2 t^-2 under the positive affine cosine measure.
  const jensen = (scale * mass) / (qa ** 1.5 * qb ** 2);
  const h1 = Math.abs(dot(normal, l)),
    h2 = Math.abs(dot(normal, r));
  const high = (scale * mass) / (((h1 * h1) / ll) ** 1.5 * ((h2 * h2) / rr) ** 2);
  const guard = 1e-11 * (jensen + scale * (Math.abs(c) + l1(b)) * 4);
  const enclosure = { lower: Math.max(0, jensen - guard), upper: high + guard, order: null };
  const radius = Math.min(absDisk(A), absDisk(B));
  if (!(radius > 1)) return enclosure;
  let order = Infinity,
    tail = Infinity;
  for (const f of [0.5, 0.75, 0.9]) {
    const R = 1 + (radius - 1) * f,
      lo = (q) => 1 - R * l1(q[1]) - R * R * l1(q[2]);
    const bound = (scale * mass) / (lo(A) ** 1.5 * lo(B) ** 2 * (R - 1));
    const needed = Math.max(0, Math.ceil(Math.log(bound / (relative * jensen)) / Math.log(R)));
    if (needed < order) {
      order = needed;
      tail = bound / R ** needed;
    }
  }
  // Outside the available scalar work budget return the valid moment interval.
  if (order > 36 || !Number.isFinite(order)) return enclosure;
  const den = Array.from({ length: 5 }, (_, i) => new Float64Array(i + 1));
  const deriv = den.map((v) => v.slice());
  for (let i = 0; i <= 2; i++)
    for (let j = 0; j <= 2; j++)
      for (let x = 0; x <= i; x++)
        for (let y = 0; y <= j; y++) {
          const t = A[i][x] * B[j][y];
          den[i + j][x + y] += t;
          deriv[i + j][x + y] -= (1.5 * i + 2 * j) * t;
        }
  m.through(order + 1);
  const coefficients = [[1]];
  let total = mass;
  for (let i = 1; i <= order; i++) {
    const next = new Float64Array(i + 1);
    for (let k = 1; k <= Math.min(4, i); k++) {
      const prev = coefficients[i - k];
      for (let a = 0; a <= k; a++) {
        const factor = (deriv[k][a] - (i - k) * den[k][a]) / i;
        for (let j = 0; j < prev.length; j++) next[j + a] += factor * prev[j];
      }
    }
    total += scalar(c, i, b, next, m);
    coefficients.push(next);
  }
  const value = scale * total,
    error = tail + guard;
  const lower = Math.max(enclosure.lower, value - error),
    upper = Math.min(enclosure.upper, value + error);
  return lower <= upper ? { lower, upper, value, error, order } : enclosure;
}

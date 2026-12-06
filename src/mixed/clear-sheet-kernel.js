// A comparison between two finite, mutually visible, axial diffuse sheets.
// Keep both endpoint positions until integration. The curvature of the
// Beer-weighted Lambert kernel decreases on the positive squared range.
// Two quadratic inequalities therefore hold for every point pair. Each
// subsequent flight integrates those inequalities over its own aperture.
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';

const zero = I(0),
  one = I(1),
  sub = (a, b) => add(a, [-b[1], -b[0]]);
const mid = (r) => r[0] + (r[1] - r[0]) / 2;
const axes = [0, 1, 2];
const width = (r) => sub(I(r[1]), I(r[0]));
const powers = (x, n) => {
  const a = [one];
  for (let k = 1; k <= n; k++) a.push(mul(a[k - 1], x));
  return a;
};
// Four exponents, in order donor u,v and receiving u,v. Each is at
// most five before integration. Multiplication adds the exponents.
const strides = [1, 16, 256, 4096];
const term = (key, value) => new Map([[key, value]]);
const constant = (x) => term(0, x);
function accumulate(dst, k, v) {
  if (v[0] || v[1]) dst.set(k, dst.has(k) ? add(dst.get(k), v) : v);
}
function plus(...polys) {
  const out = new Map();
  for (const p of polys) for (const [k, v] of p) accumulate(out, k, v);
  return out;
}
function product(a, b) {
  const out = new Map();
  for (const [i, x] of a) for (const [j, y] of b) accumulate(out, i + j, mul(x, y));
  return out;
}
function kernel(t, s) {
  const r = sqrt(t),
    u = mul(r, s);
  const e = [beerEnclosure(u[1])[0], beerEnclosure(Math.max(0, u[0]))[1]];
  const k = div(e, mul(pi, mul(t, t)));
  const d = div(mul(k, add(I(2), mul(I(0.5), u))), t);
  const q = add(I(3), add(mul(I(1.125), u), mul(I(0.125), mul(u, u))));
  return { value: k, fall: d, curvature: div(mul(k, q), mul(t, t)) };
}
// Integrals of (x-newOrigin)^i (x-oldOrigin)^j, exactly by binomial
// expansion about the centre of the requested physical interval.
function moments(range, newOrigin, oldOrigin) {
  const m = mid(range),
    w = width(range),
    h = powers(mul(I(0.5), w), 10);
  const raw = h.map((v, i) => (i % 2 ? zero : div(mul(w, v), I(i + 1))));
  const shifts = [newOrigin, oldOrigin].map((o) => {
    const all = [[one]],
      d = sub(I(m), I(o));
    for (let k = 1; k <= 5; k++) {
      const a = all[k - 1];
      all.push(Array.from({ length: k + 1 }, (_, i) => add(a[i - 1] ?? zero, mul(d, a[i] ?? zero))));
    }
    return all;
  });
  return shifts[0].map((a) =>
    shifts[1].map((b) => {
      let sum = zero;
      for (const [i, x] of a.entries())
        for (const [j, y] of b.entries()) if (!((i + j) % 2)) sum = add(sum, mul(raw[i + j], mul(x, y)));
      return sum;
    }),
  );
}
function ordinaryMoments(r, origin) {
  const x = sub(I(r[0]), I(origin)),
    y = sub(I(r[1]), I(origin)),
    w = width(r);
  let sum = one,
    top = one;
  const out = [[w]];
  for (let k = 1; k <= 5; k++) {
    top = mul(top, y);
    sum = add(top, mul(x, sum));
    out.push([div(mul(w, sum), I(k + 1))]);
  }
  return out;
}
function integrate(p, source, X, Y) {
  const out = new Map(),
    memo = new Map();
  for (const [key, k] of p) {
    const donor = key % 256;
    if (!memo.has(donor)) {
      const x = X[donor % 16],
        y = Y[Math.floor(donor / 16)];
      let mass = zero;
      for (const [ij, v] of source) mass = add(mass, mul(v, mul(x[ij % 16], y[Math.floor(ij / 16)])));
      memo.set(donor, mass);
    }
    accumulate(out, Math.floor(key / 256), mul(k, memo.get(donor)));
  }
  return out;
}
function evaluate(p, x, y) {
  let value = zero;
  for (const [ij, v] of p) value = add(value, mul(v, mul(x[ij % 16], y[Math.floor(ij / 16)])));
  return value;
}
// On a bounded metric domain, charge all coefficient widths once. Each
// monomial has at most five factors, two rounded coordinate differences
// and a dot product of at most 21 terms. 2^-40 exceeds the binary64 gamma
// bound even with separate multiplies. The absolute allowance covers a
// subnormal difference or product subsequently amplified by the other
// factors. Outside the stated size envelope use full interval arithmetic.
function pointKernel(fields, domain, origin) {
  const sizes = domain.map((r, j) => {
    const x = sub(r, I(origin[j]));
    return Math.max(1e-20, -x[0], x[1]);
  });
  if (sizes.some((v) => !(v <= 1e6))) return;
  const [X, Y] = sizes.map((v) => powers(I(v), 5));
  const banks = [];
  for (const [e, row] of fields.entries())
    for (const p of row) {
      const terms = [];
      let error = zero;
      for (const [ij, q] of p) {
        const i = ij % 16,
          j = Math.floor(ij / 16),
          v = mid(q);
        if (!Number.isFinite(v) || Math.abs(v) > 1e100) return;
        const radius = Math.max(v - q[0], q[1] - v);
        error = add(error, mul(I(radius + Math.abs(v) * 2 ** -40), mul(X[i], Y[j])));
        while (terms.length <= j) terms.push([]);
        while (terms[j].length <= i) terms[j].push(0);
        terms[j][i] = v;
      }
      banks.push({ terms, bias: terms.length ? (e ? 1 : -1) * (error[1] * (1 + 2 ** -44) + 1e-155) : 0 });
    }
  return (u, v) => {
    const x = u - origin[0],
      y = v - origin[1];
    const out = banks.map(({ terms, bias }) => {
      let sum = 0;
      for (let j = terms.length - 1; j >= 0; j--) {
        const row = terms[j];
        let value = row.at(-1) ?? 0;
        for (let i = row.length - 2; i >= 0; i--) value = value * x + row[i];
        sum = sum * y + value;
      }
      return Math.max(0, sum + bias);
    });
    return [out.slice(0, 3), out.slice(3)];
  };
}
export function clearSheetKernel(g, Q, P, distance2, extinction, color) {
  if (!(distance2[0] > 0)) return;
  const uv = g.uv,
    tv = axes.filter((j) => j !== g.b);
  const a = uv.map((j) => mid(Q[j])),
    b = tv.map((j) => mid(P[j]));
  const t = mid(distance2),
    dt = I(t);
  const curves = extinction.map((s) =>
    [0, 1].map((e) => {
      const sigma = I(s[1 - e]),
        base = kernel(dt, sigma);
      const end = kernel(I(distance2[1 - e]), sigma);
      return { ...base, curvature: end.curvature };
    }),
  );
  // The lower polynomial must be positive to transport signed lower
  // operands. Decline when even its tangent can cross zero.
  if (curves.some(([k]) => sub(k.value, mul(k.fall, sub(I(distance2[1]), dt)))[0] <= 0)) return;
  const displacement = axes.map((j) => {
    const i = uv.indexOf(j),
      k = tv.indexOf(j);
    const p = constant(sub(k < 0 ? P[j] : I(b[k]), i < 0 ? Q[j] : I(a[i])));
    if (i >= 0) p.set(strides[i], I(-1));
    if (k >= 0) p.set(strides[k + 2], one);
    return p;
  });
  const numerator = product(
    constant(I(-g.donorSign * g.sign)),
    product(displacement[g.a], displacement[g.b]),
  );
  const delta = plus(constant(I(-t)), ...displacement.map((d) => product(d, d)));
  const square = product(delta, delta);
  const operators = [0, 1].map((e) =>
    color.map((rho, c) => {
      const k = curves[c][e];
      const radial = plus(
        constant(k.value),
        product(constant([-k.fall[1], -k.fall[0]]), delta),
        product(constant(k.curvature), square),
      );
      return product(product(radial, numerator), constant(I(rho)));
    }),
  );
  const mass = uv.map((j, k) => ordinaryMoments(Q[j], a[k]));
  const uniform = operators.map((row) => row.map((p) => integrate(p, constant(one), ...mass)));
  return function bind(input, bounds, cap, guaranteed) {
    const last = input.spatialKernel?.axis === g.a ? input.spatialKernel : undefined;
    const rows = last
      ? undefined
      : input.footprint?.(Q, (axis, exposure) => {
          const k = uv.indexOf(axis);
          if (k < 0) return;
          const values = [0, 1].map((e) =>
            exposure(
              a[k],
              mass[k].map((q) => q[0]),
              e,
            ),
          );
          if (
            values.some((v) => !v || !v.every((q) => q.every(Number.isFinite))) ||
            values[0][0][0] <= 0 ||
            values[1][0][1] > mass[k][0][0]
          )
            return;
          return values.map((row) => mass.map((m, j) => (j === k ? row.map((v) => [v]) : m)));
        });
    const shifted = last && uv.map((j, k) => moments(Q[j], a[k], last.origin[k]));
    let terms = 0;
    const fields = operators.map((row, e) => {
      const sources = rows?.[e].map((r) => ({
        unit: r.unit,
        moments: r.moments ?? uv.map((j, k) => ordinaryMoments(r.box[j], a[k])),
      }));
      return row.map((p, c) => {
        if (!color[c] || !bounds[1][c]) return new Map();
        let field;
        if (last) field = integrate(p, last.fields[e][c], ...shifted);
        else if (sources) {
          field = new Map();
          for (const r of sources) {
            if (!r.unit[c]) continue;
            for (const [key, v] of integrate(p, constant(I(r.unit[c])), ...r.moments))
              accumulate(field, key, v);
          }
        } else field = product(uniform[e][c], constant(I(bounds[e][c])));
        if (e && cap && Number.isFinite(cap[c])) {
          const x = powers(sub(P[tv[0]], I(b[0])), 5),
            y = powers(sub(P[tv[1]], I(b[1])), 5);
          if (evaluate(field, x, y)[0] >= cap[c]) field = constant(I(cap[c]));
        }
        terms += field.size;
        return field;
      });
    });
    const result = evaluable(fields, g.b, P, b, terms, !!last, guaranteed);
    if (rows) result.regions = rows.map((r) => r.length);
    if (rows) result.penumbrae = rows[0].filter((r) => r.moments).length;
    return result;
  };
}
function evaluable(fields, axis, P, b, terms, continued, guaranteed = [0, 0, 0]) {
  const tv = axes.filter((j) => j !== axis);
  const point = pointKernel(
    fields,
    tv.map((j) => P[j]),
    b,
  );
  function polynomial(cell) {
    const u = cell[tv[0]],
      v = cell[tv[1]];
    if (point && u[0] === u[1] && v[0] === v[1]) return point(u[0], v[0]);
    const [x, y] = tv.map((j, k) => powers(sub(cell[j], I(b[k])), 5));
    return fields.map((row, e) => row.map((p) => (p.size ? Math.max(0, evaluate(p, x, y)[e]) : 0)));
  }
  function range(cell) {
    const bounds = polynomial(cell);
    return [bounds[0].map((v, c) => Math.max(v, guaranteed[c])), bounds[1]];
  }
  return { axis, origin: b, fields, terms, range, continued, guaranteed };
}

// Both operands come from the same flight, so they have the same origin.
// A uniform interval for every subsequent round trip remains attached
// when another receiver integrates the returned spatial distribution.
export function returnedKernel(domain, first, echo, tail) {
  if (!first || !echo) return;
  let terms = 0;
  const fields = first.fields.map((row, e) =>
    row.map((p, c) => {
      const sum = plus(p, echo.fields[e][c], constant(I(tail[e][c])));
      terms += sum.size;
      return sum;
    }),
  );
  const guaranteed = tail[0].map((v, c) =>
    Math.max(0, add(I(v), add(I(first.guaranteed[c]), I(echo.guaranteed[c])))[0]),
  );
  return evaluable(fields, first.axis, domain, first.origin, terms, true, guaranteed);
}

// Combine prepared unit-emitter inequalities once per spectral change.
// All components were produced by the same geometric flight.
export function spectralKernel(domain, kernels, weights) {
  if (!kernels.length || !kernels.every(Boolean)) return;
  const first = kernels[0];
  let terms = 0;
  const fields = first.fields.map((row, e) =>
    row.map((_, c) => {
      const sum = new Map();
      for (const [i, k] of kernels.entries()) {
        const w = weights[i][c];
        if (!w) continue;
        for (const [key, v] of k.fields[e][c]) accumulate(sum, key, mul(I(w), v));
      }
      terms += sum.size;
      return sum;
    }),
  );
  const guaranteed = axes.map((c) =>
    Math.max(0, kernels.reduce((s, k, i) => add(s, mul(I(weights[i][c]), I(k.guaranteed[c]))), zero)[0]),
  );
  return evaluable(fields, first.axis, domain, first.origin, terms, first.continued, guaranteed);
}

// First-order Taylor models on one physical input box. Remainders enclose
// the whole box. A coefficient always refers to the same normalized input.
export function affineTransport(dim, work) {
  const eps = 32 * Number.EPSILON;
  const record = (c, g, e) => ({ c, g, e, r: e + g.reduce((n, x) => n + Math.abs(x), 0) });
  const constant = (c) => record(c, Array(dim).fill(0), 0);
  function variable(range, k) {
    const x = constant((range[0] + range[1]) / 2);
    x.g[k] = (range[1] - range[0]) / 2;
    x.e = eps * (1 + Math.abs(x.c) + x.g[k]);
    x.r = x.g[k] + x.e;
    return x;
  }
  function times(a, k) {
    work.linear++;
    return record(
      a.c * k,
      a.g.map((x) => x * k),
      Math.abs(k) * a.e + eps * (1 + Math.abs(k) * (Math.abs(a.c) + a.r)),
    );
  }
  function plus(a, b) {
    work.linear++;
    return record(
      a.c + b.c,
      a.g.map((x, k) => x + b.g[k]),
      a.e + b.e + eps * (1 + Math.abs(a.c) + a.r + Math.abs(b.c) + b.r),
    );
  }
  function mul(a, b) {
    work.products++;
    const e = Math.abs(a.c) * b.e + Math.abs(b.c) * a.e + a.r * b.r;
    return record(
      a.c * b.c,
      a.g.map((x, j) => x * b.c + a.c * b.g[j]),
      e + eps * (1 + (Math.abs(a.c) + a.r) * (Math.abs(b.c) + b.r)),
    );
  }
  function unary(a, c, d, curvature) {
    work.unary++;
    if (!Number.isFinite(curvature) || !Number.isFinite(c + d))
      throw new RangeError('singular Taylor operand');
    return record(
      c,
      a.g.map((x) => d * x),
      Math.abs(d) * a.e + (curvature * a.r * a.r) / 2 + eps * (1 + Math.abs(c) + Math.abs(d) * a.r),
    );
  }
  function sqrt(a) {
    const lo = a.c - a.r;
    if (!(lo > 0)) throw new RangeError('square root crosses zero');
    const c = Math.sqrt(a.c);
    return unary(a, c, 0.5 / c, 0.25 / (lo * Math.sqrt(lo)));
  }
  function inv(a) {
    const m = Math.abs(a.c) - a.r;
    if (!(m > 0)) throw new RangeError('denominator crosses zero');
    return unary(a, 1 / a.c, -1 / (a.c * a.c), 2 / m ** 3);
  }
  function asin(a) {
    const m = Math.abs(a.c) + a.r;
    if (m >= 1) throw new RangeError('critical incidence');
    return unary(a, Math.asin(a.c), 1 / Math.sqrt(1 - a.c * a.c), m / (1 - m * m) ** 1.5);
  }
  const sin = (a) => unary(a, Math.sin(a.c), Math.cos(a.c), 1),
    cos = (a) => unary(a, Math.cos(a.c), -Math.sin(a.c), 1);
  const sub = (a, b) => plus(a, times(b, -1)),
    div = (a, b) => mul(a, inv(b));
  const dot = (v, w) => v.reduce((sum, a, k) => plus(sum, times(a, w[k])), constant(0));
  return {
    constant,
    variable,
    times,
    plus,
    mul,
    sqrt,
    inv,
    asin,
    sin,
    cos,
    sub,
    div,
    dot,
    range: (a) => [a.c - a.r, a.c + a.r],
  };
}

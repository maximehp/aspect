// Polynomial arithmetic on the full unit box. The l1 coefficient norm
// bounds a polynomial everywhere there. Discarded monomials and unary
// series tails go into the same uniform remainder.
const layouts = new Map();
function monomialLayout(degree, variables) {
  const codes = new Map(),
    powers = [],
    orders = [];
  function insert(p, k, left) {
    if (k === variables) {
      const i = powers.length;
      codes.set(p.join(','), i);
      powers.push(p.slice());
      orders.push(p.reduce((a, b) => a + b, 0));
      return;
    }
    for (let j = 0; j <= left; j++) {
      p[k] = j;
      insert(p, k + 1, left - j);
    }
  }
  insert([], 0, degree);
  // Retain only products that can contribute to a coefficient at this degree.
  const product = powers.map((p, i) => {
    const pairs = [];
    for (const [j, q] of powers.entries())
      if (orders[i] + orders[j] <= degree) pairs.push(j, codes.get(q.map((v, k) => v + p[k]).join(',')));
    return Uint16Array.from(pairs);
  });
  return { powers, orders, codes, product };
}
export function sourceMoments(degree = 3, variables = 5) {
  if (
    !Number.isInteger(degree) ||
    degree < 1 ||
    degree > (variables === 1 ? 16 : 5) ||
    !Number.isInteger(variables) ||
    variables < 1 ||
    variables > 5
  )
    throw RangeError('unsupported moment order');
  const key = degree + '/' + variables;
  const cached = layouts.has(key);
  if (!cached) layouts.set(key, monomialLayout(degree, variables));
  const { powers, orders, codes, product } = layouts.get(key);
  const stats = {
    products: 0,
    coefficientProducts: 0,
    remainderProducts: 0,
    normAdds: 0,
    layoutBuilt: !cached,
    layoutProductBytes: product.reduce((n, v) => n + v.byteLength, 0),
  };
  const norm = (c) => c.reduce((s, x) => s + Math.abs(x), 0),
    e = Number.EPSILON;
  function finish(c, error, scale, ops = 2) {
    return { c, error: error * (1 + 16 * e) + (1e-300 + scale) * (ops + 16) * e, norm: norm(c) };
  }
  function constant(x) {
    const c = new Float64Array(powers.length);
    c[0] = x;
    return { c, error: 0, norm: Math.abs(x) };
  }
  function variable(i) {
    const p = Array(variables).fill(0);
    p[i] = 1;
    const x = constant(0);
    x.c[codes.get(p.join(','))] = 1;
    x.norm = 1;
    return x;
  }
  function add(a, b) {
    return finish(
      a.c.map((x, i) => x + b.c[i]),
      a.error + b.error,
      a.norm + b.norm,
    );
  }
  function scale(a, b) {
    return finish(
      a.c.map((x) => x * b),
      a.error * Math.abs(b),
      a.norm * Math.abs(b),
    );
  }
  function mul(a, b) {
    const c = new Float64Array(powers.length);
    let tail = 0;
    stats.products++;
    const am = new Float64Array(degree + 1),
      bm = new Float64Array(degree + 1);
    for (let i = 0; i < powers.length; i++) {
      const ai = a.c[i],
        bi = b.c[i],
        d = orders[i];
      if (bi) {
        bm[d] += Math.abs(bi);
        stats.normAdds++;
      }
      if (!ai) continue;
      am[d] += Math.abs(ai);
      stats.normAdds++;
      const pairs = product[i];
      for (let j = 0; j < pairs.length; j += 2) {
        const coeff = b.c[pairs[j]];
        if (!coeff) continue;
        c[pairs[j + 1]] += ai * coeff;
        stats.coefficientProducts++;
      }
    }
    // All discarded terms have degree > degree. Their full absolute sum
    // factors into products of homogeneous l1 norms before any expansion.
    let highB = 0;
    for (let i = 1; i <= degree; i++) {
      highB += bm[degree + 1 - i];
      stats.normAdds++;
      if (am[i] && highB) {
        tail += am[i] * highB;
        stats.remainderProducts++;
      }
    }
    return finish(
      c,
      tail + a.error * (b.norm + b.error) + b.error * a.norm,
      a.norm * b.norm + tail,
      powers.length ** 2,
    );
  }
  function series(a, exponent) {
    const v = a.c[0],
      exp = exponent === 'exp';
    if (!exp && !(v > 0)) throw RangeError('positive expansion required');
    const z = scale(add(a, constant(-v)), exp ? 1 : 1 / v),
      q = (z.norm + z.error) * (1 + 16 * e);
    if (!(q < (exp ? 4 : 1))) throw RangeError('source domain too wide for smooth expansion');
    let sum = constant(1),
      term = sum,
      b = 1;
    for (let i = 1; i <= degree; i++) {
      term = mul(term, z);
      b *= exp ? 1 / i : (exponent - i + 1) / i;
      sum = add(sum, scale(term, b));
    }
    let tail = q ** (degree + 1);
    if (exp) {
      for (let i = 2; i <= degree + 1; i++) tail /= i;
      tail *= Math.exp(q);
    } else tail *= Math.abs((b * (exponent - degree)) / (degree + 1)) / (1 - q);
    sum.error += tail * (1 + 32 * e);
    return scale(sum, exp ? Math.exp(v) : v ** exponent);
  }
  return { constant, variable, add, scale, mul, series, powers, stats };
}

// Integrals on [0,1]^2 cut by c + a u + b v >= 0. Integrate along
// two axes using exact polynomial antiderivatives; only the two physical
// intersections with v=0 and v=1 can change the formula.
export function clippedMoments(c, a, b, order) {
  const swap = Math.abs(a) > Math.abs(b);
  if (swap) [a, b] = [b, a];
  const out = Array.from({ length: order + 1 }, () => new Float64Array(order + 1));
  const put = (i, j, x) => {
    if (swap) out[j][i] += x;
    else out[i][j] += x;
  };
  const cuts = [0, 1];
  if (a) for (const x of [-c / a, -(c + b) / a]) if (x > 0 && x < 1) cuts.push(x);
  cuts.sort((a, b) => a - b);
  function choose(n, k) {
    let v = 1;
    for (let j = 1; j <= k; j++) v = (v * (n + 1 - j)) / j;
    return v;
  }
  for (let i = 0; i + 1 < cuts.length; i++) {
    const l = cuts[i],
      h = cuts[i + 1],
      w = h - l,
      m = (h + l) / 2,
      bot = c + a * m,
      top = bot + b;
    if (!(w > 0) || Math.max(bot, top) < 0) continue;
    const all = Math.min(bot, top) >= 0;
    const v = all ? 0 : -(c + a * l) / b,
      step = all ? 0 : (-a * w) / b;
    for (let p = 0; p <= order; p++)
      for (let q = 0; p + q <= order; q++) {
        let value = 0;
        for (let j = 0; j <= p; j++) {
          const coef = choose(p, j) * l ** (p - j) * w ** j;
          let under = 0;
          if (!all)
            for (let k = 0; k <= q + 1; k++)
              under += (choose(q + 1, k) * v ** (q + 1 - k) * step ** k) / (k + j + 1);
          value += coef * (all ? 1 / (j + 1) : b > 0 ? 1 / (j + 1) - under : under);
        }
        put(p, q, (w * value) / (q + 1));
      }
  }
  return out;
}

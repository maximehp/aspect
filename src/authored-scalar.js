// Decimal text is author input. A Number already denotes its IEEE-754 value.
// Preserve that distinction until a geometric predicate needs exact arithmetic.
const bits = new DataView(new ArrayBuffer(8));
function ratio(n, d = 1n) {
  if (d === 0n) throw RangeError('Zero denominator.');
  if (d < 0n) {
    n = -n;
    d = -d;
  }
  if (!n) return { n: 0n, d: 1n };
  if (d === 1n) return { n, d };
  // A binary coordinate and all sums and products of such coordinates
  // have power-of-two denominators. Their gcd is the smaller of the
  // denominator and the lowest set bit, also for negative numerators.
  if (!(d & (d - 1n))) {
    if (n & 1n) return { n, d };
    const bit = n & -n;
    const common = bit < d ? bit : d;
    return { n: n / common, d: d / common };
  }
  let a = n < 0n ? -n : n,
    b = d;
  while (b) {
    const t = a % b;
    a = b;
    b = t;
  }
  return { n: n / a, d: d / a };
}
export function exact(value) {
  if (typeof value === 'object' && value && typeof value.n === 'bigint' && typeof value.d === 'bigint')
    return ratio(value.n, value.d);
  if (typeof value === 'string') {
    const s = value.trim(),
      fraction = /^([+-]?\d+)\/(\d+)$/.exec(s);
    if (fraction) return ratio(BigInt(fraction[1]), BigInt(fraction[2]));
    const m = /^([+-]?)(\d*)(?:\.(\d*))?(?:[eE]([+-]?\d+))?$/.exec(s);
    if (!m || !(m[2] || m[3])) throw TypeError('Expected a decimal or rational dimension.');
    const power = Number(m[4] || 0) - (m[3]?.length || 0);
    if (!Number.isSafeInteger(power) || Math.abs(power) > 10000)
      throw RangeError('Decimal exponent outside supported range.');
    const n = BigInt((m[1] || '') + (m[2] || '') + (m[3] || ''));
    return power >= 0 ? ratio(n * 10n ** BigInt(power)) : ratio(n, 10n ** BigInt(-power));
  }
  if (!Number.isFinite(value)) throw TypeError('Expected a finite scalar.');
  if (Number.isSafeInteger(value)) return { n: BigInt(value), d: 1n };
  bits.setFloat64(0, value);
  const word = bits.getBigUint64(0),
    e = Number((word >> 52n) & 2047n);
  const n = (word >> 63n ? -1n : 1n) * ((word & ((1n << 52n) - 1n)) + (e ? 1n << 52n : 0n));
  const k = (e || 1) - 1075;
  return k >= 0 ? ratio(n << BigInt(k)) : ratio(n, 1n << BigInt(-k));
}
export const addQ = (a, b) => ratio(a.n * b.d + b.n * a.d, a.d * b.d);
export const subQ = (a, b) => ratio(a.n * b.d - b.n * a.d, a.d * b.d);
export const mulQ = (a, b) => ratio(a.n * b.n, a.d * b.d);
export function approximate(q) {
  if (!q.n) return 0;
  const a = q.n < 0n ? -q.n : q.n;
  const k = Math.max(0, a.toString(2).length - 54),
    j = Math.max(0, q.d.toString(2).length - 54);
  return (((q.n < 0n ? -1 : 1) * Number(a >> BigInt(k))) / Number(q.d >> BigInt(j))) * 2 ** (k - j);
}

export function scalarValue(value) {
  if (typeof value === 'number') return value;
  const q = exact(value);
  return typeof value === 'string' && !value.includes('/') ? Number(value) : approximate(q);
}

export const divQ = (a, b) => ratio(a.n * b.d, a.d * b.n);
export const absQ = (a) => (a.n < 0n ? { n: -a.n, d: a.d } : a);
export const dotQ = (a, b) => a.reduce((z, v, k) => addQ(z, mulQ(v, b[k])), exact(0));
export const crossQ = (a, b) =>
  [0, 1, 2].map((k) => subQ(mulQ(a[(k + 1) % 3], b[(k + 2) % 3]), mulQ(a[(k + 2) % 3], b[(k + 1) % 3])));

// Correctly round a rational result once, including the binary64 subnormal range.
export function roundedNumber(q) {
  if (!q.n) return 0;
  if (q.n < 0n) return -roundedNumber({ n: -q.n, d: q.d });
  let exponent = q.n.toString(2).length - q.d.toString(2).length;
  if (exponent >= 0 ? q.n < q.d << BigInt(exponent) : q.n << BigInt(-exponent) < q.d) exponent--;
  const power = Math.max(-1074, exponent - 52);
  const a = power < 0 ? q.n << BigInt(-power) : q.n,
    b = power > 0 ? q.d << BigInt(power) : q.d;
  let m = a / b;
  const twice = 2n * (a - m * b);
  if (twice > b || (twice === b && m & 1n)) m++;
  return Number(m) * 2 ** power;
}

export function integerRoot(n) {
  if (n < 2n) return n;
  let x = 1n << BigInt(Math.ceil(n.toString(2).length / 2));
  for (;;) {
    const y = (x + n / x) >> 1n;
    if (y >= x) return x;
    x = y;
  }
}
// Round the square root of a nonnegative rational by comparing its square
// with the exact midpoint between two adjacent output values.
export function roundedRoot(q) {
  if (q.n < 0n) throw RangeError('Negative squared magnitude');
  if (!q.n) return 0;
  let exponent = q.n.toString(2).length - q.d.toString(2).length;
  if (exponent >= 0 ? q.n < q.d << BigInt(exponent) : q.n << BigInt(-exponent) < q.d) exponent--;
  const step = Math.max(-1074, Math.floor(exponent / 2) - 52);
  const a = step < 0 ? q.n << BigInt(-2 * step) : q.n,
    b = step > 0 ? q.d << BigInt(2 * step) : q.d;
  let m = integerRoot(a / b);
  const middle = (2n * m + 1n) ** 2n * b;
  if (4n * a > middle || (4n * a === middle && m & 1n)) m++;
  return Number(m) * 2 ** step;
}

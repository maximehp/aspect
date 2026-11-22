// Outward scalar evaluation of a known nonnegative elementary expression.
// Refinement changes arithmetic precision only. No spatial data or optical
// integral is reconstructed. Each atan includes its full alternating tail.
import { roundedNumber, integerRoot as root } from './authored-scalar.js';
const floor = (a, b) => (a >= 0n ? a / b : -((-a + b - 1n) / b));
const ceil = (a, b) => -floor(-a, b);
const min = (a) => a.reduce((x, y) => (x < y ? x : y));
const max = (a) => a.reduce((x, y) => (x > y ? x : y));
const add = (a, b) => [a[0] + b[0], a[1] + b[1]];
const neg = (a) => [-a[1], -a[0]];
const sub = (a, b) => add(a, neg(b));
const piCache = new Map();
export function roundedPositive(expression) {
  for (let b = 80n; ; b *= 2n) {
    const S = 1n << b,
      one = [S, S],
      from = (q) => [floor(q.n * S, q.d), ceil(q.n * S, q.d)];
    const times = (a, b) => {
      const v = a.flatMap((x) => b.map((y) => x * y));
      return [floor(min(v), S), ceil(max(v), S)];
    };
    const smaller = (a, n) => [floor(a[0], n), ceil(a[1], n)];
    const ratio = (a, b) => [floor(a[0] * S, b[1]), ceil(a[1] * S, b[0])];
    const sqrt = (a) => {
      const l = root(a[0] * S),
        h = root(a[1] * S);
      return [l, h * h === a[1] * S ? h : h + 1n];
    };
    // Alternating atan series at argument <= 1/2, with an explicit
    // next-term enclosure. It is scalar arithmetic on a known function.
    function atan(u) {
      const z = times(u, u);
      let power = u,
        result = u;
      for (let k = 1n; ; k++) {
        power = times(power, z);
        const term = smaller(power, 2n * k + 1n);
        if (term[1] <= 1n)
          return k % 2n ? [result[0] - term[1], result[1]] : [result[0], result[1] + term[1]];
        result = k % 2n ? sub(result, term) : add(result, term);
      }
    }
    if (!piCache.has(b)) {
      const a = atan(smaller(one, 5n)),
        c = atan(smaller(one, 239n));
      piCache.set(b, [16n * a[0] - 4n * c[1], 16n * a[1] - 4n * c[0]]);
    }
    const pi = piCache.get(b);
    function acute(y, x) {
      if (!x[1]) return smaller(pi, 2n);
      // The exact arguments are nonnegative. Use the half-angle identity
      // with the larger coordinate in the denominator.
      const swap = y[1] > x[1],
        a = swap ? x : y,
        d = swap ? y : x;
      const u = ratio(a, add(d, sqrt(add(times(a, a), times(d, d)))));
      const theta = atan(u).map((v) => 2n * v);
      return swap ? sub(smaller(pi, 2n), theta) : theta;
    }
    const range = expression({ from, sqrt, times, ratio, acute, pi, add, sub, one });
    if (!range || range[0] < 0n) continue;
    const lo = roundedNumber({ n: range[0], d: S }),
      hi = roundedNumber({ n: range[1], d: S });
    if (lo === hi) return lo;
  }
}

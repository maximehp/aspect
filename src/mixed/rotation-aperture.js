// Discounted occupancy of a physical arc by a real rotation. Dyadic
// endpoints bound monotone lifted floors, including after unbounded drift.
// Euclidean induction substitutes whole crossing words for single symbols.
import { interval as I, add, mul, div } from '../elementary-interval.js';

export const scale = 2 ** 52;
const period = BigInt(scale);
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const identity = { sum: I(0), next: I(1) };
const turns = (ticks) => mul(I(Number(ticks) / scale), I(1));
function compose(a, b) {
  if (a === identity) return b;
  if (b === identity) return a;
  const result = { sum: add(a.sum, mul(a.next, b.sum)), next: mul(a.next, b.next) };
  if (a.first) {
    // Unwrapped displacement relative to the beginning of each block.
    // Translation of its first two moments is exact before rounding.
    const shift = turns(a.shift);
    result.shift = a.shift + b.shift;
    result.first = add(a.first, mul(a.next, add(b.first, mul(shift, b.sum))));
    const translated = add(b.second, mul(shift, add(mul(I(2), b.first), mul(shift, b.sum))));
    result.second = add(a.second, mul(a.next, translated));
  }
  return result;
}
function repeat(word, n, join = compose, empty = identity) {
  let result = empty;
  while (n > 0n) {
    if (n & 1n) result = join(result, word);
    n >>= 1n;
    if (n) word = join(word, word);
  }
  return result;
}
export function split(x, m) {
  const r = ((x % m) + m) % m;
  return [(x - r) / m, r];
}
// A Euclidean quotient fixes both replacement symbols for *all*
// starting phases. Only the first run and the next offset depend on b.
// Keep the substitution chain with the orbit. Its storage depends on
// the continued fraction, independently of how many openings read it.
export function orbitWords(bank, kind, turn, q) {
  if (!bank) return;
  const key = kind + ':' + turn + ':' + q[0] + ':' + q[1];
  let root = bank.get(key);
  if (!root) {
    root = {};
    bank.set(key, root);
  }
  return root;
}
function runs(m, p, zero, one, empty, join) {
  const powers = [zero];
  function crossing(count) {
    if (!count) return one;
    let word = empty;
    for (let j = 0; count; j++, count >>= 1n) {
      if (j === powers.length) powers.push(join(powers[j - 1], powers[j - 1]));
      if (count & 1n) word = join(word, powers[j]);
    }
    return join(word, one);
  }
  const full = m / p - 1n;
  let short;
  function start(count) {
    return count === full ? (short ??= crossing(count)) : crossing(count);
  }
  return { start, full, zero };
}
export function crossingWord(m, b, p, zero, one, empty, join, finished, root) {
  // At each substitution the new offset is reflected with slope -1.
  // Pull its complete remainder interval back to the original phase.
  // Intersect at every level because the first quotient may be partial.
  // One such interval suffices for reuse, independently of query count.
  const last = root?.last;
  if (last && last.lo <= b && b <= last.hi) return last.word;
  let node = root ?? {};
  const origin = b;
  let lo = 0n,
    hi = m - 1n,
    reversed = false;
  let prefix = empty;
  while (p) {
    const level = (node.level ??= runs(m, p, zero, one, empty, join));
    const reflected = m - b - 1n;
    const count = reflected / p;
    b = reflected - count * p;
    if (root) {
      const left = origin - (reversed ? b : p - 1n - b);
      const right = left + p - 1n;
      if (left > lo) lo = left;
      if (right < hi) hi = right;
      reversed = !reversed;
    }
    prefix = join(prefix, level.start(count));
    if (finished(prefix)) {
      const word = { prefix };
      if (root) root.last = { lo, hi, word };
      return word;
    }
    zero = level.start(level.full);
    one = level.long ??= join(level.zero, zero);
    node = node.next ??= {};
    [m, p] = [p, m % p];
  }
  const word = { prefix, cycle: zero };
  if (root) root.last = { lo, hi, word };
  return word;
}
// (1-q) sum q^j floor((b+j*p)/m). The differences of consecutive
// floors form a binary word after removing whole turns. Following its
// first crossing, gaps have lengths floor(m/p) plus a smaller such word.
export function floorMean(offset, step, q, primitive = false, bank) {
  const [base, start] = split(offset, period),
    [whole, turn] = split(step, period);
  let zero = { sum: I(0), next: q },
    one = { sum: I(1), next: q };
  if (primitive) {
    zero = { sum: I(1), next: q, shift: turn, first: I(0), second: I(0) };
    one = { ...zero, shift: turn - period };
  }
  const { prefix, cycle: tail } = crossingWord(
    period,
    start,
    turn,
    zero,
    one,
    identity,
    compose,
    (word) => word.next[1] <= Number.EPSILON,
    orbitWords(bank, primitive ? 'primitive' : 'count', turn, q),
  );
  // Enclose the full continuation below binary64 spacing at one.
  if (!tail) {
    if (primitive) return periodicMean(prefix, start, q, [0, prefix.next[1] / 8 + Number.MIN_VALUE]);
    const loss = sub(I(1), q);
    if (loss[0] <= 0) return;
    const remainder = div([0, prefix.next[1]], loss);
    const drift = whole ? div(I(Number(whole)), loss) : I(0);
    return add(turns(base * period), mul(q, add(drift, add(prefix.sum, remainder))));
  }
  zero = tail;
  const loss = sub(I(1), zero.next);
  if (!(loss[0] > 0)) return;
  if (primitive) {
    // The final word returns to the same fractional phase. Its normalized
    // law repeats exactly, including the zero-turn degenerate orbit.
    if (zero.shift !== 0n) return;
    const cycle = {
      sum: div(zero.sum, loss),
      next: I(0),
      shift: 0n,
      first: div(zero.first, loss),
      second: div(zero.second, loss),
    };
    return periodicMean(compose(prefix, cycle), start, q, I(0));
  }
  const crossings = add(prefix.sum, mul(prefix.next, div(zero.sum, loss)));
  const drift = whole ? div(I(Number(whole)), sub(I(1), q)) : I(0);
  return add(turns(base * period), mul(q, add(drift, crossings)));
}

// F(x), the primitive of floor(x), is (x²-x)/2 + P(x), where
// P(x)=frac(x)(1-frac(x))/2. Only bounded P survives a mixed difference.
function periodicMean(word, start, q, remainder) {
  const x = turns(start);
  const constant = mul(mul(x, sub(I(1), x)), word.sum);
  const linear = mul(sub(I(1), mul(I(2), x)), word.first);
  const sum = sub(add(constant, linear), word.second);
  return add(mul(mul(I(0.5), sub(I(1), q)), sum), remainder);
}

// The circular overlap of two arcs is 1-Lipschitz under translation.
// Unlike a point observation it tolerates step drift with cost E[j]|dt|.
// Coupling two geometric stopping times by shared uniform decisions
// bounds their mismatch by |dq|/(1-min(q,q')). Charge both errors.
export function rotationOverlap(turn, [lo, hi], [a, b], discount, bank) {
  const source = sub(I(hi), I(lo)),
    target = sub(I(b), I(a));
  const limit = Math.min(1, target[1], source[1]);
  if (!(hi > lo && b > a)) return I(0);
  if (lo === 0 && hi === 1) return target;
  if (a === 0 && b === 1) return source;
  if (!(discount[0] >= 0 && discount[1] < 1)) return [0, limit];
  const q = I((discount[0] + discount[1]) / 2),
    loss = sub(I(1), q);
  if (loss[0] <= 0) return [0, limit];
  const ticks = (x) => BigInt(Math.round(x * scale));
  const step = ticks((turn[0] + turn[1]) / 2);
  const distance = (x) => Math.max(-x[0], x[1]);
  const drift = mul(div(q, loss), I(distance(sub(turn, turns(step)))));
  const mismatch = mul(I(limit), div(I(distance(sub(discount, q))), loss));
  // Each of four rounded endpoints moves at most half a tick.
  const error = add(I(2 / scale), add(drift, mismatch))[1];
  const P = (x, y) => floorMean(ticks(x) - ticks(y), step, q, true, bank);
  const corners = [P(b, lo), P(a, lo), P(b, hi), P(a, hi)];
  if (!corners.every(Boolean)) return [0, limit];
  const [u, v, w, z] = corners;
  const mixed = add(mul(source, target), add(sub(u, v), sub(z, w)));
  // The product above uses original widths. Bound the product change as
  // well as the symmetric difference of the two rounded arcs.
  const padding = add(I(error), I(2 / scale))[1];
  const bound = add(mixed, [-padding, padding]);
  const result = [Math.max(0, bound[0]), Math.min(limit, bound[1])];
  if (error < limit) return result;
  // Over a wide family of steps the narrower opening may still lie
  // wholly inside the other one. Charge complete containment and any
  // overlap by their respective displacement windows.
  const x = sub(I(lo), I(a)),
    y = sub(I(hi), I(b));
  const inside = rotationAperture(turn, Math.min(x[1], y[1]), Math.max(x[0], y[0]), discount, bank);
  const touches = rotationAperture(turn, sub(I(lo), I(b))[0], sub(I(hi), I(a))[1], discount, bank);
  return [
    Math.max(result[0], mul(I(Math.min(source[0], target[0])), inside)[0]),
    Math.min(result[1], mul(I(limit), touches)[1]),
  ];
}

// Phase starts at zero. The lifted arc [lo,hi) may cross the seam.
// For uncertain discounts bound the unnormalized positive sum first.
export function rotationAperture(turn, lo, hi, discount, bank) {
  if (!(discount[0] >= 0 && discount[1] < 1 && discount[0] <= discount[1])) return [0, 1];
  if (hi <= lo) return I(0);
  if (hi - lo >= 1 && sub(I(hi), I(lo))[0] >= 1) return I(1);
  const bound = (e) => {
    const round = e ? Math.ceil : Math.floor,
      other = e ? Math.floor : Math.ceil;
    const q = I(discount[e]);
    const left = floorMean(BigInt(round(-lo * scale)), BigInt(round(turn[e] * scale)), q, false, bank);
    const right = floorMean(BigInt(other(-hi * scale)), BigInt(other(turn[1 - e] * scale)), q, false, bank);
    if (!left || !right) return e;
    const ratio = discount[0] === discount[1] ? I(1) : div(sub(I(1), I(discount[1 - e])), sub(I(1), q));
    if (!Number.isFinite(ratio[1])) return e;
    return Math.min(1, Math.max(0, mul(sub(left, right), ratio)[e]));
  };
  return [bound(0), bound(1)];
}

// For two drifting endpoints x and y, each integer strictly between
// them certifies a crossing. Its distance to the nearer end summed over
// those integers is F(x)+F(y)-2F((x+y)/2). Split only at the possible
// exchange of endpoint order. Both directed comparisons then shrink
// the true interval, including at exact resonances.
export function rotationSweep(left, right, discount) {
  const q = I(discount),
    loss = sub(I(1), q);
  if (!(discount >= 0 && loss[0] > 0)) return;
  const mean = div(q, loss),
    variance = div(q, mul(loss, loss));
  const square = (x) => mul(x, x);
  const positive = (x) => (Number.isFinite(x) ? Math.max(0, x) : 0);
  const upper = (x) => Math.max(-x[0], x[1]);
  const countUpper = add(
    I(1),
    add(I(upper(sub(left.start, right.start))), mul(mean, I(upper(sub(left.step, right.step))))),
  )[1];
  // Keep one spare bit so that the midpoint remains exactly representable.
  const low = (x) => 2n * (BigInt(Math.floor(x[0] * (scale / 2))) - 1n);
  const high = (x) => 2n * (BigInt(Math.ceil(x[1] * (scale / 2))) + 1n);
  function directed(x, y) {
    const a = low(x.start),
      b = high(y.start),
      p = low(x.step),
      r = high(y.step);
    const gap = a - b,
      slope = p - r;
    if (gap <= 0n && slope <= 0n) return [0, 0];
    function tail(j) {
      const factor = j ? repeat({ sum: I(0), next: q }, j).next : I(1);
      const u = a + j * p,
        v = b + j * r;
      const countX = floorMean(u, p, q),
        countY = floorMean(v, r, q);
      const X = floorMean(u, p, q, true),
        Y = floorMean(v, r, q, true),
        M = floorMean((u + v) / 2n, (p + r) / 2n, q, true);
      if (![countX, countY, X, Y, M].every(Boolean)) return;
      const drift = turns(slope),
        distance = add(turns(u - v), mul(mean, drift));
      const quadratic = mul(I(0.25), add(square(distance), mul(variance, square(drift))));
      const triangle = add(quadratic, sub(add(X, Y), mul(I(2), M)));
      return [mul(factor, sub(countX, countY)), mul(factor, triangle)];
    }
    const start = tail(gap > 0n ? 0n : -gap / slope + 1n);
    const end = slope < 0n ? tail((gap - slope - 1n) / -slope) : [I(0), I(0)];
    if (!start || !end) return [0, 0];
    return start.map((x, i) => positive(sub(x, end[i])[0]));
  }
  const forward = directed(left, right),
    reverse = directed(right, left);
  const [count, depth] = forward.map((x, i) => positive(add(I(x), I(reverse[i]))[0]));
  return { count, depth, countUpper };
}

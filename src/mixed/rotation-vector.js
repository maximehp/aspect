// First direction moment of the actual admitted measure. Visibility stays
// discontinuous. Only the physical direction vector rotates linearly.
import { interval as I, add, mul, div, pi } from '../elementary-interval.js';
import {
  crossingWord,
  orbitWords,
  floorMean,
  rotationAperture,
  rotationOverlap,
  scale,
  split,
} from './rotation-aperture.js';
import { coordinates } from './phase-coordinates.js';
const period = BigInt(scale),
  zero = I(0),
  one = I(1),
  tau = mul(I(2), pi);
const neg = (x) => [-x[1], -x[0]],
  sub = (a, b) => add(a, neg(b)),
  far = (x) => Math.max(-x[0], x[1]);
const origin = [zero, zero],
  unit = [one, zero];
const plus = (a, b) => a.map((x, i) => add(x, b[i])),
  minus = (a, b) => a.map((x, i) => sub(x, b[i]));
const times = (a, b) => a.map((x) => mul(x, b));
const product = ([a, b], [c, d]) => [sub(mul(a, c), mul(b, d)), add(mul(a, d), mul(b, c))];
function quotient(a, [x, y]) {
  const d = add(mul(x, x), mul(y, y));
  if (!(d[0] > 0)) return;
  return product(a, [x, neg(y)]).map((v) => div(v, d));
}
const ticks = (x) => BigInt(Math.round(x * scale));
const turns = (n) => Number(n) / scale;
function direction(n) {
  const r = split(n, period)[1];
  if (!(r % (period / 4n)))
    return [unit, [zero, one], [I(-1), zero], [zero, I(-1)]][Number((4n * r) / period)];
  const t = turns(r);
  return coordinates([t, t]);
}
const empty = { sum: origin, next: unit, weight: one };
function join(a, b) {
  if (a === empty) return b;
  if (b === empty) return a;
  const weight = mul(a.weight, b.weight);
  return {
    sum: plus(a.sum, product(a.next, b.sum)),
    next: product(a.next, b.next).map(([l, h]) => [Math.max(-weight[1], l), Math.min(weight[1], h)]),
    weight,
  };
}
// Normalized geometric expectation of exp(i*tau*j*step) times a
// lifted floor. First differences are a constant plus the crossing word.
function lifted(offset, step, q, z, bank) {
  const [base, start] = split(offset, period),
    [whole, turn] = split(step, period);
  const symbol = { sum: origin, next: z, weight: q };
  const { prefix, cycle } = crossingWord(
    period,
    start,
    turn,
    symbol,
    { ...symbol, sum: unit },
    empty,
    join,
    (w) => w.weight[1] <= Number.EPSILON,
    orbitWords(bank, 'vector', turn, q),
  );
  const loss = sub(one, q),
    den = minus(unit, z);
  let crossings = prefix.sum;
  if (cycle) {
    const tail = quotient(cycle.sum, minus(unit, cycle.next));
    if (!tail) return;
    crossings = plus(crossings, product(prefix.next, tail));
  } else {
    const error = div(prefix.weight, loss)[1];
    crossings = crossings.map((x) => add(x, [-error, error]));
  }
  const drift = quotient([I(Number(whole)), zero], den);
  if (!drift) return;
  return quotient(times(plus([I(Number(base)), zero], product(z, plus(drift, crossings))), loss), den);
}
function selected(step, l, h, q, bank) {
  if (l >= h) return origin;
  const z = times(direction(step), q);
  if (h - l === period) return quotient([sub(one, q), zero], minus(unit, z));
  const a = lifted(-l, step, q, z, bank),
    b = lifted(-h, step, q, z, bank);
  return a && b && minus(a, b);
}
function centre(turn, discount) {
  if (!(discount[0] >= 0 && discount[1] < 1)) return;
  const step = ticks((turn[0] + turn[1]) / 2),
    q = I((discount[0] + discount[1]) / 2),
    loss = sub(one, q);
  if (!(loss[0] > 0)) return;
  const drift = mul(div(q, loss), I(far(sub(turn, I(turns(step))))));
  const mismatch = div(I(far(sub(discount, q))), loss);
  return { step, q, drift, mismatch };
}
function bounded(mass, value, error) {
  const cap = mass[1],
    fallback = [-cap, cap];
  const vector = [0, 1].map((i) => {
    if (!value) return fallback;
    const [l, h] = add(value[i], [-error, error]);
    return l <= h && l <= cap && h >= -cap ? [Math.max(-cap, l), Math.min(cap, h)] : fallback;
  });
  return { mass, cos: vector[0], sin: vector[1] };
}
export function rotationVector(turn, [l, h], discount, bank) {
  const mass = rotationAperture(turn, l, h, discount, bank),
    c = centre(turn, discount);
  if (!mass[1] || !c || h - l > 1) return bounded(mass);
  const { step, q, drift, mismatch } = c;
  // A point can change membership even at arbitrarily small drift.
  // Charge every possible lifted crossing at either end, including ties.
  let error = add(mul(tau, drift), mul(I(2), mismatch));
  for (const x of [l, h]) {
    const a = floorMean(BigInt(Math.floor(-x * scale)), BigInt(Math.floor(turn[0] * scale)), q, false, bank);
    const b = floorMean(BigInt(Math.ceil(-x * scale)), BigInt(Math.ceil(turn[1] * scale)), q, false, bank);
    if (!a || !b) return bounded(mass);
    error = add(error, sub(b, a));
  }
  return bounded(mass, selected(step, ticks(l), ticks(h), q, bank), error[1]);
}
// Integrate the source direction over source intersect (target+j*turn).
// Integration by parts leaves two endpoint occupations and two jumps.
// Use left limits at both endpoints and half-open ownership of jumps.
export function rotationVectorOverlap(turn, source, target, discount, bank) {
  const mass = rotationOverlap(turn, source, target, discount, bank),
    c = centre(turn, discount);
  if (!mass[1] || !c) return bounded(mass);
  const { step, q, drift, mismatch } = c;
  const [l, h] = source.map(ticks),
    [a, b] = target.map(ticks);
  const exact = I(turns(step));
  const end = (x) => times(direction(x), rotationAperture(exact, turns(x - b), turns(x - a), q, bank));
  const jump = (x) => {
    const v = selected(step, l - x, h - x, q, bank);
    return v && product(direction(x), v);
  };
  const left = jump(a),
    right = jump(b);
  if (!left || !right) return bounded(mass);
  const [x, y] = minus(minus(end(h), end(l)), minus(left, right));
  const value = [div(y, tau), div(neg(x), tau)];
  // Moving a whole arc by d changes at most 2|d| of its measure.
  const error = add(I(2 / scale), mul(I(2), add(drift, mismatch)))[1];
  return bounded(mass, value, error);
}

// Separate independent sources before a nonlinear spatial comparison.
// Each comparison is valid at unit radiance. Scale only after all
// requested transfers. No spectrum may change the next physical cut.
import { interval as I, add, mul } from '../elementary-interval.js';
const roots = new WeakMap(),
  children = new WeakMap(),
  axes = [0, 1, 2];
const plus = (x, y, w) => (y && w ? Math.max(0, add(I(x), mul(I(y), I(w)))[0]) : x);
function child(f, args) {
  const [id, side, ranges, options] = args;
  const valid =
    Number.isInteger(id) &&
    (side === 1 || side === -1) &&
    (ranges === undefined ||
      (Array.isArray(ranges) &&
        ranges.length === 2 &&
        ranges.every((r) => Array.isArray(r) && r.length === 2 && r.every(Number.isFinite) && r[0] < r[1])));
  const key = valid && JSON.stringify([id, side, ranges, options?.contract === 'all' ? 'all' : !!options?.contract]);
  const old = valid && children.get(f);
  const prior = old && old.key === key && old.ref.deref();
  if (prior) return { f: prior, reused: true };
  const next = f.onto(...args);
  if (valid && next) children.set(f, { key, ref: new WeakRef(next) });
  return { f: next, reused: false };
}
function bind(rows) {
  if (!rows.length) return;
  return {
    count: rows.reduce((s, r) => s + r.f.count, 0),
    work: rows.flatMap(({ f, reused }) => (reused ? [] : (f.work ?? []))),
    reused: rows.every((r) => r.reused),
    lower(cell, counts) {
      const total = [0, 0, 0];
      for (const { f, weight } of rows) {
        const v = f.lower(cell, counts);
        if (!v) return;
        for (const c of axes) total[c] = plus(total[c], v[c], weight[c]);
      }
      return total;
    },
    onto(...args) {
      return bind(rows.map(({ f, weight }) => ({ ...child(f, args), weight })).filter((r) => r.f));
    },
  };
}
export function unitCrossing(crossing, target, landings, id, side, weights, flight) {
  if (!crossing) return;
  const groups = new Map();
  for (const row of landings) {
    if (!groups.has(row.i)) groups.set(row.i, []);
    groups.get(row.i).push(row);
  }
  const rows = [],
    work = { unitBuilds: 0, unitReuse: 0 };
  for (const [i, input] of groups) {
    const old = roots.get(input[0]);
    let f =
      old &&
      old.crossing === crossing &&
      old.target === target &&
      old.flight === flight &&
      old.id === id &&
      old.side === side &&
      old.input.length === input.length &&
      old.input.every((r, j) => r === input[j]) &&
      old.ref.deref();
    const reused = !!f;
    if (!f) {
      const unit = crossing.onto(target, input, id, side, { [i]: [1, 1, 1] });
      if (!unit) continue;
      work.unitBuilds++;
      for (const [key, v] of Object.entries(unit.work))
        if (typeof v === 'number') work[key] = (work[key] ?? 0) + v;
      f = { count: unit.count, lower: unit.lower, onto: (...args) => unit.onto(flight, ...args) };
      roots.set(input[0], { crossing, target, flight, id, side, input, ref: new WeakRef(f) });
    } else work.unitReuse++;
    rows.push({ f, weight: weights[i], reused });
  }
  const result = bind(rows);
  if (result) result.work = work;
  return result;
}

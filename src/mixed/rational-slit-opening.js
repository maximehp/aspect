// All vertical endpoint slopes have the form n/(X-p) at one material
// elevation. Their order changes only at exact linear crossings in X.
// Each open interval contributes signed even endpoint powers. Equal
// physical depths share their denominator before the receiver is read.
import { slitDepthAntiderivative } from './slit-depth-antiderivative.js';
import { exact, roundedNumber } from '../authored-scalar.js';
import { interval as I, add, mul, div } from '../elementary-interval.js';
const cmp = (a, b) => {
  const d = a.n * b.d - b.n * a.d;
  return d < 0n ? -1 : d > 0n ? 1 : 0;
};
const sub = (a, b) => add(a, [-b[1], -b[0]]);
export function rationalSlitOpening(range, window, holes) {
  if (range[0] >= range[1]) return;
  range = range.slice();
  const limits = range.map(exact),
    pool = new Map();
  function line([n, p]) {
    if (!Number.isFinite(n) || !Number.isFinite(p)) throw RangeError('Nonfinite optical boundary');
    n = Math.max(0, n);
    const key = n ? n + ',' + p : 'horizon';
    if (!pool.has(key)) pool.set(key, { id: pool.size, n, p, a: exact(n), b: exact(p) });
    return pool.get(key);
  }
  function unique(rows) {
    return [...new Set(rows.map(line))];
  }
  const frame = window.map(unique),
    masks = holes.map((r) => r.map(unique));
  if ([...pool.values()].some((v) => v.n && v.p >= range[0])) return;
  // Every constructed coefficient and pole is dyadic. Express them in
  // one integer unit so line comparisons require just cross products.
  const grid = [...limits, ...[...pool.values()].flatMap((v) => [v.a, v.b])].reduce(
    (d, q) => (d > q.d ? d : q.d),
    1n,
  );
  const integer = (q) => q.n * (grid / q.d);
  const ends = limits.map((q) => ({ n: integer(q), d: 1n }));
  const value = (v, X) => (v.N ? { n: v.N, d: X.n - v.P * X.d } : { n: 0n, d: 1n });
  // Numerators at a fixed X all omit its common denominator factor.
  for (const v of pool.values()) {
    v.N = integer(v.a);
    v.P = integer(v.b);
    v.ends = ends.map((X) => value(v, X));
  }
  const prune = (list, max) =>
    list.filter((v) => !list.some((b) => b !== v && v.ends.every((q, i) => max * cmp(q, b.ends[i]) < 0)));
  const pane = [prune(frame[0], 1), prune(frame[1], -1)];
  const bodies = masks.map(([l, h]) => [prune(l, -1), prune(h, 1)]);
  const candidates = [...new Set([...pane.flat(), ...bodies.flat(2)])];
  const cuts = ends.slice();
  for (let i = 0; i < candidates.length; i++)
    for (const b of candidates.slice(i + 1)) {
      const a = candidates[i];
      if (cmp(a.ends[0], b.ends[0]) * cmp(a.ends[1], b.ends[1]) >= 0) continue;
      const d = a.N - b.N,
        n = a.N * b.P - b.N * a.P;
      cuts.push(d > 0n ? { n, d } : { n: -n, d: -d });
    }
  cuts.sort(cmp);
  const knots = cuts.filter((q, i) => !i || cmp(cuts[i - 1], q) !== 0),
    programs = new Map(),
    pieces = [],
    groups = new Map();
  function compile(spans) {
    const key = spans.map(([a, b]) => a.id + ',' + b.id).join('|');
    if (programs.has(key)) return programs.get(key);
    const poles = new Map();
    for (const span of spans)
      for (const [i, v] of span.entries()) {
        if (!v.N) continue;
        if (!poles.has(v.p)) poles.set(v.p, []);
        poles.get(v.p).push({ id: v.id, N: i ? v.N : -v.N, sign: i ? 1n : -1n });
      }
    const list = [];
    for (const [p, terms] of poles) {
      const key = terms
        .sort((a, b) => a.id - b.id)
        .map((v) => Number(v.sign) * (v.id + 1))
        .join(',');
      if (!groups.has(key)) {
        const row = [2n, 4n, 6n].map((degree) =>
          I({ n: terms.reduce((v, t) => v + t.sign * t.N ** degree, 0n), d: degree * grid ** degree }),
        );
        groups.set(key, row);
      }
      list.push([p, groups.get(key)]);
    }
    const result = poleProgram(list);
    programs.set(key, result);
    return result;
  }
  for (let i = 1; i < knots.length; i++) {
    const left = knots[i - 1],
      right = knots[i];
    const mid = { n: left.n * right.d + right.n * left.d, d: 2n * left.d * right.d };
    const vs = new Map(candidates.map((v) => [v, value(v, mid)]));
    const order = (a, b) => cmp(vs.get(a), vs.get(b));
    const best = (list, sign) => list.reduce((a, b) => (sign * order(a, b) >= 0 ? a : b));
    const l = best(pane[0], 1),
      h = best(pane[1], -1),
      visible = [];
    const bare = compile(order(l, h) < 0 ? [[l, h]] : []);
    if (order(l, h) < 0) {
      const mask = bodies
        .map(([a, b]) => [best(a, -1), best(b, 1)])
        .filter(([a, b]) => order(a, b) < 0 && order(b, l) > 0 && order(a, h) < 0)
        .sort((a, b) => order(a[0], b[0]));
      let start = l;
      for (const [a, b] of mask) {
        if (order(a, start) > 0) visible.push([start, a]);
        if (order(b, start) > 0) start = b;
      }
      if (order(start, h) < 0) visible.push([start, h]);
    }
    const open = compile(visible),
      last = pieces.at(-1);
    if (!last || last.open !== open || last.bare !== bare || last.l !== l || last.h !== h) {
      const cut = { n: left.n, d: left.d * grid };
      pieces.push({ cut, at: roundedNumber(cut), open, bare, l, h });
    }
  }
  // Retain physical switches and coefficients. The exact comparison
  // grid, rejected lines and compilation maps are transient.
  for (const row of pieces) {
    row.l = { n: row.l.n, p: row.l.p };
    row.h = { n: row.h.n, p: row.h.p };
  }
  return preparedOpening(range, limits, pieces, {
    events: pieces.length,
    programs: programs.size,
    coefficients: 3 * groups.size,
    maxPoles: Math.max(...[...programs.values()].map((p) => p.terms)),
  });
}

function poleProgram(list) {
  return {
    terms: list.length,
    poles: list,
    read(X) {
      const total = [I(0), I(0), I(0)];
      for (const [p, row] of list) {
        const d = sub(X, I(p)),
          inv = div(I(1), mul(d, d));
        let radial = inv;
        for (let j = 0; j < 3; j++) {
          total[j] = add(total[j], mul(row[j], radial));
          radial = mul(radial, inv);
        }
      }
      return total.map((v) => [Math.max(0, v[0]), Math.max(0, v[1])]);
    },
  };
}

function preparedOpening(range, limits, pieces, counts) {
  const endpoint = (v, X) => (v.n ? div(I(v.n), sub(X, I(v.p))) : I(0));
  // Prefixes at physical ownership switches. Both arbitrary endpoints
  // of a finite donor interval share the intervening rational pieces.
  function depthPrimitive(work) {
    const origin = range[0] + (range[1] - range[0]) / 2,
      zero = () => Array.from({ length: 8 }, () => I(0));
    function segment(row, l, h) {
      const total = zero();
      if (cmp(l, h) >= 0) return total;
      for (const [pole, c] of row.open.poles) {
        work.poleEvaluations++;
        const v = slitDepthAntiderivative(pole, c, I(l), I(h), I(origin));
        if (!v) return;
        for (let i = 0; i < 8; i++) total[i] = add(total[i], v[i]);
      }
      return total;
    }
    let value = zero();
    const prefix = [value];
    for (let i = 0; i < pieces.length; i++) {
      const part = segment(pieces[i], pieces[i].cut, pieces[i + 1]?.cut ?? limits[1]);
      if (!part) return;
      value = value.map((q, k) => add(q, part[k]));
      prefix.push(value);
    }
    return {
      origin,
      at(x) {
        if (x <= range[0]) return prefix[0];
        if (x >= range[1]) return prefix.at(-1);
        const end = exact(x);
        let l = 0,
          h = pieces.length;
        while (l + 1 < h) {
          const m = Math.floor((l + h) / 2);
          if (cmp(pieces[m].cut, end) <= 0) l = m;
          else h = m;
        }
        const part = segment(pieces[l], pieces[l].cut, end);
        return part && prefix[l].map((q, k) => add(q, part[k]));
      },
    };
  }
  let momentKey;
  return {
    // Key only the operands of the zeroth through third depth integrals.
    // Equal interval coefficients enclose either source law. The exact
    // rational switch locations also have to agree.
    depthPrimitive,
    momentSignature: () =>
      (momentKey ??= JSON.stringify([
        range,
        pieces.map((row) => [
          row.cut.n.toString(),
          row.cut.d.toString(),
          row.open.poles.map(([p, c]) => [p, c[0], c[1]]),
        ]),
      ])),
    ...counts,
    integral(a, b, origin) {
      a = Math.max(a, range[0]);
      b = Math.min(b, range[1]);
      if (b <= a) return;
      const lo = exact(a),
        hi = exact(b),
        total = Array.from({ length: 8 }, () => I(0));
      let terms = 0;
      for (const [i, row] of pieces.entries()) {
        const next = pieces[i + 1]?.cut ?? limits[1];
        const l = cmp(row.cut, lo) > 0 ? row.cut : lo,
          h = cmp(next, hi) < 0 ? next : hi;
        if (cmp(l, h) >= 0) continue;
        const left = I(l),
          right = I(h);
        for (const [pole, c] of row.open.poles) {
          const addend = slitDepthAntiderivative(pole, c, left, right, origin);
          if (!addend) return;
          for (let k = 0; k < 8; k++) total[k] = add(total[k], addend[k]);
          terms++;
        }
      }
      return { total, terms };
    },
    read(x, end = x) {
      if (x < range[0] || end > range[1]) return;
      function pieceAt(X) {
        let a = 0,
          b = pieces.length - 1;
        while (a < b) {
          const j = (a + b + 1) >> 1,
            k = pieces[j];
          if (X > k.at || (X === k.at && cmp(exact(X), k.cut) >= 0)) a = j;
          else b = j - 1;
        }
        return pieces[a];
      }
      const row = pieceAt(x),
        X = [x, end];
      if (x !== end && pieceAt(end) !== row) return;
      return {
        open: row.open.read(X),
        bare: () => row.bare.read(X),
        vertical: [endpoint(row.l, X)[0], endpoint(row.h, X)[1]],
      };
    },
  };
}

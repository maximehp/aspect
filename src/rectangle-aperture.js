// Analytic image-plane corner primitive for a parallel pair of finite sheets.
// The ordering of affine source and shadow edges changes only at their actual
// crossings. Compile each open ordering interval. Only its corner expression
// survives in the surface field.
import * as range from './elementary-interval.js';
import { exact, dotQ, addQ, mulQ, subQ, divQ } from './authored-scalar.js';
import { point, dot as integerDot } from './projective-geometry.js';
const cmp = (a, b) => (a.n * b.d < b.n * a.d ? -1 : a.n * b.d > b.n * a.d ? 1 : 0);
const lineValue = (l, x) => addQ(l[0], mulQ(l[1], x));
function axisOrder(boxes, axis, limit) {
  const lines = [],
    bounds = boxes.map((box) =>
      box[axis].slice(0, 2).map((c) => {
        const slope = box[axis][2];
        let i = lines.findIndex((l) => !cmp(l[0], c) && !cmp(l[1], slope));
        if (i < 0) {
          i = lines.length;
          lines.push([c, slope]);
        }
        return i;
      }),
    );
  const cuts = limit.slice(0, 2);
  for (let i = 0; i < lines.length; i++)
    for (let j = 0; j < i; j++) {
      const a = lines[i],
        b = lines[j];
      if (!cmp(a[1], b[1])) continue;
      const x = divQ(subQ(a[0], b[0]), subQ(b[1], a[1]));
      if (cmp(x, limit[0]) > 0 && cmp(x, limit[1]) < 0 && !cuts.some((q) => !cmp(x, q))) cuts.push(x);
    }
  const edges = cuts.sort(cmp);
  const orders = edges.slice(1).map((end, i) => {
    const x = mulQ(addQ(edges[i], end), exact(0.5)),
      ids = lines.map((_, j) => j).sort((a, b) => cmp(lineValue(lines[a], x), lineValue(lines[b], x)));
    const rank = new Map(ids.map((id, j) => [id, j]));
    return { ids, bounds: bounds.map((pair) => pair.map((id) => rank.get(id))) };
  });
  return { lines, edges, orders };
}
function corners(x, y) {
  const [x0, x1] = x.bounds[0],
    [y0, y1] = y.bounds[0],
    terms = [];
  // Each vertical strip has a union of visible y-intervals. At its end,
  // identical corner primitives cancel against the adjacent strip.
  const coeff = new Map();
  function add(i, j, n) {
    const key = i * y.ids.length + j;
    coeff.set(key, (coeff.get(key) ?? 0) + n);
  }
  for (let i = x0; i < x1; i++) {
    const events = new Map([
      [y0, 0],
      [y1, 0],
    ]);
    for (let b = 1; b < x.bounds.length; b++) {
      const [l, r] = x.bounds[b];
      if (i < l || i >= r) continue;
      const lo = Math.max(y0, y.bounds[b][0]),
        hi = Math.min(y1, y.bounds[b][1]);
      if (lo >= hi) continue;
      events.set(lo, (events.get(lo) ?? 0) + 1);
      events.set(hi, (events.get(hi) ?? 0) - 1);
    }
    let depth = 0,
      prev = y0;
    for (const [j, count] of [...events].sort((a, b) => a[0] - b[0])) {
      if (!depth && j > prev) {
        add(i, prev, 1);
        add(i + 1, prev, -1);
        add(i, j, -1);
        add(i + 1, j, 1);
      }
      depth += count;
      prev = j;
    }
  }
  for (const [key, c] of coeff)
    if (c) terms.push([x.ids[Math.floor(key / y.ids.length)], y.ids[key % y.ids.length], c]);
  return terms;
}
// For a principal-axis switch precompute the first binary64 coordinate on
// its positive side. All output positions can then use one exact comparison.
function switchPlane(axis, origin, cut) {
  const w = addQ(dotQ(axis, origin), mulQ(dotQ(axis, axis), cut));
  const dims = axis.flatMap((q, i) => (q.n ? [i] : []));
  if (dims.length === 1) {
    const k = dims[0],
      sign = axis[k].n < 0n ? -1 : 1;
    return { k, sign: BigInt(sign), bound: divQ(w, mulQ(exact(sign), axis[k])) };
  }
  return { row: point([...axis, subQ(exact(0), w)]).slice(0, 4) };
}
export function rectangleExpression(boxes, frame, origin, limits, height2) {
  const axes = frame.map((_, k) => axisOrder(boxes, k, limits[k]));
  return {
    exactOrigin: origin,
    axes: axes.map(({ lines, edges }, k) => {
      const axis = frame[k],
        length2 = dotQ(axis, axis);
      const scale = range.sqrt(range.interval(divQ(length2, height2))),
        base = divQ(dotQ(axis, origin), length2);
      function affine([c, m]) {
        const coeff = axis.map((x) => divQ(mulQ(x, m), length2));
        return {
          constant: range.mul(scale, range.interval(subQ(c, mulQ(m, base)))),
          terms: coeff.flatMap((x, i) => (x.n ? [[i, range.mul(scale, range.interval(x))]] : [])),
        };
      }
      return {
        frame: frame[k],
        length2: dotQ(frame[k], frame[k]),
        exactLines: lines,
        lines: lines.map(affine),
        cuts: edges.slice(1, -1).map((q) => switchPlane(frame[k], origin, q)),
      };
    }),
    cases: axes[0].orders.map((x) => axes[1].orders.map((y) => corners(x, y))),
  };
}
function interval(cuts, p) {
  let lo = 0,
    hi = cuts.length,
    at;
  while (lo < hi) {
    const mid = Math.floor((lo + hi) / 2),
      cut = cuts[mid];
    let positive;
    if (cut.row) positive = integerDot(cut.row, (at ??= point(p))) >= 0n;
    else {
      const x = typeof p[cut.k] === 'number' ? exact(p[cut.k]) : p[cut.k];
      positive = cut.sign * x.n * cut.bound.d >= cut.bound.n * x.d;
    }
    if (positive) lo = mid + 1;
    else hi = mid;
  }
  return lo;
}
// At a visibility event several different corner functions can have exactly
// the same argument. Combine those coefficients before evaluating the
// physical expression. The corner is symmetric in x,y and odd in each.
function cornerGain(law, p, terms) {
  const rel = law.exactOrigin.map((v, k) => subQ(exact(p[k]), v));
  const coordinates = law.axes.map((axis) => {
    const x = divQ(dotQ(axis.frame, rel), axis.length2);
    return axis.exactLines.map((line) => lineValue(line, x));
  });
  const normalized = coordinates.map((list, k) =>
    list.map((q) => divQ(mulQ(mulQ(q, q), law.axes[k].length2), law.height2)),
  );
  const grouped = new Map();
  for (const [i, j, n] of terms) {
    const prod = coordinates[0][i].n * coordinates[1][j].n;
    if (!prod) continue;
    let x = normalized[0][i],
      y = normalized[1][j];
    if (cmp(x, y) > 0) [x, y] = [y, x];
    const key = [x.n, x.d, y.n, y.d].join('/');
    const rec = grouped.get(key) ?? { x, y, c: 0n };
    rec.c += BigInt(n) * (prod > 0n ? 1n : -1n);
    grouped.set(key, rec);
  }
  const corners = [...grouped.values()].filter((t) => t.c);
  if (!corners.length) return null;
  const one = exact(1);
  return ({ from, sqrt, times, ratio, acute, pi, add }) => {
    let sum = [0n, 0n];
    for (const { x, y, c } of corners) {
      const X = sqrt(from(x)),
        Y = sqrt(from(y));
      const dx = sqrt(from(addQ(one, x))),
        dy = sqrt(from(addQ(one, y)));
      const a = times(sqrt(from(divQ(x, addQ(one, x)))), acute(Y, dx));
      const b = times(sqrt(from(divQ(y, addQ(one, y)))), acute(X, dy));
      const term = add(a, b);
      sum = add(sum, c > 0n ? [c * term[0], c * term[1]] : [c * term[1], c * term[0]]);
    }
    return sum[0] < 0n
      ? null
      : ratio(
          sum,
          pi.map((x) => 2n * x),
        );
  };
}
function termsAt(law, p) {
  const [a, b] = law.axes;
  return law.cases[interval(a.cuts, p)][interval(b.cuts, p)];
}
export function rectangleGain(law, p) {
  const terms = termsAt(law, p);
  return terms.length ? cornerGain(law, p, terms) : null;
}
export function rectangleRange(law, p) {
  const terms = termsAt(law, p);
  return cornersRange(law, p.map(range.interval), terms);
}

// A clear finite rectangle has a single corner expression across the whole receiver.
export function clearRectangleRange(law, position) {
  if (law.axes.some(a => a.cuts.length)) return null;
  return cornersRange(law, position, law.cases[0][0]);
}

function cornersRange(law, position, terms) {
  if (!terms.length) return [0, 0];
  function offsets(axis) {
    return axis.lines.map((line) => {
      const x = line.terms.reduce((s, [i, c]) => range.add(s, range.mul(c, position[i])), line.constant);
      const d = range.hypotOne(x);
      return { x, d, cos: range.div(x, d) };
    });
  }
  const [a, b] = law.axes.map(offsets);
  let sum = [0, 0];
  for (const [i, j, c] of terms) {
    const X = a[i],
      Y = b[j];
    const A = range.mul(X.cos, range.angle(range.div(Y.x, X.d)));
    const B = range.mul(Y.cos, range.angle(range.div(X.x, Y.d)));
    sum = range.add(sum, range.mul([c, c], range.add(A, B)));
  }
  return range.div(sum, range.add(range.pi, range.pi));
}

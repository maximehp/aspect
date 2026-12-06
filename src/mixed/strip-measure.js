// Sum visible projected mass M and its lateral/depth squared moment R.
// Physical events define the only breaks. Use local Bernstein coordinates
// to avoid subtracting nearly coincident high-slope global cubics.
import { interval as I, add, mul, div } from '../elementary-interval.js';
const O = I(0),
  sub = (a, b) => add(a, [-b[1], -b[0]]),
  scale = (a, t) => mul(a, I(t));
const mix = (a, b, t) => add(a, mul(t, sub(b, a)));
function split(p, t) {
  let row = p;
  const l = [],
    r = [];
  while (row.length) {
    l.push(row[0]);
    r.unshift(row.at(-1));
    row = row.slice(1).map((b, i) => mix(row[i], b, t));
  }
  return [l, r];
}
export function restrict(p, l, h, a, b) {
  if (a > l) p = split(p, div(sub(I(a), I(l)), sub(I(h), I(l))))[1];
  if (b < h) p = split(p, div(sub(I(b), I(a)), sub(I(h), I(a))))[0];
  return p;
}
export function product(a, b) {
  const v = (i, j) => mul(a[i], b[j]);
  return [
    v(0, 0),
    div(add(v(1, 0), scale(v(0, 1), 2)), I(3)),
    div(add(v(0, 2), scale(v(1, 1), 2)), I(3)),
    v(1, 2),
  ];
}
const addTo = (a, b) => a.map((x, i) => add(x, b[i]));
function insert(node, g) {
  if (g.lo >= node.h || g.hi <= node.l) return;
  if (g.lo > node.l || g.hi < node.h) {
    insert(node.left, g);
    insert(node.right, g);
    return;
  }
  const span = sub(I(g.h), I(g.l));
  const ends = [node.l, node.h].map((x) => {
    if (x === g.l) return g.A.map(I);
    if (x === g.h) return g.B.map(I);
    const t = div(sub(I(x), I(g.l)), span);
    return g.A.map((v, j) => mix(I(v), I(g.B[j]), t));
  });
  const m = ends.map(([l, h]) => sub(h, l));
  // Uniform lateral position on [a,b] gives E((z-T)^2) =
  // midpoint² + width²/12, with midpoint measured relative to T.
  const t = ends.map(([l, h], i) => sub(scale(add(l, h), 0.5), I(i ? node.h : node.l)));
  const moment = (i, j) => add(g.depth, add(mul(t[i], t[j]), div(mul(m[i], m[j]), I(12))));
  const R = product(m, [moment(0, 0), moment(0, 1), moment(1, 1)]);
  for (let c = 0; c < 3; c++) {
    const p = g.power[c];
    if (!(p[0] > 0)) continue;
    node.values[c] = addTo(
      node.values[c],
      [...m, ...R].map((x) => mul(x, p)),
    );
  }
}
export function stripMeasure(W, gaps) {
  const cuts = [...new Set([...W, ...gaps.flatMap((g) => [g.lo, g.hi])])].sort((a, b) => a - b);
  function tree(i, j) {
    const node = { l: cuts[i], h: cuts[j], values: [0, 1, 2].map(() => [O, O, O, O, O, O]) };
    if (j > i + 1) {
      const k = (i + j) >> 1;
      node.left = tree(i, k);
      node.right = tree(k, j);
    }
    return node;
  }
  const root = tree(0, cuts.length - 1);
  for (const g of gaps) insert(root, g);
  const out = [];
  function visit(n) {
    if (!n.left) {
      out.push(n);
      return;
    }
    const t = div(sub(I(n.left.h), I(n.l)), sub(I(n.h), I(n.l)));
    for (let c = 0; c < 3; c++) {
      const v = n.values[c];
      if (v[0] === O) continue;
      const M = split(v.slice(0, 2), t),
        R = split(v.slice(2), t);
      for (const [i, child] of [n.left, n.right].entries())
        child.values[c] = addTo(child.values[c], [...M[i], ...R[i]]);
    }
    visit(n.left);
    visit(n.right);
  }
  visit(root);
  return out;
}

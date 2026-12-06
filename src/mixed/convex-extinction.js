// Depth t survives inside every Snell cone launched from an authored
// face if each other support clearance exceeds its maximum advance*t.
// On each moving support line all other tests are affine in t and line
// coordinate. Integrate the signed endpoint laws directly by divergence.
import { exact, addQ, subQ, mulQ, divQ, dotQ, crossQ } from '../authored-scalar.js';
import { interval as I, add, mul, div, sqrt, beerEnclosure, pi } from '../elementary-interval.js';
const axes = [0, 1, 2],
  Z = exact(0),
  zero = I(0),
  one = I(1);
const neg = (x) => [-x[1], -x[0]],
  sub = (a, b) => add(a, neg(b));
const dot = (a, b) => a.reduce((s, x, j) => add(s, mul(x, b[j])), zero);
const diff = (a, b) => a.map((x, j) => subQ(x, b[j]));
const scale = (a, k) => a.map((x) => mulQ(x, k));
function restrict(span, a, b) {
  if (!b.n) return a.n >= 0n;
  const t = divQ(subQ(Z, a), b);
  if (b.n > 0n) {
    if (subQ(t, span[0]).n > 0n) span[0] = t;
  } else if (!span[1] || subQ(t, span[1]).n < 0n) span[1] = t;
  return !span[1] || subQ(span[1], span[0]).n > 0n;
}
function speed(f, g, eta) {
  const c = neg(dot(f.normal, g.normal)),
    s = div(one, I(eta)),
    m = sqrt(sub(one, mul(s, s)));
  if (c[1] >= m[0]) return 1;
  const near = Math.max(0, c[0], -c[1]);
  return Math.min(1, Math.max(0, add(mul(c, m), mul(s, sqrt(sub(one, mul(I(near), I(near))))))[1]));
}
function supports(f, faces, eta) {
  const rows = [],
    norm = dotQ(f.raw, f.raw),
    limit = [Z, null];
  for (const g of faces) {
    if (g === f) continue;
    const n = diff(g.raw, scale(f.raw, divQ(dotQ(g.raw, f.raw), norm)));
    const h = dotQ(g.raw, diff(g.origin, f.center)),
      rate = speed(f, g, eta),
      v = rate ? exact(mul(I(rate), g.metric)[1]) : Z;
    if (!n.some((x) => x.n)) {
      // A split coplanar facet has extra ownership edges which the
      // solid halfspaces alone cannot distinguish.
      if (!h.n) return;
      if (!restrict(limit, h, subQ(Z, v))) return;
      continue;
    }
    // Normalize equal supports so coincident constraints have one owner.
    const p = n.find((x) => x.n),
      d = p.n < 0n ? subQ(Z, p) : p,
      k = divQ(exact(1), d);
    const row = { n: scale(n, k), h: mulQ(h, k), v: mulQ(v, k) };
    if (!rows.some((r) => !diff(r.n, row.n).some((x) => x.n) && !subQ(r.h, row.h).n && !subQ(r.v, row.v).n))
      rows.push(row);
  }
  return { rows, limit };
}
function spans(f, { rows, limit }) {
  const terms = [];
  for (const row of rows) {
    const { n, h, v } = row,
      w = crossQ(f.raw, n),
      n2 = dotQ(n, n);
    const base = scale(n, divQ(h, n2)),
      velocity = scale(n, divQ(subQ(Z, v), n2));
    const span = limit.slice(),
      edges = [];
    let active = true;
    for (const g of rows) {
      if (g === row) continue;
      const a = subQ(g.h, dotQ(g.n, base)),
        b = subQ(Z, addQ(g.v, dotQ(g.n, velocity))),
        d = dotQ(g.n, w);
      if (!d.n) {
        if (!restrict(span, a, b)) {
          active = false;
          break;
        }
        continue;
      }
      edges.push({ a: divQ(a, d), b: divQ(b, d), upper: d.n > 0n });
    }
    if (!active) continue;
    for (const upper of edges.filter((r) => r.upper))
      for (const lower of edges.filter((r) => !r.upper)) {
        const domain = span.slice();
        if (!restrict(domain, subQ(upper.a, lower.a), subQ(upper.b, lower.b))) continue;
        if (
          !edges.every((r) => {
            const a = r.upper ? r : lower,
              b = r.upper ? upper : r;
            const x = subQ(a.a, b.a),
              y = subQ(a.b, b.b);
            if (!x.n && !y.n && edges.indexOf(r) < edges.indexOf(r.upper ? upper : lower)) return false;
            return restrict(domain, x, y);
          })
        )
          continue;
        if (!domain[1]) return;
        const at = (r, t) => addQ(r.a, mulQ(t, r.b));
        const point = (r, t) =>
          diff(
            base.map((x, j) => addQ(x, mulQ(t, velocity[j]))),
            scale(w, subQ(Z, at(r, t))),
          );
        const ends = domain.map((t) => ({
          a: point(lower, t).map(I),
          b: point(upper, t).map(I),
          weight: mul(f.metric, I(mulQ(subQ(h, mulQ(t, v)), subQ(at(upper, t), at(lower, t))))),
        }));
        terms.push({
          start: I(domain[0]),
          length: I(subQ(domain[1], domain[0])),
          ends,
          middle: mul(
            f.metric,
            I(
              addQ(
                mulQ(subQ(h, mulQ(domain[0], v)), subQ(at(upper, domain[1]), at(lower, domain[1]))),
                mulQ(subQ(h, mulQ(domain[1], v)), subQ(at(upper, domain[0]), at(lower, domain[0]))),
              ),
            ),
          ),
        });
      }
  }
  return terms;
}
// Products in the unnormalized Bernstein basis (1-u)^(d-i) u^i.
function product(a, b) {
  const out = Array(a.length + b.length - 1).fill(zero);
  for (const [i, x] of a.entries()) for (const [j, y] of b.entries()) out[i + j] = add(out[i + j], mul(x, y));
  return out;
}
const plus = (a, b) => a.map((x, j) => add(x, b[j]));
const sum = (polys) => polys.reduce(plus);
const times = (a, x) => a.map((v) => mul(v, x));
function polynomials({ ends: [l, h], middle }) {
  const weight = [l.weight, middle, h.weight],
    A = l.a.map((x, i) => [x, h.a[i]]),
    B = l.b.map((x, i) => [x, h.b[i]]);
  const first = A.map((x, i) => times(plus(x, B[i]), I(0.5)));
  const second = (i, j) =>
    times(
      sum([product(A[i], A[j]), product(B[i], B[j]), times(product(first[i], first[j]), I(4))]),
      div(one, I(6)),
    );
  const inner = (a, b) => sum(axes.map((i) => product(a[i], b[i])));
  const aa = inner(A, A),
    ab = inner(A, B),
    bb = inner(B, B);
  const third = axes.map((i) =>
    times(
      plus(
        product(A[i], sum([times(aa, I(3)), times(ab, I(2)), bb])),
        product(B[i], sum([aa, times(ab, I(2)), times(bb, I(3))])),
      ),
      div(one, I(12)),
    ),
  );
  const moments = [[[one]], first, axes.flatMap((i) => axes.map((j) => second(i, j))), third];
  return moments.flatMap((row, k) => row.map((p) => times(product(weight, p), div(one, I(k + 2)))));
}
// Exact integration by parts for the exponential against every degree
// up to five. A positive beta integral encloses narrow-event cancellation.
function moments(start, length, sigma) {
  const t = mul(length, sigma),
    x = mul(start, sigma);
  const beer = (v) => [beerEnclosure(v[1])[0], beerEnclosure(Math.max(0, v[0]))[1]];
  const B = beer(t),
    attenuation = beer(x);
  const rows = [[sub(one, B)]];
  for (let n = 1; n <= 5; n++) {
    const row = [],
      area = [];
    for (let i = 0; i <= n; i++) {
      const integral = i === 0 ? div(one, I(n + 1)) : mul(area[i - 1], div(I(i), I(n - i + 1)));
      area.push(integral);
      const boundary = i === 0 ? one : i === n ? neg(B) : zero;
      const derivative = sub(
        i ? mul(I(i), rows[n - 1][i - 1]) : zero,
        i < n ? mul(I(n - i), rows[n - 1][i]) : zero,
      );
      const exact = add(boundary, div(derivative, t));
      const bound = mul(mul(t, [B[0], 1]), integral);
      row.push(
        exact.every(Number.isFinite) ? [Math.max(bound[0], exact[0]), Math.min(bound[1], exact[1])] : bound,
      );
    }
    rows.push(row);
  }
  return rows.map((row) => row.map((v) => mul(v, attenuation)));
}
export function convexExtinction(f, faces, eta, sigma) {
  const support = supports(f, faces, eta),
    terms = support && spans(f, support);
  if (!terms?.length) return;
  const geometry = terms.map((t) => ({ ...t, polys: polynomials(t) }));
  const bands = sigma.map((s) => {
    if (!(s[0] > 0)) return;
    const m = Array(16).fill(zero);
    for (const { start, length, polys } of geometry) {
      const w = moments(start, length, s);
      for (const [j, p] of polys.entries()) m[j] = add(m[j], dot(p, w[p.length - 1]));
    }
    if (!(m[0][0] > 0 && m.every((x) => x.every(Number.isFinite) && x[0] <= x[1]))) return;
    return { mass: m[0], first: m.slice(1, 4), second: m.slice(4, 13), third: m.slice(13) };
  });
  const center = f.center.map(I);
  return {
    terms: terms.length,
    bands,
    project(cell, n, height, transmit, c) {
      const m = bands[c];
      if (!m || !(height > 0 && transmit > 0)) return 0;
      // Jensen under positive receiving cosine times the same extinction
      // measure. Distance, height and projected area retain one landing.
      const r = center.map((v, i) => sub(v, cell[i])),
        h = dot(n, r),
        r2 = dot(r, r);
      const mass = add(mul(h, m.mass), dot(n, m.first));
      if (!(mass[0] > 0)) return 0;
      const trace = axes.reduce((v, i) => add(v, m.second[4 * i]), zero);
      const mixed = dot(
        n,
        axes.map((i) => dot(r, m.second.slice(3 * i, 3 * i + 3))),
      );
      const distance = add(
        add(mul(r2, mass), mul(h, add(trace, mul(I(2), dot(r, m.first))))),
        add(mul(I(2), mixed), dot(n, m.third)),
      );
      if (!(distance[1] > 0)) return 0;
      const mean = div(I(distance[1]), I(mass[0]));
      return Math.max(0, div(mul(I(height), mul(I(transmit), I(mass[0]))), mul(pi, mul(mean, mean)))[0]);
    },
  };
}

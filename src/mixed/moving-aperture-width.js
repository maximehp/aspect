// A sheet edge is a physical transverse coordinate y at axial position x.
// Evaluate the difference between two slopes BEFORE taking the receiver
// range. Their common receiver translation then cancels algebraically.
import { interval as I, add, mul, div } from '../elementary-interval.js';
const sub = (a, b) => add(a, [-b[1], -b[0]]);
export function movingApertureWidth(gate, source, blades, p, k, jset, sign, normal, masks = []) {
  const planes = [gate, source];
  const edge = (x, y) => ({ x, y, D: mul(I(sign), sub(p[k], x)) });
  function range(e, j) {
    return e?.slope ?? (e ? div(sub(e.y, p[j]), e.D) : I(0));
  }
  function width(h, l, j) {
    if (!l || !h || l.slope || h.slope) return sub(range(h, j), range(l, j))[0];
    const span = sub(h.y, l.y),
      dk = mul(I(sign), sub(h.x, l.x));
    // (yh-yl)*Dl + (yl-pj)*(Dl-Dh), including the common-depth case.
    const numerator = add(mul(span, l.D), mul(sub(l.y, p[j]), dk));
    return div(numerator, mul(l.D, h.D))[0];
  }
  const ends = jset.map((j, t) =>
    [0, 1].map((e) => [
      ...planes.map((o) => edge(o.centre[k], I(o.qbox[j][e]))),
      ...(normal[t] === (e === 0 ? 1 : -1) ? [null] : []),
    ]),
  );
  const strips = blades.map(({ box }) =>
    [0, 1].map((e) => box[k].map((x) => edge(I(x), I(box[jset[0]][e])))),
  );
  if (strips.some((rows) => rows.flat().some((e) => e.D[0] <= 0))) return [];
  function opening(lows, highs, j) {
    let widthLower = Infinity,
      lo = -Infinity,
      hi = Infinity;
    for (const h of highs) {
      hi = Math.min(hi, range(h, j)[1]);
      for (const l of lows) widthLower = Math.min(widthLower, width(h, l, j));
    }
    for (const l of lows) lo = Math.max(lo, range(l, j)[0]);
    return { lo, hi, w: Math.max(0, widthLower) };
  }
  // Shadows from other materials need only be excluded once, even
  // where many faces of the same piece of furniture overlap. Retain
  // relative motion when comparing a pane edge with an obstacle edge.
  const z = jset[1];
  const covers = masks
    .filter((m) => m.outer)
    .map((m) => {
      const edges = [0, 1].map((e) => m.body[k].map((x) => edge(I(x), I(m.body[z][e]))));
      const parallel = edges.flat().every((v) => v.D[0] > 0);
      return {
        angular: m.outer,
        low: parallel ? edges[0] : [{ slope: I(m.outer[1][0]) }],
        high: parallel ? edges[1] : [{ slope: I(m.outer[1][1]) }],
      };
    });
  function longitudinal(u) {
    const possible = covers.filter((m) => m.angular[0][0] < u.hi && m.angular[0][1] > u.lo);
    if (!possible.length) return [opening(...ends[1], z)];
    // Each candidate gap excludes every earlier shadow from below and
    // every later one from above. This stays valid if their order changes.
    possible.sort((a, b) => a.angular[1][0] - b.angular[1][0]);
    const left = ends[1][0].slice(),
      pieces = [];
    for (let n = 0; n <= possible.length; n++) {
      const right = ends[1][1].concat(possible.slice(n).flatMap((m) => m.low));
      if (!left.some((e) => e?.slope?.[0] === Infinity) && !right.some((e) => e?.slope?.[0] === -Infinity)) {
        const gap = opening(left, right, z);
        if (gap.w > 0) pieces.push(gap);
      }
      if (n < possible.length) left.push(...possible[n].high);
    }
    return pieces;
  }
  // For equal axial endpoints, all earlier opaque upper edges are
  // dominated by the highest transverse coordinate. The future lower
  // edges have the analogous infimum. This applies to displaced slats.
  const same = blades.every((b) => b.box[k].every((x, i) => x === blades[0].box[k][i]));
  const groups = [],
    prior = [];
  let largest = -1;
  const suffix = Array(strips.length + 1).fill(-1);
  if (same)
    for (let i = strips.length - 1; i >= 0; i--) {
      const next = suffix[i + 1];
      suffix[i] = next < 0 || blades[i].box[jset[0]][0] < blades[next].box[jset[0]][0] ? i : next;
    }
  for (let n = 0; n <= strips.length; n++) {
    const left = same ? (largest < 0 ? [] : strips[largest][1]) : prior;
    const right = same ? (suffix[n] < 0 ? [] : strips[suffix[n]][0]) : strips.slice(n).flatMap((s) => s[0]);
    const u = opening([...ends[0][0], ...left], [...ends[0][1], ...right], jset[0]);
    if (u.w > 0)
      for (const v of longitudinal(u)) {
        if (v.w <= 0) continue;
        const rect = [
          [u.lo, u.hi],
          [v.lo, v.hi],
        ];
        const metric2 = rect.reduce((s, [l, h]) => {
          const m = I(Math.max(-l, h));
          return add(s, mul(m, m));
        }, I(1));
        const t = normal.findIndex((x) => x !== 0);
        const o = t === 0 ? u : v;
        const cosine =
          t === 2 ? I(normal[2]) : add(I(Math.max(0, normal[t] > 0 ? o.lo : -o.hi)), mul(I(0.5), I(o.w)));
        const moment = div(mul(mul(I(u.w), I(v.w)), cosine), mul(metric2, metric2))[0];
        if (moment > 0) groups.push({ rect, moment });
      }
    if (n < strips.length) {
      if (!same) prior.push(...strips[n][1]);
      if (largest < 0 || blades[n].box[jset[0]][1] > blades[largest].box[jset[0]][1]) largest = n;
    }
  }
  return groups;
}

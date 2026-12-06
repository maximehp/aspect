// Whole-volume comparison for isotropic gas. At either transverse
// coordinate the farthest endpoint maximizes mean squared separation
// from a uniform interval. Jensen reduces the free kernel to one axial
// variable. log(1+t²)<=t and hypot(D,z)<=D+|z| give a positive
// exponential kernel that can be settled before any observer is known.
import { interval as I, add, mul, div, sqrt, pi } from '../elementary-interval.js';
import { intersectRayHalfspaces } from './convex-flight-clearance.js';
import { decay, robinRenewal } from './robin-renewal.js';
const one = I(1),
  zero = I(0),
  axes = [0, 1, 2];
const neg = (x) => [-x[1], -x[0]],
  sub = (x, y) => add(x, neg(y)),
  sq = (x) => mul(x, x);
const width = ([l, h]) => sub(I(h), I(l));
const positive = (x) => (Number.isFinite(x) && x > 0 ? x : 0);
// Mean Beer weight between two optical depths. Monotonicity permits
// taking corresponding endpoints even when depth order is uncertain.
function mean(a, b) {
  return [0, 1].map((e) => {
    const x = I(Math.max(0, Math.min(a[e], b[e]))),
      y = I(Math.max(0, a[e], b[e]));
    const d = sub(y, x),
      near = decay(x),
      far = decay(y);
    if (!(d[0] > 0)) return e ? near[1] : far[0];
    const value = mul(near, div(sub(one, decay(d)), d))[e];
    return e ? Math.min(near[1], value) : Math.max(far[0], value);
  });
}
// Integral of the two-position Green law over the illuminated axial
// interval. Three physical ranges suffice. Keep exponent arguments
// nonnegative by anchoring each term to the appropriate physical edge.
export function slabResponse(g, domain, lit) {
  const { k, r, H, factor, den } = g;
  const [l, h] = domain,
    [a, b] = lit,
    W = width(lit);
  const span = mul(k, W),
    loss = sub(one, decay(span)),
    scale = div(factor, k);
  const twice = (t) => mul(I(2), mul(k, t));
  const wall = (d) => mul(r, decay(twice(d)));
  const left = wall(sub(I(a), I(l))),
    right = wall(sub(I(h), I(b)));
  const outside = (edge, sign, other) => {
    const amplitude = mul(loss, add(one, mul(other, decay(span))));
    // distance from edge into unlit interval and distance back via wall
    const boundary = sign === 1 ? h : l;
    return [
      [amplitude, edge, sign],
      [
        mul(mul(amplitude, r), decay(mul(k, width([Math.min(edge, boundary), Math.max(edge, boundary)])))),
        boundary,
        -sign,
      ],
    ];
  };
  const image = mul(sq(r), decay(sub(twice(H), span)));
  const inner = (t) => add(sub(image, one), mul(loss, t));
  const middle = [
    [mul(I(2), den), a, 0],
    [inner(left), a, 1],
    [inner(right), b, -1],
  ];
  const terms = [outside(a, -1, right), middle, outside(b, 1, left)].map((list) =>
    list.map(([v, edge, sign]) => [mul(scale, v), edge, mul(I(sign), k)]),
  );
  const band = (x) => (x < a ? 0 : x > b ? 2 : 1);
  function read(j, x, y, t, u) {
    let total = zero;
    for (const [v, edge, slope] of terms[j]) {
      const depth = (p) => mul(slope, sub(p, I(edge)));
      total = add(total, mul(v, y ? mean(add(t, depth(x)), add(u, depth(y))) : decay(depth(x))));
    }
    return positive(total[0]);
  }
  return { point: (x) => read(band(x), I(x)), read };
}
function section(box, source, axis) {
  let area = one,
    r2 = zero;
  for (const j of axes)
    if (j !== axis) {
      const w = width(source[j]),
        mid = mul(I(0.5), add(I(source[j][0]), I(source[j][1])));
      const far = Math.max(...box[j].map((x) => sq(sub(I(x), mid))[1]));
      area = mul(area, w);
      r2 = add(r2, add(I(far), div(sq(w), I(12))));
    }
  return { area, r2 };
}
function volumeLaw(whole, H, s, scatter) {
  const D = sqrt(whole.r2);
  const base = div(I(scatter), mul(I(4), pi));
  const A = mul(base, mul(div(whole.area, whole.r2), decay(mul(s, D))));
  return robinRenewal(H, A, add(s, div(one, D)));
}

// Reverse the same comparison. From any transverse starting point
// integrating the next collision over the complete cross section has
// the identical Jensen lower. Hence even an unknown initial distribution
// supplies this many additional collisions per unit mass.
export function minimumAirReturns(box, axis, H, scatter, sigma) {
  const whole = section(box, box, axis);
  return scatter.map((s, c) => (s ? positive(volumeLaw(whole, H, sigma[c], s)?.mass[0]) : 0));
}

// Carry the entire first deposition through an arbitrary clear chord.
// The uniform flight parameter contributes length²/12 to the variance.
// exp(-sigma*(t+sqrt(d²)))/d² is jointly log-convex in t and d².
// Charge the unknown positions of all further depositions by the largest
// squared separation from a vertex, averaged over that same flight.
export function depositedChord(source, p, q, length, scatter, sigma) {
  const { box, inner, center, variance, measure, repeat, symmetric } = source.redistribution;
  const delta = q.map((x, j) => sub(x, p[j]));
  const conditions = axes.flatMap((j) => [
    [sub(p[j], I(inner[j][0])), delta[j]],
    [sub(I(inner[j][1]), p[j]), neg(delta[j])],
  ]);
  const span = intersectRayHalfspaces([0, 1], conditions, false);
  if (!span || span[1] <= span[0]) return [0, 0, 0];
  const duration = mul(length, width(span)),
    t = mul(I(0.5), add(I(span[0]), I(span[1])));
  const travel = mul(length, t);
  const midpoint = p.map((x, j) => add(x, mul(delta[j], t)));
  const joint = symmetric && I(add(symmetric.distance(midpoint), div(sq(duration), I(12)))[1]);
  const jointTravel = joint && add(travel, sqrt(joint));
  let first = add(variance, div(sq(duration), I(12))),
    later = div(sq(duration), I(12));
  for (const j of axes) {
    const x = midpoint[j];
    first = add(first, sq(sub(x, center[j])));
    later = add(later, I(Math.max(...box[j].map((v) => sq(sub(x, I(v)))[1]))));
  }
  const direct = I(first[1]),
    other = I(later[1]);
  if (!(direct[0] > 0 && other[0] > 0)) return [0, 0, 0];
  const a = add(travel, sqrt(direct)),
    b = add(travel, sqrt(other));
  const volume = div(mul(duration, I(measure)), mul(I(4), pi));
  return source.floor.map((v, c) => {
    if (!v || !scatter[c]) return 0;
    const s = sigma[c],
      mass = mul(volume, mul(s, mul(I(v), I(scatter[c]))));
    const first = div(decay(mul(s, a)), direct);
    const later = mul(I(repeat[c]), div(decay(mul(s, b)), other));
    const shared = joint ? mul(I(symmetric.weight[c]), div(decay(mul(s, jointTravel)), joint))[0] : 0;
    return positive(mul(mass, add(first, I(Math.max(later[0], shared))))[0]);
  });
}

export function airCorridor(box, lit, first, scatter, sigma) {
  // Follow the largest physical extension beyond the supplied domain.
  const extra = axes.map((j) => width(box[j])[1] - width(lit[j])[1]);
  const axis = extra.indexOf(Math.max(...extra));
  const whole = section(box, box, axis),
    source = section(box, lit, axis);
  const S = I(Math.max(whole.r2[1], source.r2[1]));
  const H = width(box[axis]);
  const laws = axes.map((c) => {
    if (!first[c] || !scatter[c]) return;
    const s = sigma[c],
      base = div(I(scatter[c]), mul(I(4), pi));
    const B = mul(base, mul(div(source.area, S), decay(mul(s, sqrt(S)))));
    const g = volumeLaw(whole, H, s, scatter[c]);
    if (!g) return;
    const gain = mul(I(first[c]), div(B, g.A));
    return { gain, profile: slabResponse(g, box[axis], lit[axis]) };
  });
  const [l, h] = box[axis],
    [a, b] = lit[axis];
  const ranges = [
    [l, a],
    [a, b],
    [b, h],
  ];
  function point(p) {
    if (!axes.every((j) => p[j] >= box[j][0] && p[j] <= box[j][1])) return [0, 0, 0];
    return laws.map((law) => (law ? positive(mul(law.gain, I(law.profile.point(p[axis])))[0]) : 0));
  }
  function chord(p, q, length, inside = [0, 0, 0]) {
    const delta = q.map((x, j) => sub(x, p[j]));
    const axial = (t) => add(p[axis], mul(t, delta[axis]));
    const result = inside.slice();
    for (const j of [1, 0, 2]) {
      const range = ranges[j];
      if (range[1] <= range[0]) continue;
      // A chord contained in an interface belongs only to the middle.
      if (j === 0 && Math.min(p[axis][1], q[axis][1]) >= a) continue;
      if (j === 2 && Math.max(p[axis][0], q[axis][0]) <= b) continue;
      const conditions = axes.flatMap((i) => {
        const [u, v] = i === axis ? range : box[i];
        if (p[i][0] >= u && q[i][0] >= u && p[i][1] <= v && q[i][1] <= v) return [];
        return [
          [sub(p[i], I(u)), delta[i]],
          [sub(I(v), p[i]), neg(delta[i])],
        ];
      });
      const span = intersectRayHalfspaces([0, 1], conditions, false);
      if (!span || span[1] <= span[0]) continue;
      const [u, v] = span.map(I),
        x = axial(u),
        y = axial(v);
      for (const c of axes) {
        const law = laws[c];
        if (!law) continue;
        const tau = mul(sigma[c], length);
        const value = law.profile.read(j, x, y, mul(tau, u), mul(tau, v));
        const credit = positive(mul(mul(tau, sub(v, u)), mul(law.gain, I(value)))[0]);
        if (!credit) continue;
        result[c] = j === 1 ? Math.max(inside[c], credit) : positive(add(I(result[c]), I(credit))[0]);
      }
    }
    return result;
  }
  return { axis, point, chord };
}

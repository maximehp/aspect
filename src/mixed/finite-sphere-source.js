// Change variables from the observed sphere pupil to an actual finite
// emitter. Only the monotone front and one-chord branches are priced.
// All other histories remain separate. No subdivision or ray quadrature.
import { interval as I, add, mul, div, sqrt, angle, pi, beerEnclosure } from '../elementary-interval.js';
import { finish } from './spatial-landing.js';
import { firstFlightBlocker } from './convex-flight-clearance.js';
const axes = [0, 1, 2],
  one = I(1),
  neg = (a) => [-a[1], -a[0]],
  sub = (a, b) => add(a, neg(b)),
  sum = (a) => a.reduce(add, I(0));
const sq = (a) => [
  Math.max(0, mul(I(Math.max(0, a[0], -a[1])), I(Math.max(0, a[0], -a[1])))[0]),
  mul(a, a)[1],
];
const dot = (a, b) => sum(a.map((x, j) => mul(x, b[j]))),
  norm = (a) => sqrt(sum(a.map(sq))),
  diff = (a, b) => a.map((x, j) => sub(x, b[j]));
const cross = (a, b) =>
  axes.map((i) => {
    const j = (i + 1) % 3,
      k = (i + 2) % 3;
    return sub(mul(a[j], b[k]), mul(a[k], b[j]));
  });
const unit = (a) => a.map((x) => div(x, norm(a))),
  cos = (x) => sqrt(sub(one, sq(x))),
  asin = (x) => angle(div(x, cos(x))),
  mid = (x) => (x[0] + x[1]) / 2;
const ratio = (a, b) => (b[1] < 0 ? div(neg(a), neg(b)) : div(a, b));
const finite = (a) => a.every(Number.isFinite) && a[0] <= a[1];
// The exterior of a sphere about the box centre is a poor test of
// separation from a large planar source. Intersect distance bounds
// with the true coordinate gaps. A forward circular cone is convex,
// so a cone containing every vertex contains the entire physical set.
function cone(box, C, vertices) {
  const v = diff(box, C),
    p = v.map((x) => I(mid(x))),
    axis = unit(p);
  const corners =
    vertices ?? Array.from({ length: 8 }, (_, mask) => box.map((q, j) => I(q[(mask >> j) & 1])));
  const vectors = corners.map((x) => diff(x, C));
  const r = I(Math.max(...vectors.map((x) => norm(diff(x, p))[1]))),
    d = norm(p);
  const near = norm(v),
    far = Math.max(...vectors.map((x) => norm(x)[1]));
  const D = [Math.max(near[0], sub(d, r)[0]), Math.min(far, add(d, r)[1])];
  let w = pi[1];
  if (d[0] > r[1]) w = Math.min(w, asin(div(r, d))[1]);
  const slopes = vectors.map((x) => div(norm(cross(axis, x)), dot(axis, x)));
  if (slopes.every(finite)) w = Math.min(w, angle(I(Math.max(...slopes.map((q) => q[1]))))[1]);
  const e = axis.map((x, j) => {
    const a = add(x, [-w, w]),
      b = div(v[j], D);
    return [Math.max(-1, a[0], b[0]), Math.min(1, a[1], b[1])];
  });
  return { axis, w: I(w), d: D, e };
}
function fresnel(mu, n) {
  const t = cos(div(cos(mu), n));
  return [
    [mu, mul(n, t)],
    [mul(n, mu), t],
  ].map(([a, b]) => sq(div(sub(a, b), add(a, b))));
}
function endpoint(C, R, b, c, k, A, B, through) {
  const s = mul(k, b),
    t = cos(s),
    a = add(mul(c, t), mul(b, s)),
    f = sub(mul(b, t), mul(c, s));
  const lateral = unit(cross(cross(A, B), A));
  return C.map((x, j) => add(x, mul(R, add(mul(a, A[j]), mul(through ? neg(f) : f, lateral[j])))));
}
// The numerical proposals are never used without checking both signs
// by interval arithmetic. Only the two extreme physical phases matter.
function bracket(k, l, n, target, through, work) {
  const phase = (b) =>
    sub(sub(mul(I(2), sub(asin(b), through ? asin(div(b, n)) : I(0))), asin(mul(k, b))), asin(mul(l, b)));
  const ends = [];
  for (const j of [0, 1]) {
    let a = 0,
      h = 1;
    for (let i = 0; i < 16; i++) {
      const b = (a + h) / 2;
      const f =
        2 * (Math.asin(b) - (through ? Math.asin(b / n[0]) : 0)) - Math.asin(k[j] * b) - Math.asin(l[j] * b);
      work.proposals++;
      if (f < target[j]) a = b;
      else h = b;
    }
    ends.push(j ? h : a);
  }
  work.signs += 2;
  const lo = phase(I(ends[0])),
    hi = phase(I(ends[1]));
  return lo[1] <= target[0] && hi[0] >= target[1] ? ends : undefined;
}
export function finiteSphereSource({
  room,
  sheets,
  obstacles,
  receiver,
  normal,
  color,
  emitter,
  body,
  pane,
  cell,
  through = true,
  extent = 1,
}) {
  const work = { proposals: 0, signs: 0, obstacles: 0 };
  const fail = (reason, extra = {}) => ({ work, reason, ...extra });
  const sphere = obstacles[body]?.sphere,
    gate = sheets[pane],
    light = sheets[emitter];
  const shape = room.roundedBoxes[body - room.rectangles.length - (room.solids?.length ?? 0)],
    glass = shape?.material,
    plate = room.rectangles[pane]?.material;
  if (
    !sphere ||
    glass?.kind !== 'dielectric' ||
    !(glass.ior > 1) ||
    plate?.kind !== 'thinGlass' ||
    !(plate.ior >= 1) ||
    !plate.transmittance ||
    !light ||
    !(extent > 0 && extent <= 1)
  )
    return fail('materials');
  const j = axes.find((i) => !gate.chart.axisU[i].n && !gate.chart.axisV[i].n);
  if (
    j === undefined ||
    ![gate.chart.axisU, gate.chart.axisV].every((v) => v.filter((q) => q.n).length === 1)
  )
    return fail('gate axes');
  const C = sphere.centre,
    R = sphere.radius,
    n = I(glass.ior),
    U = light.chart.axisU.map((x) => mul(I(x), I(extent))),
    V = light.chart.axisV.map((x) => mul(I(x), I(extent)));
  const Y = light.origin.map((x, i) => add(x, add(mul(U[i], [-1, 1]), mul(V[i], [-1, 1]))));
  const P = cone(cell, C),
    S = cone(
      Y,
      C,
      [-1, 1].flatMap((a) =>
        [-1, 1].map((b) => light.origin.map((x, i) => add(x, add(mul(I(a), U[i]), mul(I(b), V[i]))))),
      ),
    ),
    k = div(R, P.d),
    l = div(R, S.d);
  if (!(sub(sub(sub(I(2), through ? div(I(2), n) : I(0)), k), l)[0] > 0 && k[1] < 1 && l[1] < 1))
    return fail(!(k[1] < 1 && l[1] < 1) ? 'range or contact' : 'monotonicity', { k, l });
  // On either monotone branch the largest deflection is at grazing.
  // Strict separation excludes this branch over the complete product.
  const absent = (reason) => ({
    work,
    absent: reason,
    bounds: axes.map(() => I(0)),
    fullLower: axes.map(() => 0),
    upper: () => axes.map(() => 0),
  });
  if (add(dot(normal, diff(C, cell)), mul(R, norm(normal)))[1] <= 0) return absent('behind receiver');
  if (add(dot(light.unit, diff(C, Y)), mul(R, norm(light.unit)))[1] <= 0) return absent('behind emitter');
  const sin = norm(cross(P.axis, S.axis)),
    chi = sub(mul(pi, I(0.5)), angle(div(dot(P.axis, S.axis), sin))),
    w = add(P.w, S.w)[1];
  const target = add(through ? sub(pi, chi) : chi, [-w, w]);
  const maximum = sub(sub(sub(pi, through ? mul(I(2), asin(div(one, n))) : I(0)), asin(k)), asin(l));
  if (target[0] > maximum[1]) return absent('beyond grazing');
  if (!(target[0] > 0 && target[1] < maximum[0]))
    return fail('angular support varies or unresolved', { target, maximum });
  const b = bracket(k, l, n, target, through, work);
  if (!b) return fail('phase', { target });
  const c = cos(b),
    E = endpoint(C, R, b, c, k, P.e, S.e, through),
    X = through ? endpoint(C, R, b, c, l, S.e, P.e, true) : E;
  if (![...E, ...X].every(finite)) return fail('axis');
  const d = diff(Y, X),
    t = ratio(sub(gate.origin[j], X[j]), d[j]);
  const G = X.map((x, i) => (i === j ? gate.origin[j] : add(x, mul(t, d[i]))));
  if (
    !(
      t[0] > 0 &&
      t[1] < 1 &&
      G.every(
        (x, i) => finite(x) && (i === j || (x[0] > I(gate.range[i][0])[1] && x[1] < I(gate.range[i][1])[0])),
      )
    )
  )
    return fail('gate', { G, b });
  // Test the entire second straight segment, excluding only the
  // proved crossing sheet and the two actual ends.
  let shadow,
    visible = 1;
  const cuts = [];
  for (const [a, z, skip] of [
    [cell, E, [receiver, body]],
    ...(through ? [[E, X, [body]]] : []),
    [X, Y, [body, pane, emitter]],
  ]) {
    for (const [id, o] of obstacles.entries()) {
      if (skip.includes(id)) continue;
      work.obstacles++;
      if (!firstFlightBlocker(a, z, [o])) continue;
      if (
        a === X &&
        o.supportVector &&
        axes.some((i) => {
          if (i === j) return false;
          const slope = ratio(d[i], d[j]),
            row = axes.map((k) => (k === j ? neg(slope) : I(Number(k === i))));
          work.support = (work.support ?? 0) + 1;
          return o.supportVector(row, X) < 0 || o.supportVector(row.map(neg), X) < 0;
        })
      )
        continue;
      if (a === X && o.supportVector) {
        shadow ??= shadowLaw(P, k, n, C, R, S, l, b, through, Y, light.origin, U, V, j, X, work, cell);
        // Union bound on excluded portions. Overlap never earns extra light.
        const cut = shadow(o);
        if (!cut) return fail('edge phase');
        const keep = cut(cell);
        if (keep === 1) continue;
        cuts.push(cut);
        visible = Math.max(0, sub(add(I(visible), I(keep)), one)[0]);
        continue;
      }
      return fail('blocked', { id, b, G, X });
    }
  }
  const ray = unit(d),
    mu = dot(normal, unit(diff(E, cell))),
    nu = neg(dot(light.unit, ray)),
    cp = cos(mul(l, b)),
    ct = cos(mul(k, b));
  const rate = sub(
    sub(sub(I(2), through ? div(mul(I(2), c), sqrt(sub(sq(n), sq(b)))) : I(0)), div(mul(k, c), ct)),
    div(mul(l, c), cp),
  );
  const sn = add(sin, [-w, w]);
  const jac = div([sq(k), b, c, nu].reduce(mul), [ct, sq(S.d), cp, sn, rate].reduce(mul));
  const factor = div([I(4), norm(cross(U, V)), jac, mu].reduce(mul), pi);
  const ci = ray[j][0] > 0 ? ray[j] : neg(ray[j]);
  if (!(ci[0] > 0 && factor[0] > 0 && nu[0] > 0 && mu[0] > 0 && finite(factor))) return fail('projection');
  const F = fresnel(c, n).map((x) => (through ? sq(sub(one, x)) : x)),
    T = fresnel(ci, I(plate.ior)).map((x) => div(sub(one, x), add(one, x)));
  if (![...F, ...T].every(finite) || F.some((x) => x[0] < 0) || T.some((x) => x[0] < 0))
    return fail('polarization');
  // Incoherent s/p axis rotation gives a convex mixture of the two pairings.
  const gains = [0, 1].map((i) => mul(I(0.5), add(mul(F[0], T[i]), mul(F[1], T[1 - i]))));
  const pol = [Math.min(...gains.map((x) => x[0])), Math.max(...gains.map((x) => x[1]))];
  const air = room.media[0],
    chord = through ? mul(mul(I(2), R), cos(div(b, n))) : I(0);
  // Clip the two external legs to the participating box. At least zero
  // and at most its diameter on each straight flight.
  function length(a, z) {
    let lo = I(0),
      hi = one;
    for (const i of axes) {
      const v = sub(z[i], a[i]);
      if (v[0] <= 0 && v[1] >= 0) {
        if (
          !(
            Math.min(a[i][0], z[i][0]) >= sub(I(air.center[i]), I(air.half[i]))[1] &&
            Math.max(a[i][1], z[i][1]) <= add(I(air.center[i]), I(air.half[i]))[0]
          )
        )
          lo = [lo[0], 1];
        continue;
      }
      const ends = [-1, 1].map((e) => ratio(sub(add(I(air.center[i]), I(e * air.half[i])), a[i]), v));
      if (v[1] < 0) ends.reverse();
      lo = lo.map((x, j) => Math.max(x, ends[0][j]));
      hi = hi.map((x, j) => Math.min(x, ends[1][j]));
    }
    return mul(
      sub(hi, lo).map((x) => Math.max(0, x)),
      norm(diff(z, a)),
    );
  }
  const distance = add(length(cell, E), length(X, Y));
  const bounds = axes.map((i) => {
    const tau = add(
      mul(add(I(air.scattering[i]), I(air.absorption[i])), distance),
      mul(add(I(glass.absorption?.[i] ?? 0), I(glass.scattering?.[i] ?? 0)), chord),
    );
    const beer = [beerEnclosure(Math.max(0, tau[1]))[0], beerEnclosure(Math.max(0, tau[0]))[1]];
    return [factor, pol, I(color[i]), I(plate.transmittance[i]), beer].reduce(mul);
  });
  if (!bounds.every(finite)) return fail('nonfinite');
  const fraction = (point) => cuts.reduce((v, cut) => Math.max(0, sub(add(I(v), I(cut(point))), one)[0]), 1);
  const lower = (v, p) => Math.max(0, mul(I(v), I(p))[0]);
  const partial = cuts.filter((cut) => cut(cell) < 1);
  // A single partial obstacle may be carried exactly as a joint
  // separating plane. Other obstacles must clear the entire product.
  const planes = partial.length === 1 && cuts.length === 1 ? partial[0].planes : undefined;
  const upper = (point) => {
    const f = Math.min(1, ...cuts.map((cut) => cut.upper(point)));
    return bounds.map((q) => (f ? mul(I(f), I(q[1]))[1] : 0));
  };
  const cap = upper(cell);
  return {
    upper,
    work,
    b,
    G,
    X,
    distance,
    visible,
    planes,
    fullLower: bounds.map((x) => x[0]),
    bounds: bounds.map(([a], c) => [lower(visible, a), cap[c]]),
    at: cuts.length
      ? (point) => {
          const v = fraction(point);
          return bounds.map(([a]) => lower(v, a));
        }
      : undefined,
  };
}

// A uniform lower on a physical receiver rectangle remains a function
// with finite support. Integrate its next projected height exactly. Its
// normalized centroid and variance give the same positive Jensen law
// accepted by arbitrary subsequent sheet transfers.
export function uniformSphereLanding(box, power) {
  return {
    box,
    read: () => power.slice(),
    send(source, g, target, color, sigma) {
      const widths = source.map(([a, b]) => sub(I(b), I(a)));
      const mean = source.map(([a, b]) => mul(I(0.5), add(I(a), I(b))));
      const h = mul(I(g.sign), sub(mean[g.b], g.targetBox[g.b]));
      if (
        !(h[0] > 0) ||
        (g.sign > 0 ? source[g.b][0] < g.targetBox[g.b][1] : source[g.b][1] > g.targetBox[g.b][0])
      )
        return;
      const mass = div(
        g.uv.reduce((v, j) => mul(v, widths[j]), h),
        pi,
      );
      let variance = I(0);
      for (const j of g.uv) {
        let v = div(sq(widths[j]), I(12));
        if (j === g.b) {
          const shift = div(mul(I(g.sign), v), h);
          mean[j] = add(mean[j], shift);
          v = sub(v, sq(shift));
        }
        variance = add(variance, v);
      }
      const height = { axis: g.a, sign: g.donorSign, plane: g.plane };
      const law = finish(target, height, mean, variance, mass, I(0));
      if (!law) return;
      const far = sqrt(add(law.v, sum(diff(target, law.center).map(sq))));
      return {
        ...law,
        gain: 1,
        power: power.map((p, c) =>
          Math.max(0, [I(p), I(color[c]), I(law.gain), beerEnclosure(mul(sigma[c], far)[1])].reduce(mul)[0]),
        ),
      };
    },
  };
}

// Directional derivative of the physical exit point X with respect to
// a source axis W. Differentiate the same phase implicitly, including
// the changing range and rotation plane. All quantities enclose the
// whole receiver and source product.
function exitDerivative(P, S, k, l, n, b, R, through, W, swap = false) {
  const D = dot(S.e, W),
    dS = S.e.map((x, i) => div(sub(W[i], mul(x, D)), S.d));
  const dl = neg(div(mul(l, D), S.d)),
    c = cos(b),
    ct = cos(mul(k, b)),
    cp = cos(mul(l, b));
  const sn = norm(cross(P.e, S.e)),
    dChi = neg(div(dot(P.e, dS), sn));
  const rate = sub(
    sub(sub(I(2), through ? div(mul(I(2), c), sqrt(sub(sq(n), sq(b)))) : I(0)), div(mul(k, c), ct)),
    div(mul(l, c), cp),
  );
  const di = div(add(through ? neg(dChi) : dChi, div(mul(b, dl), cp)), rate);
  const atS = through !== swap,
    A = atS ? S.e : P.e,
    B = atS ? P.e : S.e,
    O = axes.map(() => I(0));
  const dA = atS ? dS : O,
    dB = atS ? O : dS;
  const f = atS ? l : k,
    df = atS ? dl : I(0),
    t = mul(f, b),
    cth = cos(t);
  const da = sub(di, div(add(mul(df, b), mul(f, mul(c, di))), cth));
  const ca = add(mul(c, cth), mul(b, t)),
    sa = sub(mul(b, cth), mul(c, t));
  const ab = dot(A, B),
    dab = add(dot(dA, B), dot(A, dB));
  const L = B.map((x, i) => div(sub(x, mul(A[i], ab)), sn));
  const ds = mul(ab, dChi);
  return axes.map((i) => {
    const dL = div(sub(sub(sub(dB[i], mul(dA[i], ab)), mul(A[i], dab)), mul(L[i], ds)), sn);
    const direct = sub(mul(ca, dA[i]), mul(mul(sa, da), A[i]));
    const transverse = add(mul(sa, dL), mul(mul(ca, da), L[i]));
    return mul(R, add(direct, through ? neg(transverse) : transverse));
  });
}
// Exact area fraction above a line on [-1,1]^2. Integrate the
// trapezoidal density of a*u+b*v. Use the lower threshold and
// evaluate the appropriate tail or linear middle directly.
function prepareFraction(offset, dx, dy) {
  let base = offset;
  const [a, b] = [dx, dy]
    .map((q) => {
      const m = mid(q),
        r = sub(q, I(m));
      base = sub(base, I(Math.max(-r[0], r[1])));
      return Math.abs(m);
    })
    .sort((x, y) => y - x);
  const span = add(I(a), I(b)),
    gap = sub(I(a), I(b));
  const slope = a ? div(one, I(2 * a)) : undefined;
  const curve = b ? div(one, mul(I(8), mul(I(a), I(b)))) : undefined;
  return (shift) => {
    const h = I(add(base, shift)[0]);
    if (h[0] > span[1]) return 1;
    if (!a || h[0] <= -span[1]) return 0;
    let v;
    if (!b || Math.abs(h[0]) <= gap[0]) v = mul(add(h, I(a)), slope);
    else if (h[0] < -gap[1]) v = mul(sq(add(h, span).map((x) => Math.max(0, x))), curve);
    else if (h[0] > gap[1]) v = sub(one, mul(sq(sub(span, h)), curve));
    else {
      // Uncertain comparison at the shoulder. Monotonicity permits
      // lowering the offset to the nearer, proved lower shoulder.
      if (gap[0] < 0) return Math.max(0, mul(sq(add(I(-gap[1]), span).map((x) => Math.max(0, x))), curve)[0]);
      const z = h[0] < 0 ? I(-gap[1]) : I(gap[0]);
      v = h[0] < 0 ? mul(sq(add(z, span).map((x) => Math.max(0, x))), curve) : mul(add(z, I(a)), slope);
    }
    return finite(v) ? Math.max(0, Math.min(1, v[0])) : 0;
  };
}
function shadowLaw(P, k, n, C, R, S, l, b, through, Y, Y0, U, V, j, X, work, cell) {
  const origin = cell.map((x) => I(mid(x))),
    P0 = cone(origin, C),
    k0 = div(R, P0.d);
  const S0 = cone(Y0, C),
    l0 = div(R, S0.d);
  const chi = sub(mul(pi, I(0.5)), angle(div(dot(P0.axis, S0.axis), norm(cross(P0.axis, S0.axis)))));
  const w = add(P0.w, S0.w)[1],
    target = add(through ? sub(pi, chi) : chi, [-w, w]);
  const b0 = bracket(k0, l0, n, target, through, work);
  if (!b0) return () => undefined;
  const X0 = through
    ? endpoint(C, R, b0, cos(b0), l0, S0.e, P0.e, true)
    : endpoint(C, R, b0, cos(b0), k0, P0.e, S0.e, false);
  const deriv = [U, V].map((W) => ({ W, F: exitDerivative(P, S, k, l, n, b, R, through, W) }));
  for (const i of axes)
    deriv.push({
      W: axes.map(() => I(0)),
      F: exitDerivative(
        S,
        P,
        l,
        k,
        n,
        b,
        R,
        through,
        axes.map((a) => I(Number(i === a))),
        true,
      ),
    });
  const d = diff(Y, X),
    d0 = diff(Y0, X0);
  return (o) => {
    const O = axes.map((i) => I(mid(o[i])));
    const laws = [],
      limits = [],
      planes = [];
    function separate(row, anchor, base, gradient, price) {
      work.support = (work.support ?? 0) + 1;
      work.halfPlanes = (work.halfPlanes ?? 0) + 1;
      const offset = sub(base, I(price ?? o.supportVector(row, anchor)));
      const [du, dv, ...dp] = gradient;
      if (![du, dv, offset, ...dp].every(finite)) return;
      const highest = add(add(offset, dot(dp, diff(cell, origin))), add(mul(du, [-1, 1]), mul(dv, [-1, 1])));
      if (highest[1] <= 0) return;
      work.activePlanes = (work.activePlanes ?? 0) + 1;
      const fraction = prepareFraction(offset, du, dv);
      laws.push((delta) => fraction(dot(dp, delta)));
      planes.push({ offset, grad: gradient, origin });
    }
    for (const i of axes)
      if (i !== j) {
        const slope = ratio(d[i], d[j]),
          m0 = ratio(d0[i], d0[j]);
        const row = axes.map((a) => (a === j ? neg(slope) : I(Number(a === i))));
        const base = sub(sub(X0[i], O[i]), mul(m0, sub(X0[j], O[j])));
        const grad = deriv.map(({ W, F }) => {
          const dm = ratio(sub(sub(W[i], F[i]), mul(slope, sub(W[j], F[j]))), d[j]);
          return sub(sub(F[i], mul(slope, F[j])), mul(dm, sub(X[j], O[j])));
        });
        // If the whole bundle crosses the full depth of this obstacle
        // inside its longitudinal core, lying between the two supports
        // suffices for interception. Price the two ways of escaping.
        const t = ratio(sub(o[j], X[j]), d[j]),
          axis = 3 - i - j;
        if (o.innerSection && t[0] > 0 && t[1] < 1) {
          const travel = add(X[axis], mul(t, d[axis]));
          const inner = [row, row.map(neg)].map((r) => o.innerSection(r, O, axis, travel));
          if (inner.every(Number.isFinite)) {
            work.innerSections = (work.innerSections ?? 0) + 1;
            const inside = inner.map((h, e) => {
              const orient = (x) => (e ? x : neg(x));
              const fraction = prepareFraction(add(I(h), orient(base)), orient(grad[0]), orient(grad[1]));
              return (delta) => fraction(orient(dot(grad.slice(2), delta)));
            });
            limits.push((delta) => {
              const [a, b] = inside.map((f) => f(delta));
              return a === 1 && b === 1 ? 0 : Math.min(1, sub(sub(I(2), I(a)), I(b))[1]);
            });
          }
        }
        for (const sign of [1, -1]) {
          const orient = (x) => (sign > 0 ? x : neg(x));
          separate(row.map(orient), O, orient(base), grad.map(orient));
        }
      }
    // At a finite end the separating direction may be oblique in
    // both transverse coordinates. For each core edge e, e cross d
    // is normal to both the edge and the entire physical ray. Carry
    // its moving line moment and derivative with the same exit.
    if (!limits.length && o.coreDirections)
      for (const edge of o.coreDirections) {
        for (const v of [edge, edge.map(neg)]) {
          const row = cross(v, d),
            { origin: anchor, support } = o.relativeSupport(row, edge);
          const base = dot(cross(v, d0), diff(X0, anchor));
          const grad = deriv.map(({ W, F }) => add(dot(row, F), dot(cross(v, diff(W, F)), diff(X, anchor))));
          separate(row, anchor, base, grad, support);
        }
      }
    const cut = (point) => {
      const delta = diff(point, origin);
      return Math.max(0, ...laws.map((f) => f(delta)));
    };
    cut.upper = (point) => Math.min(1, ...limits.map((f) => f(diff(point, origin))));
    cut.planes = planes;
    return cut;
  };
}

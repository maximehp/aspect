import { prepareReflectedSpread, azimuthFraction, frontRelay, unfoldPlane } from './reflected-spread.js';
// A collective comparison for a clear homogeneous sphere. Retain a
// divergent part of the transmitted pupil and pay for the entire remaining
// response by passivity. All dimensional lengths below use sphere radii.
import { interval as I, add, mul, div, sqrt, pi, angle } from '../elementary-interval.js';
const one = I(1),
  two = I(2),
  axes = [0, 1, 2];
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const delta = (a, b) => a.map((x, j) => sub(x, b[j]));
const dot = (a, b) => a.reduce((s, x, j) => add(s, mul(x, b[j])), I(0));
const sq = (x) => mul(x, x);
const norm = (v) =>
  sqrt(v.reduce((s, x) => add(s, sq([Math.max(0, x[0], -x[1]), Math.max(-x[0], x[1])])), I(0)));
const asin = (x) => angle(div(x, sqrt(sub(one, sq(x)))));
const cross = (a, b) =>
  axes.map((i) => {
    const j = (i + 1) % 3,
      k = (i + 2) % 3;
    return sub(mul(a[j], b[k]), mul(a[k], b[j]));
  });
// For either polarization the primary has weight at least (1-Rs)^2
// before absorption. Assign absorbed probability to darkness. With
// t=(sqrt(mu²+n²-1)-mu)/sqrt(n²-1), Rs=t^4. Integrate 2Rs-Rs² in
// projected disk measure 2 mu dmu. Include the entire grazing annulus.
export function remainingDisk(index, minimum) {
  const a = sub(sq(index), one);
  function primitive(mu) {
    const t = div(sqrt(a), add(sqrt(add(sq(mu), a)), mu)),
      x = sq(t),
      y = mul(sq(x), x);
    return mul(div(a, two), add(sub(x, div(y, two)), div(mul(y, sq(x)), I(10))));
  }
  return add(sq(minimum), sub(primitive(minimum), primitive(one)))[1];
}
export function prepareFan(ball) {
  const R = ball.box.sphere.radius,
    n = I(ball.clear.material.ior);
  const minimum = I(0.25),
    u = sqrt(sub(one, sq(minimum))),
    i = asin(u),
    remainder = remainingDisk(n, minimum);
  // The angular bisector is only a comparison. Charge the entire
  // inner disk once across all owners when a focal crossing needs it.
  const inner = div(sub(one, minimum), two),
    b0 = sqrt(inner),
    a0 = sqrt(sub(one, inner));
  const r0 = div(b0, n),
    cr = sqrt(sub(one, sq(r0)));
  const sinD = sub(mul(b0, cr), mul(a0, r0)),
    cosD = add(mul(a0, cr), mul(b0, r0));
  const twiceSin = mul(two, mul(sinD, cosD)),
    twiceCos = sub(sq(cosD), sq(sinD));
  function domain(box) {
    const p = delta(box, ball.center).map((x) => div(x, R)),
      S = norm(p)[0];
    return { p, S, L: S > 1 ? sqrt(sub(sq(I(S)), one))[0] : 0 };
  }
  function view(cell, normal) {
    const v = delta(ball.center, cell),
      D = norm(v),
      k = div(R, D);
    if (!(n[0] > 1 && k[0] > 0 && k[1] < 1)) return;
    const axis = v.map((x) => div(x, D)),
      bend = div(two, n),
      c = sub(sub(two, bend), k);
    if (!(c[0] > 0)) return;
    // The selected annulus boundary only sets the comparison. Both sides
    // are charged, even for arbitrarily many reflected turns.
    const turn = sub(mul(two, sub(i, asin(div(u, n)))), asin(mul(k, u)));
    const cosine = sub(one, div(sq(turn), two))[0];
    if (!(cosine > 0)) return;
    const negative = Math.max(0, mul(sub(one, c), i)[1]);
    const cap = Math.min(1, add(I(Math.max(0, dot(normal, axis)[1])), k)[1]);
    if (!(cap > 0)) return;
    const projected = div(mul(I(cap), sq(k)), sqrt(sub(one, sq(k))))[1];
    // At radius S the polar angle is turn(b)-asin(b/S). Beyond the
    // common focus it increases at rate >= c-1/sqrt(S²-1). Its sine
    // is >= 2/pi times that rate times b. The second spreading factor
    // is >= sqrt(S²-1)c-1. Both are needed for area and volume.
    function far(S) {
      if (!(S > 1)) return 0;
      const L = sqrt(sub(sq(I(S)), one)),
        rate = sub(c, div(one, L));
      if (!(rate[0] > 0)) return 0;
      return Math.max(0, mul(mul(div(two, pi), I(S)), mul(rate, sub(mul(L, c), one)))[0]);
    }
    function landing({ p, S }) {
      const z = dot(p, axis);
      if (z[1] < 0) return { absent: true };
      const distant = far(S);
      // Positive axial depth. The signed transverse radius y starts above
      // -negative and increases. If |y|>=H>negative then y is positive.
      // Convexity gives b*turn' >= turn >= sin(turn), hence the radial
      // spreading factor x*turn'-1 >= y/b+cos(turn)-1.
      const transverse = p.map((x, j) => sub(x, mul([Math.max(0, z[0]), z[1]], axis[j])));
      const H = norm(transverse)[0];
      const near =
        H > negative ? Math.max(0, mul(I(H), I(Math.max(0, sub(add(I(H), I(cosine)), one)[0])))[0]) : 0;
      return { jacobian: Math.max(near, distant), positive: near > 0 || distant > 0, p };
    }
    function relay(box) {
      const t = landing(box);
      if (t.absent) return 0;
      if (!t.positive) return 1;
      // Positive transverse radius fixes the meridian sign. Enclose its
      // azimuth by a disk about the box centre projected perpendicular to V.
      const center = t.p.map(([l, h]) => I(l / 2 + h / 2)),
        radius = norm(delta(t.p, center));
      const distance = norm(cross(center, axis));
      if (distance[0] > radius[1]) {
        const fraction = asin(div(radius, distance));
        if (Number.isFinite(fraction[1])) return Math.min(0.5, div(fraction, pi)[1]);
      }
      return cross(t.p, axis).some(([l, h]) => l > 0 || h < 0) ? 0.5 : 1;
    }
    let slope;
    function beyondFold({ p }) {
      // delta(i) convex, 0<=delta<=i throughout the primary core.
      // b delta'(b) >= delta*tan(i)/i >= tan(delta).
      // Thus sin(delta)/b increases, and the radial derivative
      // x delta'-1 is at least y/b whenever y>=0.
      if (turn[1] > i[0]) return 0;
      if (!slope) {
        const s = mul(k, b0),
          v = sqrt(sub(one, sq(s)));
        slope = div(sub(mul(twiceSin, v), mul(twiceCos, s)), b0);
      }
      let best = 0;
      for (const j of axes) {
        const sign = p[j][0] > 0 ? 1 : -1;
        const d = mul(I(sign), p[j])[0],
          A = mul(I(sign), axis[j]);
        if (!(d > 0)) continue;
        // Exit transverse radius <= negative. A support strictly
        // beyond the exit must be approached with positive normal speed.
        const transverse = sqrt(I(Math.max(0, sub(one, sq(A))[0])));
        const gap = Math.max(0, sub(transverse, I(negative))[0]);
        const depth = sub(one, div(sq(I(gap)), two))[1];
        if (!(d > depth)) continue;
        // At the landing, y/b times normal speed is
        // depth * sin(delta)/b - A. Normal speed <= 1.
        const y = Math.max(0, sub(mul(I(d), slope), A)[0]);
        best = Math.max(best, sq(I(y))[0]);
      }
      return best;
    }
    const split = 2 / c[0],
      gas = far(split);
    if (!(gas > 0 && Number.isFinite(remainder) && Number.isFinite(projected))) return;
    return {
      axis,
      beyondFold,
      inner: inner[1],
      k,
      far,
      projected,
      remainder,
      rate: c[0],
      landing,
      relay,
      nearLength: mul(I(split), R)[1],
      area: mul(pi, sq(R))[0],
      gas,
    };
  }
  return { domain, view };
}
// One absorption budget is shared by all diffuse owners and air. A
// transverse area perpendicular to a ray is no larger than surface area.
export function prepareSphereSpreading(ball, donors, medium, room) {
  const { domain, view } = prepareFan(ball);
  // Directional coatings can dominate an entire suffix even when the
  // forward hemisphere excludes them. Resolve those supports first.
  const sorted = donors
    .map((d) => ({ ...domain(d.box), price: d.price, glossy: d.glossy }))
    .sort((a, b) => Number(b.glossy) - Number(a.glossy) || a.L - b.L);
  const front = prepareReflectedSpread(
    I(ball.clear.material.ior),
    I(0.25),
    sorted,
    medium,
    mul(pi, sq(ball.box.sphere.radius)),
  );
  const targets = ball.relays.map((r) => domain(r.target.box));
  // For the whole distant suffix J/b >= (2/pi) L² (c-1/Lmin)².
  // Keep its largest absorption reward divided by L², per channel.
  let suffix = [0, 0, 0];
  for (let j = sorted.length - 1; j >= 0; j--) {
    const d = sorted[j];
    if (d.glossy || !(d.L > 0)) break;
    suffix = d.price.map((p, c) => Math.max(suffix[c], div(I(p), sq(I(d.L)))[1]));
    d.suffix = suffix;
  }
  const n = I(ball.clear.material.ior);
  const unfold = ball.relays.map(
    (r) =>
      room &&
      unfoldPlane(
        room.planes.find((p) => p.i === r.id),
        ball,
        domain,
        room.bodies,
        room.planes,
        room.emitters,
        donors,
        medium,
      ),
  );
  return function read(cell, normal) {
    const g = view(cell, normal);
    if (!g) return;
    const reward = [0, 0, 0];
    let individual = 0,
      focal = 0;
    for (const d of sorted) {
      if (d.suffix && mul(I(d.L), I(g.rate))[0] >= 2) {
        const rate = sub(I(g.rate), div(one, I(d.L)));
        const factor = div(pi, mul(two, sq(rate)));
        if (axes.every((c) => mul(I(d.suffix[c]), factor)[1] <= reward[c])) break;
      }
      individual++;
      const target = g.landing(d);
      if (target.absent) continue;
      if (!(target.jacobian > 0)) {
        target.jacobian = g.beyondFold(d);
        if (!(target.jacobian > 0)) return;
        focal++;
      }
      for (const c of axes) reward[c] = Math.max(reward[c], div(I(d.price[c]), I(target.jacobian))[1]);
    }
    const azimuth = targets.map((t) => azimuthFraction(g.axis, t.p));
    const relays = targets.map(g.relay);
    const reflected = front.price(g.k);
    const alternatives = targets.map((t, j) => {
      const primary = g.landing(t).positive ? Math.min(relays[j], azimuth[j]) : relays[j];
      return {
        share: add(I(primary), I(frontRelay(g.axis, g.k, t, front.mass.front, n)))[1],
        through: primary > 0 ? unfold[j]?.(g, front.mass, n) : undefined,
      };
    });
    const channels = axes.map((c) => {
      const s = medium.scattering[c],
        a = medium.absorption[c];
      if (s && !(a > 0)) return;
      const volume = s ? div(I(s), mul(mul(I(4), pi), mul(I(a), I(g.gas))))[1] : 0;
      const price = div(I(Math.max(volume, div(I(reward[c]), pi)[1])), I(g.area))[1];
      const gas = mul(I(s), I(g.nearLength))[1];
      const relay = ball.relays.reduce((v, r, j) => add(v, mul(I(relays[j]), I(r.gain[c]))), I(0))[1];
      if (![price, gas, relay].every(Number.isFinite)) return;
      let joint;
      if (reflected && Number.isFinite(reflected[c] + front.mass.front + front.mass.residual)) {
        // On positive transverse primary landings only one azimuth
        // sign is possible. Otherwise retain the full primary allowance.
        const turns = alternatives.map(({ share, through }, j) => {
          const gain = I(ball.relays[j].gain[c]);
          const whole = mul(I(share), gain)[1];
          if (!through) return { whole };
          const next = mul(I(through.turns), gain)[1],
            price = mul(I(through.price[c]), gain)[1];
          return Number.isFinite(price + next) && next < whole
            ? { whole, next, price, count: through.next }
            : { whole };
        });
        joint = {
          price: add(I(price), I(reflected[c]))[1],
          turns,
          residual: focal ? add(I(front.mass.residual), I(g.inner))[1] : front.mass.residual,
        };
      }
      return { price, gas, relay, joint };
    });
    return {
      projected: g.projected,
      focal,
      remainder: focal ? 1 : g.remainder,
      relays,
      channels,
      individual,
      total: sorted.length,
    };
  };
}

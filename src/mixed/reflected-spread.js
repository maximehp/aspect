// Forward reflected pencil from any exterior observer. Its landing
// determinant never folds. A single area/volume price therefore covers
// arbitrary redistributed supply, including hidden and repeated returns.
import { interval as I, add, mul, div, sqrt, angle, pi } from '../elementary-interval.js';
const one = I(1),
  two = I(2),
  zero = I(0);
const sub = (a, b) => add(a, [-b[1], -b[0]]),
  sq = (x) => mul(x, x);
const dot = (a, b) => a.reduce((s, x, j) => add(s, mul(x, b[j])), zero);
const cross = (a, b) =>
  a.map((_, i) => {
    const j = (i + 1) % 3,
      k = (i + 2) % 3;
    return sub(mul(a[j], b[k]), mul(a[k], b[j]));
  });
// The exterior meridian of a ray is fixed through every spherical
// return. For a single known transverse sign price only the azimuth
// interval subtended by the actual box. Use the other sign separately.
export function azimuthFraction(axis, p) {
  const mid = p.map(([l, h]) => I(l / 2 + h / 2));
  const side = cross(axis, mid),
    front = cross(side, axis);
  const along = dot(front, p);
  if (!(along[0] > 0)) return 1;
  const a = angle(div(dot(side, p), along));
  return Number.isFinite(a[1] - a[0]) ? Math.min(0.5, div(sub(I(a[1]), I(a[0])), mul(two, pi))[1]) : 1;
}
// t=(sqrt(mu²+n²−1)−mu)/sqrt(n²−1), Rs=t^4.
// Integrate front Rs on the full disk. Charge internal returns by
// F(1−F) <= Rs(1−Rs) where Rs<=1/2, otherwise by Rs.
// Outside the transmitted core charge unit mass for all nonfront exits.
export function reflectedMass(n, minimum) {
  const a = sub(sq(n), one);
  function end(mu) {
    const t = div(sqrt(a), add(sqrt(add(sq(mu), a)), mu)),
      u = sq(t),
      s = sq(u),
      v = mul(u, s);
    return {
      s,
      front: mul(div(a, two), sub(div(u, two), div(v, I(6)))),
      second: mul(div(a, two), sub(div(v, I(6)), div(mul(v, s), I(10)))),
    };
  }
  const edge = end(zero),
    cut = end(minimum),
    pole = end(one);
  const front = sub(edge.front, pole.front);
  const correction = cut.s[1] <= 0.5 ? sub(cut.second, pole.second) : zero;
  const residual = add(sq(minimum), sub(sub(cut.front, pole.front), correction));
  return { front: front[1], residual: residual[1] };
}
// Radius S, longitudinal x>=sqrt(1-b²)=a. The polar angle from
// the observer side is psi=2i-asin(k b)-asin(b/S). It increases
// strictly with b. sin(psi)>=min((1-k)b,2ab).
// The radial factor x(2/a-k/cos(view))-1 >= (1-k)x/a.
// At entry transverse distance >= (1-k)b and grows along the ray.
// Hence J/b >= (1-k)^2 max(1,S sqrt(S²-1)) everywhere.
// Projecting onto an actual surface can only reduce pushed density.
export function prepareReflectedSpread(n, minimum, donors, medium, area) {
  const mass = reflectedMass(n, minimum);
  const reward = [0, 0, 0];
  for (const d of donors) {
    const separation = I(Math.max(1, mul(I(d.S), I(d.L))[0]));
    for (let c = 0; c < 3; c++) reward[c] = Math.max(reward[c], div(I(d.price[c]), mul(pi, separation))[1]);
  }
  const base = reward.map((r, c) => {
    const s = medium.scattering[c],
      a = medium.absorption[c];
    if (s && !(a > 0)) return Infinity;
    const gas = s ? div(I(s), mul(mul(I(4), pi), I(a)))[1] : 0;
    return div(I(Math.max(r, gas)), area)[1];
  });
  return {
    mass,
    base,
    price(k) {
      if (!(k[1] < 1)) return;
      return base.map((x) => div(I(x), sq(sub(one, k)))[1]);
    },
  };
}

// A planar reflection preserves area, volume and the entire incident
// pencil after unfolding. Far from its focus, the transmitted pencil
// therefore prices redistributed light behind the plane exactly as
// before it. Only a further redirect retains the full brightness price.
const axes = [0, 1, 2];
const delta = (a, b) => a.map((x, j) => sub(x, b[j]));
const signed = (g, p) => dot(g.unit, delta(p, g.origin));
const magnitude = (x) => I(Math.max(Math.abs(x[0]), Math.abs(x[1])));
const norm = (p) => sqrt(p.reduce((v, x) => add(v, sq(magnitude(x))), zero));
function image(g, p) {
  const h = signed(g, p);
  return p.map((x, j) => sub(x, mul(two, mul(h, g.unit[j]))));
}
function section(p) {
  const w = p.map(([l, h]) => sub(I(h), I(l)));
  // Flux through a box first crosses one of its six faces. The
  // directions vary over the face, so include both opposite faces.
  return mul(
    two,
    axes.reduce((s, j) => add(s, mul(w[j], w[(j + 1) % 3])), zero),
  );
}
export function frontRelay(axis, k, t, mass, n) {
  const az = azimuthFraction(axis, t.p);
  let cap = mul(I(az), I(mass))[1];
  if (!(t.S > 1)) return cap;
  // Outward directions from reflection to observer and destination
  // are in cones of half angle asin(k) and asin(1/S). Their sum
  // projects onto -axis with length at most twice incidence cosine.
  const z = dot(axis, t.p),
    S = norm(t.p);
  const cos = Math.max(-1, div(sub(zero, z), [t.S, S[1]])[0]);
  const w = div(one, I(t.S)),
    root = (x) => I(sqrt(I(Math.max(0, sub(one, sq(x))[0])))[0]);
  const along = add(I(cos), mul(I(-2), I(sqrt(I(Math.max(0, div(sub(one, root(w)), two)[1])))[1])));
  const mu = I(Math.max(0, div(add(root(k), along), two)[0]));
  const a = sub(sq(n), one),
    u = div(sqrt(a), add(mu, sqrt(add(a, sq(mu)))));
  const F = sq(sq(u));
  const J = mul(sq(sub(one, k)), I(Math.max(1, mul(I(t.S), I(t.L))[0])));
  const byArea = div(mul(F, section(t.p)), mul(pi, J))[1];
  if (Number.isFinite(byArea)) cap = Math.min(cap, byArea);
  return cap;
}
export function unfoldPlane(plane, ball, domain, bodies, planes, emitters, donors, medium) {
  if (!plane || !emitters) return;
  const g = plane.g,
    R = ball.box.sphere.radius,
    h = signed(g, ball.box);
  const same = (p) => mul(h, signed(g, p))[1] >= 0;
  // A reflected line can only reach a source on its starting side.
  // Leave that case with the original comparison.
  if (emitters.some((e) => same(e.box))) return;
  const d = signed(g, ball.center),
    S = div(I(Math.max(0, d[0], -d[1])), R)[0];
  if (!(S > 1)) return;
  const L = sqrt(sub(sq(I(S)), one))[0],
    area = mul(pi, sq(R));
  const next = [...bodies.map((b) => b.box), ...planes.filter((p) => p !== plane).map((p) => p.g.box)]
    .filter(same)
    .map((box) => domain(image(g, box)));
  const prices = axes.map((c) => {
    const s = medium.scattering[c],
      a = medium.absorption[c];
    if (s && !(a > 0)) return Infinity;
    const gas = s ? div(I(s), mul(mul(I(4), pi), I(a)))[1] : 0;
    const matte = div(I(Math.max(0, ...donors.filter((d) => same(d.box)).map((d) => d.price[c]))), pi)[1];
    return div(I(Math.max(gas, matte)), area)[1];
  });
  return (view, mass, n) => {
    const primary = view.far(S);
    if (!(primary > 0)) return;
    const reflected = mul(sq(sub(one, view.k)), I(Math.max(1, mul(I(S), I(L))[0])))[0];
    if (!(reflected > 0)) return;
    let turns = zero;
    for (const t of next) {
      // The enclosing box can straddle the plane. Price its first face
      // only at the separation certified for that whole box.
      const J = view.far(t.S);
      const forward = view.landing(t).absent
        ? 0
        : Math.min(azimuthFraction(view.axis, t.p), J > 0 ? div(section(t.p), mul(pi, I(J)))[1] : 1);
      const back = frontRelay(view.axis, view.k, t, mass.front, n);
      turns = add(turns, add(I(forward), I(back)));
    }
    const price = prices.map((x) => mul(I(x), add(div(one, I(primary)), div(one, I(reflected))))[1]);
    return { turns: turns[1], price, next: next.length, primary, reflected };
  };
}

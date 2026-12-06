// All lines between the two bodies have their oriented directions
// in one cone. Bound its sine by enclosing their displacement set in
// a ball. The clear sphere contributes its physical radius directly.
import { interval as I, add, mul, div, sqrt, beerEnclosure } from '../elementary-interval.js';
const one = I(1);
const sub = (x, y) => add(x, [-y[1], -y[0]]);
const square = (x) => mul(x, x);
const norm = (x) => sqrt(x.map(square).reduce(add));
export function reversalLimit(ball, other) {
  const n = ball.clear?.material.ior;
  if (!(n >= 1) || !ball.box.sphere) return;
  const delta = other.box.map((r, j) => sub(mul(I(0.5), add(I(r[0]), I(r[1]))), ball.center[j]));
  const extent = other.box.map((r) => mul(I(0.5), sub(I(r[1]), I(r[0]))));
  const sine = div(add(I(ball.radius), norm(extent)), norm(delta));
  // At every incidence the direct refracted turn is <= pi-2 asin(1/n).
  // Returning to the other body requires at least pi-2 beta.
  if (!(mul(I(n), sine)[1] < 1)) return;
  // Front reflection can reverse only at incidence <= beta. Its
  // larger Fresnel eigenvalue is monotone there. Per polarization the
  // complete delayed transmitted power is (1-F)*F, even at grazing
  // by continuity. Absorption and other stops can only reduce this.
  const c = sqrt(sub(one, square(sine)));
  const h = sqrt(sub(square(I(n)), square(sine)));
  const F = square(div(sub(h, c), add(h, c)))[1];
  const fraction = Math.max(0.25, mul(I(2), I(F))[1]);
  if (fraction < 1) return { sine: sine[1], fraction };
}

// Affine upper costs a+bX, where X pays for every future exterior
// launch starting at a redirect. Close positive inequalities directly.
const plus = ([a, b], [c, d]) => [add(a, c), add(b, d)];
const scale = (w, row) => row.map((x) => mul(w, x));
const fixed = ([a, b]) => {
  const loss = sub(one, b);
  return loss[0] > 0 ? div(a, loss)[1] : Infinity;
};
const X = [I(0), one],
  unit = [one, I(0)];

export function launchRenewal(distance, scattering, absorption, rho, p, pair) {
  const sigma = add(I(scattering), I(absorption));
  const alpha = scattering ? div(I(scattering), sigma) : I(0);
  if (!(alpha[1] < 1 && rho < 1 && p >= 0 && p <= 1)) return Infinity;
  const survival = (d) =>
    I(d === Infinity ? 0 : Math.min(1, beerEnclosure(Math.max(0, mul(sigma, I(d))[0]))[1]));
  const t = survival(distance),
    u = pair ? survival(pair.other) : t;
  const D = scale(I(rho), plus(unit, X));
  const q = sub(one, I(p)),
    base = plus(unit, scale(I(p), X));
  // A=alpha*(1+pX+(1-p)max(A,D)). At the final X one of these
  // two affine rows is active everywhere. All other costs increase in A.
  const gas = [scale(div(alpha, sub(one, mul(alpha, q))), base), scale(alpha, plus(base, scale(q, D)))];
  let bound = 0;
  for (const A of gas) {
    // An unobstructed connector survives with probability <= v.
    // Extinction before that event pays at most A. A material stop
    // instead pays D. Include the nonredirecting alternative separately.
    const flight = (v, next) => plus(unit, plus(scale(sub(one, v), A), scale(v, next)));
    const long = [plus(unit, D), plus(unit, A), flight(u, X)];
    for (const L of long) {
      bound = Math.max(bound, fixed(L));
      if (!pair) continue;
      // Only the closest pair can use a short connector. Write F for
      // its affine flight cost. P starts at the other owner, B at
      // the sphere after arriving from P. A free sphere launch pays
      // max(L,F(P)). P<=max(L,F(B)), B<=max(L,f F(P)+(1-f)L).
      // Eliminate the two short turns together, including every repeat.
      const F = (next) => flight(t, next),
        f = I(pair.fraction);
      const loop = F(plus(scale(f, F([I(0), I(0)])), scale(sub(one, f), L)));
      const loss = sub(one, mul(f, square(t)));
      if (!(loss[0] > 0)) return Infinity;
      for (const P of [L, F(L), scale(div(one, loss), loop)]) {
        bound = Math.max(bound, fixed(P), fixed(F(P)));
      }
    }
  }
  return bound;
}

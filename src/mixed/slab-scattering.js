// Between facing parallel Lambertian elements, the two projected inverse
// squares are 2π times half-space Poisson kernels. Lateral convolution adds
// their heights. Removing obstacles gives an upper even for a blocked chord.
// This covers only the specified incident drive, with no intervening surface.
import { interval as I, add, mul, div, sqrt, logRatio, beerEnclosure, pi } from '../elementary-interval.js';
import { parallelLength } from './reciprocal-aperture.js';
const channels = [0, 1, 2],
  zero = I(0),
  one = I(1),
  sub = (a, b) => add(a, [-b[1], -b[0]]);
const scale = (x, k) => mul(x, I(k));
const square = (x) => mul(x, x);
const distance = (x, y) =>
  sqrt(
    x.reduce((s, r, j) => {
      const [a, b] = sub(r, y[j]),
        l = Math.max(a, -b, 0),
        h = Math.max(-a, b);
      return add(s, [square(I(l))[0], square(I(h))[1]]);
    }, zero),
  );
const asinh = (x) => {
  const u = add(x, sqrt(add(one, square(x))));
  return logRatio(one, u, sub(u, one));
};
// For vertical separation a, lateral separation d and r²=a²+d²,
// int_0^L (r²+u²)^(-3/2) du = L/(r² sqrt(L²+r²)).
// L >= 1/(2 sigma) pays for the truncation by Beer, since the log
// derivative of sqrt(1+r²/L²) is at most 1/(2L). Each integrand
// is 2π P_t(d)/t with t=hypot(a,u). Integrating its lateral mass over
// the centred air height interval maximizes the vertical row sum.
export function airMixture(half, scatter, sigma) {
  if (!scatter) return 0;
  if (!(half > 0 && sigma[0] > 0)) return Infinity;
  const h = I(half),
    L = div(I(0.5), sigma);
  return mul(I(scatter), add(mul(h, asinh(div(L, h))), mul(L, asinh(div(h, L)))))[1];
}
// Mixed fourth derivative is 1/hypot(x,y), locally integrable even
// across contact. x*y²*asinh(x/y) increases in both nonnegative
// arguments, including its zero limit. Signed endpoints integrate both
// finite rectangles without choosing a separation from their overlap.
export function flatPotential(a, b) {
  const abs = ([l, h]) => [Math.max(0, l, -h), Math.max(-l, h)];
  function term(x, y) {
    const at = (u, v) => (u && v ? mul(mul(I(u), square(I(v))), asinh(div(I(u), I(v)))) : zero);
    return [at(x[0], y[0])[0], at(x[1], y[1])[1]];
  }
  let total = zero;
  for (let mask = 0; mask < 16; mask++) {
    const [i, j, k, l] = [0, 1, 2, 3].map((n) => (mask >> n) & 1);
    const x = a[0][i] === b[0][j] ? zero : abs(sub(I(a[0][i]), I(b[0][j]))),
      y = a[1][k] === b[1][l] ? zero : abs(sub(I(a[1][k]), I(b[1][l])));
    if (!x[1] && !y[1]) continue;
    const r2 = add(square(x), square(y));
    const F = sub(scale(add(term(x, y), term(y, x)), 0.5), div(mul(r2, sqrt(r2)), I(6)));
    total = (i + j + k + l) % 2 ? sub(total, F) : add(total, F);
  }
  return total;
}
// Translate all scatter sites together along the common normal.
// Integrating t/(r²+t²)^(3/2) over that translation leaves at most 1/(2R).
// Anchor the remaining heights at their minimum. Each nonempty arm
// starts at one end of a slab and thereafter pays the centred row norm.
export function translatedTail(half, scatter, sigma) {
  if (!scatter) return 0;
  const q = airMixture(half, scatter, sigma),
    end = airMixture(2 * half, scatter, sigma) / 2;
  if (!(q < 1 && Number.isFinite(end))) return Infinity;
  const arm = div(I(end), sub(one, I(q)));
  return add(scale(arm, 2), square(arm))[1];
}
export function slabScattering(g, drive, box, area, color, medium, sigma, inside) {
  const same = g.a === g.b && g.sign === g.donorSign;
  const j = g.a,
    H = j === g.b && !same ? g.height(box) : undefined;
  const parallel = H && H[0] > 0;
  if (!(area[0] > 0)) return;
  const half = I(medium.half[j]),
    center = I(medium.center[j]);
  const extent = mul(I(2), half)[1];
  const span = (plane, sign) => Math.max(0, Math.min(extent, add(half, mul(I(sign), sub(center, plane)))[1]));
  // Integrate either first or last vertical coordinate last. Symmetry
  // allows the smaller extent. Intermediate sites may leave the gap.
  const width = I(Math.min(span(g.plane, g.donorSign), span(box[j], g.sign)));
  const contained = (x) => x.every(([a, b], i) => inside[i][0] <= a && b <= inside[i][1]);
  // All orientations. Free-space convolution of two inverse squares
  // gives π³/R. Each projected endpoint costs a second angular moment
  // (1+cos²)/4 under this measure. Later steps contract the 1/R
  // potential by Newton's shell identity. See slab-scattering.md.
  const diameter = scale(sqrt(medium.half.reduce((s, h) => add(s, square(I(h))), zero)), 2);
  const outer = medium.half.map((h, i) => add(I(medium.center[i]), [-h, h]));
  const radial = channels.map((c) => {
    if (!medium.scattering[c]) return zero;
    const T = beerEnclosure(mul(sigma[c], diameter)[1]);
    return div(scale(sub(one, T), medium.scattering[c]), sigma[c]);
  });
  const result = channels.map((c) => ({
    ratio: parallel ? airMixture(medium.half[j], medium.scattering[c], sigma[c]) : undefined,
    translated: same ? translatedTail(medium.half[j], medium.scattering[c], sigma[c]) : undefined,
    radialRatio: radial[c][1],
    single: 0,
    later: 0,
  }));
  let endpoints = 0;
  const tail = (m, q) => {
    const gap = sub(one, q);
    return gap[0] > 0 ? div(mul(m, q), gap)[1] : Infinity;
  };
  for (const { box: launch, unit } of drive) {
    const length = parallel
      ? parallelLength(
          H,
          g.uv.map((i) => launch[i]),
          g.uv.map((i) => box[i]),
        )
      : undefined;
    if (parallel || same) endpoints += 16;
    const planar = same
      ? flatPotential(
          g.uv.map((i) => launch[i]),
          g.uv.map((i) => box[i]),
        )
      : undefined;
    const R = distance(launch, box),
      filled = contained(launch) && contained(box);
    const loss = parallel ? div(mul(width, R), square(H)) : undefined;
    const A = g.uv.reduce((s, i) => mul(s, sub(I(launch[i][1]), I(launch[i][0]))), one);
    // The centred disk maximizes the integral at fixed area, including
    // contact. Use distance too when positive.
    const potential = I(Math.min(scale(sqrt(mul(pi, A)), 2)[1], R[0] > 0 ? div(A, R)[1] : Infinity));
    const rms = (i) => {
      const d = sub(launch[i], box[i]);
      const cosine = R[0] > 0 ? Math.min(1, div(I(Math.max(-d[0], d[1])), R)[1]) : 1;
      return scale(sqrt(add(one, square(I(cosine)))), 0.5);
    };
    const n = rms(j),
      m = rms(g.b);
    for (const c of channels) {
      if (!unit[c] || !color[c] || !medium.scattering[c] || (!width[0] && parallel)) continue;
      const s = result[c],
        factor = scale(scale(I(unit[c]), color[c]), medium.scattering[c]);
      const free = scale(mul(mul(factor, pi), potential), 0.25);
      const beer = filled ? beerEnclosure(Math.max(0, mul(sigma[c], R)[0])) : one;
      let single = mul(free, mul(n, m))[1];
      // The first cosine is relative to an intermediate collision,
      // whose direction is unknown. Use the supremum 1/sqrt(2).
      // By reciprocity finish inside the medium when possible. If
      // both ends can lie outside, omit final Beer and integrate out
      // to the farthermost possible collision on that last shell.
      const final =
        contained(launch) || contained(box)
          ? radial[c]
          : scale(I(Math.min(distance(outer, launch)[1], distance(outer, box)[1])), medium.scattering[c]);
      const gap = sub(one, radial[c]);
      let later = gap[0] > 0 ? div(mul(mul(free, sqrt(I(0.125))), final), gap)[1] : Infinity;
      if (H && H[1] <= 0) single = 0;
      if (same) {
        const mean = div(planar, area)[1];
        const P = Number.isFinite(mean) && mean > 0 ? Math.min(mean, potential[1]) : potential[1];
        // rho/pi * sigma_s/(4*pi) * pi/R
        const value = div(mul(factor, I(P)), scale(pi, 4));
        single = Math.min(single, value[1]);
        if (Number.isFinite(s.translated)) later = Math.min(later, scale(value, s.translated)[1]);
      }
      if (parallel) {
        const value = div(mul(factor, length), scale(area, 2));
        single = Math.min(single, value[1]);
        later = Math.min(later, tail(mul(value, loss), I(s.ratio)));
      }
      s.single = add(I(s.single), scale(beer, single))[1];
      s.later = Number.isFinite(later) ? add(I(s.later), I(later))[1] : Infinity;
    }
  }
  return {
    endpoints,
    channels: result,
    onto(next, albedo) {
      return (cell) => {
        if (
          !Array.isArray(cell) ||
          cell.length !== 3 ||
          !cell.every(
            (r, i) =>
              Array.isArray(r) &&
              r.length === 2 &&
              r.every(Number.isFinite) &&
              r[0] <= r[1] &&
              r[0] >= next.targetBox[i][0] &&
              r[1] <= next.targetBox[i][1],
          )
        )
          return;
        const h = next.height(cell),
          d = mul(I(next.sign), sub(box[next.b], cell[next.b])),
          r = distance(box, cell);
        if (!(r[0] > 0)) return;
        const k = mul(div(area, pi), div(mul(I(Math.max(0, h[1])), I(Math.max(0, d[1]))), square(square(r))));
        return result.map(({ single, later }, c) => {
          const f = mul(I(albedo[c]), k);
          const upper = (x) => (!x || !albedo[c] ? 0 : x === Infinity ? Infinity : mul(I(x), f)[1]);
          return { single: upper(single), later: upper(later) };
        });
      };
    },
  };
}

// Clip by the finite gate and emitter jointly. The transverse coordinate
// is gate + (gate-emitter)*(depth-G)/(G-E). Use the ordinary field's
// upper over each physical blocker depth interval. Its clear subset
// alone would discard real light. Memoization belongs to the unit field.
export function skyAirDrive(d) {
  const sky = d?.skyDonor;
  if (!sky || !d.preparedRange) return;
  const { x, z, G, E, sign, slabs } = sky;
  const gate = [sky.gateZ[0][0], sky.gateZ[1][1]],
    emitter = [sky.emitterZ[0][0], sky.emitterZ[1][1]];
  const gap = sub(G, E);
  if (!(gap[0] > 0)) return;
  const drive = [];
  for (const { l, h } of slabs) {
    const box = d.box.slice();
    box[x] = sign > 0 ? [l, h] : [-h, -l];
    const support = add(gate, mul(sub(gate, emitter), div(sub([l, h], G), gap)));
    box[z] = [Math.max(box[z][0], support[0]), Math.min(box[z][1], support[1])];
    if (box[z][0] >= box[z][1]) continue;
    const unit = d.preparedRange(box, [1, 1, 1])?.[1];
    if (!unit?.every((v) => Number.isFinite(v) && v >= 0)) return;
    drive.push({ box, unit, sky: true });
  }
  return drive;
}

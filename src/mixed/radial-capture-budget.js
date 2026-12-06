// A unit of emitted Lambertian power also consumes (1-rho)/rho absorbed
// units at the same physical event. Capture and absorption share first
// room entry. Integrate their positive payoff difference over each sheet.
import { planeCaptureExcess } from './plane-capture-excess.js';
import { interval as I, add, mul, div, sqrt, pi, logRatio } from '../elementary-interval.js';
const axes = [0, 1, 2],
  one = I(1),
  zero = I(0);
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const plus = (a, b) => (a && b ? add(I(a), I(b))[1] : a || b);
const times = (a, b) => (a && b ? mul(I(a), I(b))[1] : 0);
const positive = (v) => Math.max(0, v);
const dot = (a, b) => axes.reduce((v, j) => add(v, mul(a[j], b[j])), zero);
function upperCubeRoot(y) {
  const z = Math.cbrt(y[1]);
  if (!(z > 0 && Number.isFinite(z))) return [0, Infinity];
  const ratio = div(y, mul(I(z), I(z)));
  return [Math.min(z, ratio[0]), Math.max(z, ratio[1])];
}
export function captureAnnulus(row, charge) {
  const { x0, x1, coefficient, oriented } = row;
  if (!(x1 > x0 && coefficient > 0) || charge >= 1) return 0;
  let start = x0,
    plateau = 0;
  if (!oriented && start < coefficient) {
    const end = Math.min(x1, coefficient);
    plateau = times(positive(sub(I(end), I(start))[1]), positive(sub(one, I(charge))[1]));
    start = end;
  }
  if (start >= x1) return times(pi[1], plateau);
  const q = I(coefficient),
    first = I(start);
  const cap = div(q, oriented ? mul(first, sqrt(first)) : first)[1];
  if (cap <= charge) return times(pi[1], plateau);
  let lo = x1,
    hi = x1;
  if (charge > 0) {
    const ratio = div(q, I(charge));
    const threshold = oriented ? upperCubeRoot(mul(ratio, ratio)) : ratio;
    lo = Math.max(start, Math.min(x1, threshold[0]));
    hi = Math.max(start, Math.min(x1, threshold[1]));
  }
  const width = sub(I(hi), first);
  const integral = oriented
    ? div(mul(I(2), mul(q, width)), mul(mul(sqrt(first), sqrt(I(hi))), add(sqrt(first), sqrt(I(hi)))))
    : mul(q, logRatio(first, I(hi), width));
  const cost = mul(I(charge), sub(I(lo), first));
  return times(pi[1], plus(plateau, positive(sub(integral, cost)[1])));
}
export function radialCaptureBudget(sides, C, R, entry, solid = true) {
  const r2 = mul(R, R);
  const rows = [];
  for (const s of sides) {
    const H = dot(
      s.n,
      C.map((v, j) => sub(v, s.sheet.origin[j])),
    );
    if (H[1] <= -R[1]) continue;
    const h = Math.max(0, H[0], -H[1]);
    const ds = s.sheet.box.map((v, j) => {
      const q = sub(v, C[j]);
      return I(Math.max(0, q[0], -q[1]));
    });
    const x0 = Math.max(0, mul(I(h), I(h))[0], dot(ds, ds)[0], solid ? r2[0] : 0);
    const x1 = add(I(x0), div(I(s.sheet.area), pi))[1];
    const oriented = H[0] >= R[1],
      coefficient = oriented ? mul(r2, I(H[1]))[1] : r2[1];
    let plane;
    const chart = s.sheet.chart,
      axis = axes.find((j) => !chart.axisU[j].n && !chart.axisV[j].n);
    if (
      H[0] > 0 &&
      axis !== undefined &&
      [chart.axisU, chart.axisV].every((v) => v.filter((q) => q.n).length === 1)
    ) {
      const rect = axes.filter((j) => j !== axis).map((j) => sub(s.sheet.box[j], C[j]));
      let capError = times(times(2 * pi[1], R[1]), Math.max(0, sub(R, H)[1]));
      if (!solid) capError = plus(capError, times(pi[1], Math.max(0, sub(r2, mul(I(h), I(h)))[1])));
      plane = { rect, h: H[0], coefficient: mul(r2, I(H[1]))[1], capError };
    }
    rows.push({ x0, x1, coefficient, oriented, color: s.color, peak: s.peak, plane });
  }
  const choices = [];
  const upper = axes.map((c) => {
    if (!entry[c]) {
      choices.push(0);
      return 0;
    }
    const terms = rows
      .filter((s) => s.color[c] > 0 && s.peak[c] > 0)
      .map((s) => ({
        ...s,
        loss: Math.max(0, div(sub(one, I(s.color[c])), I(s.color[c]))[0]),
        J: times(pi[1], s.peak[c]),
      }));
    const value = (lambda) => {
      const net = terms.reduce((v, s) => {
        const u = Math.max(0, mul(I(lambda), I(s.loss))[0]);
        let area = captureAnnulus(s, u);
        if (area > 0 && s.plane) {
          const { rect, h, coefficient, capError } = s.plane;
          const ratio = u && div(I(coefficient), I(u));
          const cut = u && upperCubeRoot(mul(ratio, ratio));
          const clipped = planeCaptureExcess(rect, h, coefficient, u, cut);
          if (Number.isFinite(clipped)) area = Math.min(area, plus(clipped, capError));
        }
        return plus(v, times(s.J, area));
      }, 0);
      return div(add(I(times(lambda, entry[c])), I(net)), add(one, I(lambda)))[1];
    };
    let best = value(0),
      choice = 0;
    // The uncharged capture-to-remaining-power ratio supplies a physical
    // physical price. Each trial independently certifies the whole field.
    const scale = best / Math.max(best, entry[c] - best);
    for (const price of [scale / 4, scale, 4 * scale]) {
      if (!price || !Number.isFinite(price)) continue;
      const v = value(price);
      if (v < best) {
        best = v;
        choice = price;
      }
    }
    choices.push(choice);
    return best;
  });
  return { upper, choices, sheets: rows.length };
}

const cube = (q) => mul(q, mul(q, q));
// Outside a convex body the last air collision sees at most a hemisphere.
// Its enclosing ball gives the exact spherical cap outside that ball.
export function airCaptureBudget(R, volume, peak, sigma, medium, entry, solid) {
  const fourPi = mul(I(4), pi),
    ballVolume = mul(div(fourPi, I(3)), cube(R));
  const choices = [];
  const upper = axes.map((c) => {
    const J = mul(fourPi, mul(sigma[c], I(peak[c])))[1];
    if (!J || !entry[c] || !medium.scattering[c]) {
      choices.push(0);
      return 0;
    }
    const loss = Math.max(0, div(I(medium.absorption[c]), I(medium.scattering[c]))[0]);
    const core = solid ? 0 : Math.min(volume, ballVolume[1]);
    const maxMass = loss ? Math.min(volume, div(I(entry[c]), mul(I(loss), I(J)))[1]) : volume;
    // Charge only the still-available volume after the central part has
    // been filled at its peak. This is the decreasing radial rearrangement.
    const used = Math.min(core, maxMass);
    const layer = Math.max(0, sub(I(maxMass), I(used))[1]);
    const start = R[1];
    const far = upperCubeRoot(add(cube(I(start)), div(mul(I(3), I(layer)), fourPi)))[1];
    const radius2 = mul(I(start), I(start));
    function capAt(r) {
      const z = Math.max(0, sub(mul(I(r), I(r)), radius2)[0]);
      return Math.min(0.5, div(radius2, mul(I(2 * r), add(I(r), sqrt(I(z)))))[1]);
    }
    function shell(radius) {
      if (radius <= start) return 0;
      const b = I(radius);
      // b³-h³ = R²(b²+bh+h²)/(b+h) for h²=b²-R².
      const zh = sub(mul(b, b), radius2),
        H = sqrt(zh);
      const exact = div(mul(radius2, add(mul(b, b), add(mul(b, H), zh))), add(b, H));
      return mul(div(mul(I(2), pi), I(3)), I(Math.max(0, sub(exact, cube(I(start)))[1])))[1];
    }
    // J is a ceiling, so E/(J*loss) can be used as a filled volume
    // even for a lower, nonuniform true density (the bathtub principle).
    let best = times(J, plus(times(0.5, used), shell(far))),
      choice = 0;
    if (loss > 0) {
      const price = capAt(far) / loss,
        u = Math.max(0, mul(I(price), I(loss))[0]);
      if (u > 0 && u < 0.5) {
        const boundary = div(I(start), mul(I(2), sqrt(mul(I(u), sub(one, I(u))))));
        const farVolume = upperCubeRoot(
          add(cube(I(start)), div(mul(I(3), I(Math.max(0, sub(I(volume), I(core))[1]))), fourPi)),
        )[1];
        const hi = Math.max(start, Math.min(boundary[1], farVolume)),
          lo = Math.max(start, Math.min(boundary[0], farVolume));
        const chargedVolume = mul(div(fourPi, I(3)), sub(cube(I(lo)), cube(I(start))));
        const net = plus(
          times(core, Math.max(0, sub(I(0.5), I(u))[1])),
          Math.max(0, sub(I(shell(hi)), mul(I(u), chargedVolume))[1]),
        );
        const dual = div(add(I(times(price, entry[c])), I(times(J, net))), add(one, I(price)))[1];
        if (dual < best) {
          best = dual;
          choice = price;
        }
      }
    }
    choices.push(choice);
    return Math.min(best, entry[c]);
  });
  return { upper, choices };
}

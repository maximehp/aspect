// Collect an arbitrary bounded, integrable, isotropic volume source
// through a clear absorbing ball. Along each outgoing line the two
// transverse spreading factors are affine in longitudinal distance.
// Charge their small sets to brightness and the complement to total
// source power. No particular winding, focus or source support is fixed.
import { interval as I, add, mul, div, sqrt, pi, logRatio, beerEnclosure } from '../elementary-interval.js';
const one = I(1),
  sub = (x, y) => add(x, [-y[1], -y[0]]),
  sq = (x) => mul(x, x);

// At a fixed volume point and meridian sign the radial phase
// 2i-theta-psi-2m*r has increasing derivative. Its rising arm sweeps
// at most pi and the falling arm at most (m+1)*pi. The prompt
// reflection is monotone. Charge both signs. AM-GM on the m-term
// geometric sum bounds (1-F)^2 F^(m-1) by 1/m² for either polarization.
export function imagePrice(radius, index, absorption) {
  if (!(radius > 0 && index > 1 && absorption >= 0)) return Infinity;
  // Both transmissions t exceed cos(i)/n. At t<=u the refracted
  // angle traverses at most n²u²/sqrt(n²-1). Hence the image count
  // there is <=5+C*m*u². Integrate this against the decreasing
  // majorant of t²(1-t)^(m-1), flat below 2/(m+1). Summed over m>=2
  // the quadratic part costs at most C times (1 + 1/2): use
  // 4 sum m^-3 <=1 and the telescoping beta integral respectively.
  const n2 = sq(I(index));
  const tail = sub(div(sq(pi), I(6)), one);
  const C = div(mul(I(2), n2), mul(pi, sqrt(sub(n2, one))));
  const lossless = add(I(6), add(mul(I(5), tail), mul(I(1.5), C)))[1];
  if (!absorption) return lossless;
  const cosine = sqrt(sub(one, div(one, sq(I(index)))));
  const tau = mul(mul(I(2 * radius), I(absorption)), cosine);
  const z = beerEnclosure(Math.max(0, tau[0]));
  const gap = sub(one, z);
  if (!(gap[0] > 0)) return lossless;
  // m=1 has <=4 images. For m>=2 sum (m+5)z^m/m².
  const log = logRatio(gap, one, z);
  return Math.min(lossless, add(I(2), add(mul(I(3), z), add(log, mul(I(5), mul(sq(z), tail)))))[1]);
}

export function ballVolumePrice(radius, index, absorption, length) {
  const images = imagePrice(radius, index, absorption);
  if (!(length > 0 && Number.isFinite(images))) return;
  const R = I(radius),
    L = I(length);
  // x is measured from the perpendicular foot on the escaping line.
  // x<=R+L, and |Y|<=R+L on the actual physical extent.
  const D = add(R, L);
  return function upper({ sine, pupil, peak, mass, projection = 1 }, work) {
    if (peak === 0 || mass === 0 || pupil === 0 || projection === 0) return 0;
    if (!(sine > 0 && sine < 1 && peak > 0 && mass > 0 && pupil > 0 && projection > 0)) return Infinity;
    const k = I(sine),
      angular = div(mul(I(projection), sq(k)), mul(pi, sqrt(sub(one, sq(k)))));
    const A = mul(mul(I(4), D), mul(I(pupil), I(peak)));
    const B = div(mul(mul(I(images), angular), I(mass)), sq(R));
    // If either factor is smaller than delta times its natural
    // scale R*sin(i) or R*cos(i), the corresponding x interval has
    // length <=2 delta D/(1-delta). Sum over the two intervals.
    // The proposed price need not be optimal. Verify its cost outward.
    const delta = Math.min(0.75, Math.cbrt((2 * B[1]) / A[1]));
    if (!(delta > 0 && delta < 1)) return Infinity;
    const t = I(delta);
    const focus = div(mul(A, t), sub(one, t))[1],
      regular = div(B, sq(t))[1];
    if (work) Object.assign(work, { images, delta, focus, regular });
    return Math.min(mul(I(pupil), mul(I(peak), L))[1], add(I(focus), I(regular))[1]);
  };
}

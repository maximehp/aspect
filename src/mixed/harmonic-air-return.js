import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
const zero = I(0),
  one = I(1),
  sub = (a, b) => add(a, [-b[1], -b[0]]);
const dot = (a, b) => a.reduce((s, x, j) => add(s, mul(x, b[j])), zero);
const sixth = div(one, I(6));

// Every shadow satisfies x+ty>=0. A negative upper endpoint gives a
// separating ball. The same plane certifies a tent in flight time.
// Keep the steepness along the actual flight, which can vanish entirely.
export function clearTent(planes, mid, half) {
  let radius = Infinity,
    width = half;
  for (const group of planes) {
    let best = 0,
      span = 0;
    for (const [x, y, norm] of group) {
      const margin = -add(I(x[1]), mul(I(mid), I(y[1])))[1];
      if (!(margin > 0 && norm > 0)) continue;
      const d = div(I(margin), I(norm))[0];
      // Either slope sign is allowed. For the entire segment t>=0
      // the upper affine expression uses the same y upper endpoint.
      const slope = Math.abs(y[1]);
      const w = mul(I(slope), I(half))[1] <= margin ? half : Math.min(half, div(I(margin), I(slope))[0]);
      if (d * w > best * span) {
        best = d;
        span = w;
      }
    }
    radius = Math.min(radius, best);
    width = Math.min(width, span);
    if (!(radius > 0 && width > 0)) return;
  }
  if (Number.isFinite(radius)) return { radius, width };
}

// The attenuated plane kernel F=h exp(-sigma r)/r³ satisfies
// Delta F=(sigma²+2 sigma/r) F on the illuminated side. Every
// isotropic spherical mean inside a clear ball therefore dominates
// F at its centre. Iterate for flights with total length below d.
// The ordered length simplex sums to scatter*integral_0^d exp(-absorb t)dt.
export function returnGain(d, scatter, absorb) {
  if (!(d > 0 && scatter > 0)) return 0;
  const a = mul(I(absorb), I(d));
  const rational = div(I(d), add(one, a))[0];
  const exponential = absorb ? div(sub(one, beerEnclosure(Math.max(0, a[0]))), I(absorb))[0] : d;
  return Math.max(0, mul(I(scatter), I(Math.max(rational, exponential)))[0]);
}

// Concavity transports the peak gain over the whole clearance tent.
// The normalized triangular density on [-1,1] has second moment 1/6.
// Weight it by the actual emitting height before applying joint Jensen.
export function harmonicReturn(row, mid, m, v, tent, medium, sigma) {
  const { radius, width } = tent,
    d = v.map((x) => mul(I(width), x));
  const H = mul(I(row.sign), m[row.axis]),
    slope = mul(I(row.sign), d[row.axis]);
  if (!(H[0] > 0)) return [0, 0, 0];
  const drift = div(mul(sixth, slope), H);
  const time = add(I(mid), mul(I(width), drift));
  const z = add(row.variance, add(dot(m, m), add(mul(sixth, dot(d, d)), mul(mul(I(2), drift), dot(m, d)))));
  if (!(z[1] > 0 && Number.isFinite(z[1]))) return [0, 0, 0];
  const r = sqrt(I(z[1]));
  const density = div(mul(I(width), H), mul(mul(I(4), pi), mul(I(z[1]), r)));
  return row.power.map((power, c) => {
    const s = medium.scattering[c],
      gain = returnGain(radius, s, medium.absorption[c]);
    if (!(power > 0 && gain > 0)) return 0;
    const loss = beerEnclosure(mul(sigma[c], add(time, r))[1]);
    const value = mul(mul(I(power), I(s)), mul(I(gain), mul(density, loss)))[0];
    return Number.isFinite(value) ? Math.max(0, value) : 0;
  });
}

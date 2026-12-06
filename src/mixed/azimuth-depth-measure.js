// Projected azimuth per metre of signed floor depth. For a fixed ray family
// the depth equation is a+c cos(phi)+s sin(phi)=0. At either simple root,
// |d phi/dx| = |N.d|/sqrt(c²+s²-a²). Both edges of a moving opening use
// the same root. A clipped root uses the exposed fraction of the depth
// interval to bound its source-weighted mean density.
import { intersect, remove } from './sphere-carrier-measure.js';
const tau = 2 * Math.PI,
  pad = 2e-10;
function around(center, half) {
  const mid = ((center % tau) + tau) % tau,
    lo = mid - half,
    hi = mid + half;
  if (half >= Math.PI) return [[0, tau]];
  return lo < 0
    ? [
        [0, hi],
        [lo + tau, tau],
      ]
    : hi > tau
      ? [
          [lo, tau],
          [0, hi - tau],
        ]
      : [[lo, hi]];
}
function range(e, l, h) {
  const r = Math.hypot(e.x, e.y),
    m = Math.atan2(e.y, e.x),
    a = l - m,
    b = h - m;
  const cl = Math.cos(a),
    ch = Math.cos(b);
  const low = Math.ceil((a - Math.PI) / tau) <= Math.floor((b - Math.PI) / tau) ? -1 : Math.min(cl, ch);
  const high = Math.ceil(a / tau) <= Math.floor(b / tau) ? 1 : Math.max(cl, ch);
  return [e.a + r * low - e.ea - e.er - pad, e.a + r * high + e.ea + e.er + pad];
}
export function azimuthDepthMeasure(e, speed, cosine, radius, support, work, source) {
  // The derivative of the depth equation's coefficients in x is N.d.
  work.depthTests++;
  const ea = e.ea + radius * speed.ea + pad,
    er = e.er + radius * speed.er + pad;
  // Along the full signed-depth interval the discriminant is quadratic.
  // Keeping its cross term avoids de-correlating the two edges at a caustic.
  const q0 = e.x * e.x + e.y * e.y - e.a * e.a;
  const q1 = 2 * (e.x * speed.x + e.y * speed.y - e.a * speed.a);
  const q2 = speed.x ** 2 + speed.y ** 2 - speed.a ** 2;
  const dx = radius * Math.hypot(speed.x, speed.y),
    r = Math.hypot(e.x, e.y);
  const err =
    2 * (r + dx) * er + er ** 2 + 2 * (Math.abs(e.a) + radius * Math.abs(speed.a)) * ea + ea ** 2 + pad;
  const ends = [q0 + q1 * radius + q2 * radius ** 2, q0 - q1 * radius + q2 * radius ** 2];
  if (q2 && Math.abs(q1 / (2 * q2)) < radius) ends.push(q0 - (q1 * q1) / (4 * q2));
  const low = Math.min(...ends) - err,
    high = Math.max(...ends) + err;
  if (high < 0) return [0, 0];
  if (low <= 0 || r <= dx + er) return;
  const dmin = Math.sqrt(low),
    dmax = Math.sqrt(high),
    origin = Math.atan2(e.y, e.x);
  function endpoints(d) {
    const x = e.x + d * speed.x,
      y = e.y + d * speed.y,
      a = e.a + d * speed.a,
      h = Math.hypot(x, y);
    if (h <= er) return;
    const ratios = [(-a - ea) / (h - er), (-a - ea) / (h + er), (-a + ea) / (h - er), (-a + ea) / (h + er)];
    const l = Math.acos(Math.min(1, Math.max(...ratios))),
      u = Math.acos(Math.max(-1, Math.min(...ratios)));
    const m = origin + Math.atan2(e.x * y - e.y * x, e.x * x + e.y * y);
    const w = Math.asin(Math.min(1, er / h)) + pad;
    return [
      [m - u - w, m - l + w],
      [m + l - w, m + u + w],
    ];
  }
  const left = endpoints(-radius),
    right = endpoints(radius),
    mass = [0, 0];
  if (!left || !right) return;
  // For a fixed impact and receiver a simple root moves monotonically:
  // dphi/dx has the sign of N.d divided by the signed square root. If
  // N.d=0 at a root, that azimuth solves the equation for all x.
  for (const branch of [0, 1]) {
    const l = Math.min(left[branch][0], right[branch][0]),
      h = Math.max(left[branch][1], right[branch][1]);
    const roots = around((l + h) / 2, (h - l) / 2);
    for (const j of [0, 1]) {
      const parts = intersect(roots, support[j]);
      if (!parts.length) continue;
      const whole = !remove(roots, support[j]).length;
      let w = j ? 0 : Infinity,
        partial = 0,
        proved = true;
      for (const [l, h] of parts) {
        const s = range(speed, l, h),
          c = range(cosine, l, h);
        const v = Math.max(0, s[j]) * Math.max(0, c[j]);
        w = (j ? Math.max : Math.min)(w, v);
        if (whole || !source) continue;
        // The arc boundary selects depth by an affine inequality on the
        // *same root*. Clip its illuminated width before multiplying by
        // the projected density. Both endpoints can move across a shutter.
        const sign = branch ? -1 : 1;
        const derivative = range({ a: 0, x: sign * e.y, y: -sign * e.x, ea: 0, er: dx + er }, l, h);
        if (derivative[0] <= 0) {
          proved = false;
          continue;
        }
        let a = -radius,
          b = radius;
        for (const [phi, direction] of [
          [l, -sign],
          [h, sign],
        ]) {
          const cs = Math.cos(phi),
            sn = Math.sin(phi);
          const k = direction * (e.a + e.x * cs + e.y * sn) + (j ? 1 : -1) * (ea + er + pad);
          const slope = direction * (speed.a + speed.x * cs + speed.y * sn);
          if (slope > 0) a = Math.max(a, -k / slope + (j ? -pad : pad));
          else if (slope < 0) b = Math.min(b, -k / slope + (j ? pad : -pad));
          else if (k < 0) b = a;
        }
        if (b > a) partial += v * source.fraction(source.center - b, source.center - a, j);
      }
      if (!whole) w = j ? (proved && source ? Math.min(w, partial) : w) : partial;
      mass[j] += w / (tau * (j ? dmin : dmax));
    }
  }
  work.regularDepths++;
  return [Math.max(0, mass[0] * (1 - 1e-9) - pad), mass[1] * (1 + 1e-9) + pad];
}

import { shutterWidthPrimitive } from './shutter-width-primitive.js';
// Project one rounded cross-section onto a planar receiver through a
// finite rectangular source. A lamp translation and a shutter translation
// remain scalar arguments. No receiver coordinates or poses are registered.
import { dot, at } from './geometry.js';
import * as I from '../elementary-interval.js';
const pad = 2e-10;
// Integral of max(0, x - B*u - S*v) over the unit square, B >= S >= 0.
// The affine form has a trapezoidal distribution. Reflect its upper
// half before subtracting cubics so a tiny second slope remains stable.
export function rectifiedRectangle(x, B, S) {
  if (x <= 0) return 0;
  const mid = (B + S) / 2;
  if (x >= B + S) return x - mid;
  const positive = Math.max(0, x - mid);
  const y = Math.min(x, B + S - x);
  if (y < S) return positive + ((y / B) * (y / S) * y) / 6;
  return positive + (y * (y - S) + (S * S) / 3) / (2 * B);
}
function tangent(x, y, r, sign) {
  return (x * y + sign * r * Math.sqrt(x * x + y * y - r * r)) / ((y - r) * (y + r));
}
export function movingShutterWidth({ slat, box, A, B, axis, travel, slide, lamp, U, V, kernels }) {
  const dim = A.findIndex((x) => Math.abs(x) === 1),
    axial = box.find((_, k) => !A[k] && !B[k]);
  if (dim < 0 || !axial) return;
  const [L, R] = box[dim].map((x) => A[dim] * x).sort((a, b) => a - b);
  const span = R - L,
    length = axial[1] - axial[0],
    floor = dot(
      box.map((b) => b[0]),
      B,
    ),
    r = slat.r;
  if (!(span > 0 && length > 0)) return;
  const core = slat.core.map((v) => [dot(v, A), dot(v, B)]);
  const sources = lamp.vertices.flatMap((q) => travel.map((t) => at(q, axis, t)));
  const ux = dot(A, U),
    uy = dot(B, U),
    vx = dot(A, V),
    vy = dot(B, V);
  const center = lamp.center,
    stats = { cornerRoots: 0, edges: 2, terms: 0, coefficientProducts: 0 };
  const edges = [];
  // Every true tangent touches the rounded body inside its support box.
  // A ratio of these coordinate ranges suffices to certify the owner.
  // The physical circle equation below still defines the shadow.
  const qx = sources.map((q) => dot(q, A)),
    qy = sources.map((q) => dot(q, B));
  const xs = [
    Math.min(...qx) - Math.max(...core.map((v) => v[0])) - r,
    Math.max(...qx) - Math.min(...core.map((v) => v[0])) + r,
  ];
  const ys = [
    Math.min(...qy) - Math.max(...core.map((v) => v[1])) - slide[1] - r,
    Math.max(...qy) - Math.min(...core.map((v) => v[1])) - slide[0] + r,
  ];
  if (ys[0] <= pad || Math.min(...qy) <= floor) return;
  const slopes = xs.flatMap((x) => ys.map((y) => x / y)),
    lo = Math.min(...slopes) - pad,
    hi = Math.max(...slopes) + pad;
  stats.ratioBounds = 4;
  for (const sign of [1, -1]) {
    const vertex = core.find((p) =>
      core.every((q) => p === q || [lo, hi].every((m) => sign * (m * (p[1] - q[1]) - (p[0] - q[0])) > pad)),
    );
    if (!vertex) return;
    const [cx, cy] = vertex,
      minY = Math.min(...sources.map((q) => dot(q, B))) - cy - slide[1],
      den = minY - r,
      H = Math.max(...sources.map((q) => dot(q, B))) - floor;
    const mPrime = Math.max(
      ...[lo, hi].map((m) => (Math.abs(ux - m * uy) + Math.abs(vx - m * vy)) / (2 * den)),
    );
    const vHeight = Math.max(...slide.map((s) => Math.abs(cy + s - floor))) + r;
    const error =
      0.5 * (((Math.abs(uy) + Math.abs(vy)) * mPrime * vHeight) / den + (H * r * mPrime ** 2) / den) +
      pad * (1 + Math.abs(cx) + H * Math.max(1, Math.abs(lo), Math.abs(hi)));
    edges.push({ cx, cy, sign, error });
  }
  function atPose(t, s = 0) {
    if (!(t >= travel[0] && t <= travel[1] && s >= slide[0] && s <= slide[1])) return;
    const q = at(center, axis, t),
      qx = dot(q, A),
      qy = dot(q, B),
      H = qy - floor;
    const limbs = [];
    const sideWidths = edges.map(({ cx, cy, sign, error }, j) => {
      const y = qy - cy - s,
        m = tangent(qx - cx, y, r, sign),
        bend = (sign * r * m) / Math.hypot(1, m),
        D = y - bend;
      // f'= (dx-m*dy)*(1-H/D). Cancelling the common perspective
      // translation before bounding f'' is important for a distant emitter.
      const common = (floor - cy - s - bend) / D;
      const b = (ux - m * uy) * common,
        c = (vx - m * vy) * common;
      const a = qx - H * m - (b + c) / 2;
      const min = a + Math.min(0, b) + Math.min(0, c),
        max = a + Math.max(0, b) + Math.max(0, c);
      const highSlope = Math.max(Math.abs(b), Math.abs(c)),
        lowSlope = Math.min(Math.abs(b), Math.abs(c));
      limbs.push({ max, min, B: highSlope, S: lowSlope, error });
      const positive = (cut) => rectifiedRectangle(max - cut, highSlope, lowSlope);
      function width(delta) {
        if (max + delta <= L) return 0;
        if (min + delta >= R) return span;
        if (min + delta >= L && max + delta <= R) return a + (b + c) / 2 + delta - L;
        return Math.max(0, Math.min(span, positive(L - delta) - positive(R - delta)));
      }
      return [0, 1].map((k) => {
        const value = width((j === k ? -1 : 1) * error);
        return j ? span - value : value;
      });
    });
    const area = [0, 1].map((j) => Math.min(span, sideWidths[0][j] + sideWidths[1][j]) * length);
    const supply = area.map((v, j) =>
      kernels.map((f) => {
        const spread = f.norm - Math.abs(f.c[0]) + f.error + 1e-12 * f.norm;
        return v * Math.max(0, f.c[0] + (j ? spread : -spread));
      }),
    );
    function certifiedSupport(work) {
      const exact = (x) => I.interval(x);
      const minus = (a, b) => I.add(a, [-b[1], -b[0]]);
      const component = (q, n) => q.reduce((sum, x, k) =>
        I.add(sum, I.mul(I.add(exact(x), I.mul(exact(t), exact(axis[k]))), exact(n[k]))), exact(0));
      const corners = lamp.vertices.map((q) => {
        const x = component(q, A), y = component(q, B);
        return edges.map(({ cx, cy, sign }) => {
          const dx = minus(x, exact(cx)), dy = minus(minus(y, exact(cy)), exact(s));
          const rr = I.mul(exact(r), exact(r)), den = minus(I.mul(dy, dy), rr);
          const root = I.sqrt(I.add(den, I.mul(dx, dx)));
          const numerator = I.add(I.mul(dx, dy), I.mul(exact(sign * r), root));
          return minus(x, I.mul(minus(y, exact(floor)), I.div(numerator, den)));
        });
      });
      if (work) work.supportRoots = (work.supportRoots || 0) + corners.length * edges.length;
      if (!corners.flat(2).every(Number.isFinite)) return;
      // Seen from a fixed floor position, a convex rounded solid cuts a
      // convex shadow on the emitter plane. Covering its four corners
      // proves full coverage. Beyond a common limb all four are clear.
      const support = [
        Math.min(...corners.map(([l]) => l[0])), Math.max(...corners.map(([l]) => l[1])),
        Math.min(...corners.map(([, h]) => h[0])), Math.max(...corners.map(([, h]) => h[1])),
      ];
      return A[dim] > 0 ? support : support.reverse().map((x) => -x);
    }
    let support, supportChecked = false;
    function prepareSupport(work) {
      if (!supportChecked) {
        support = certifiedSupport(work);
        supportChecked = true;
      }
    }
    let primitive;
    function prepareExposed(work) {
      if (!primitive) {
        const world = signLimbs();
        primitive = [0, 1].map((j) => shutterWidthPrimitive(world, box[dim], j));
      }
      if (work) prepareSupport(work);
      const read = (cut, slope, below, j) => primitive[j].read(cut, slope, below);
      read.compile = (l, h, slope, below, j) => primitive[j].compile(l, h, slope, below);
      read.width = (left, right, work) => {
        if (!(box[dim][0] <= left && left <= right && right <= box[dim][1])) return;
        prepareSupport(work);
        if (!support) return primitive.map((side) => side.width(left, right, work));
        const [start, darkLeft, darkRight, end] = support;
        if (work) work.supportReads = (work.supportReads || 0) + 1;
        if (left >= darkLeft && right <= darkRight) return [0, 0];
        if (right <= start || left >= end) return [right - left, right - left];
        const a = Math.max(left, start), b = Math.min(right, end);
        const clear = (a - left) + (right - b);
        const pieces = darkLeft < darkRight
          ? [[a, Math.min(darkLeft, b)], [Math.max(a, darkRight), b]]
          : [[a, b]];
        return primitive.map((side) => clear + pieces.reduce((sum, [l, h]) =>
          h > l ? sum + side.width(l, h, work) : sum, 0));
      };
      read.support = primitive.map((p) => p.support);
      return read;
    }
    function signLimbs() {
      return A[dim] > 0 ? limbs : limbs.toReversed().map((e) => ({ ...e, min: -e.max, max: -e.min }));
    }
    return { sideWidths, area, supply, prepareExposed };
  }
  stats.errorMetres = edges.map((e) => e.error);
  // f_s = -H m/D for a fixed point of the emitter. Saturating a
  // particular floor edge sets that point's width derivative to zero.
  const Hrange = [Math.min(...qy) - floor, Math.max(...qy) - floor];
  stats.interceptMotion = edges.map(({ cy }) => {
    const D = [Math.min(...qy) - cy - slide[1] - r, Math.max(...qy) - cy - slide[0] + r];
    const rates = Hrange.flatMap((h) => [lo, hi].flatMap((m) => D.map((d) => (-h * m) / d)));
    return [Math.min(...rates) - pad, Math.max(...rates) + pad];
  });
  return { at: atPose, stats };
}

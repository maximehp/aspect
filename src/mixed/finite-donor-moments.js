// Receiver-independent area moments of the possible lit donor. The solar
// entrance distance and the distance of the onward flight share the same
// donor coordinate, including inside the Beer-weighted moment operation.
import { interval as I, add, mul, div, sqrt, beerEnclosure, pi } from '../elementary-interval.js';
import { openIntervals } from './illuminated-diffuse-transfer.js';
const sub = (a, b) => add(a, [-b[1], -b[0]]),
  scale = (a, b) => mul(I(a), b);
const positiveOrZero = (a) => Math.max(0, a[0], -a[1]);
function powers(l, h, origin, degree) {
  const lo = sub(I(l), origin),
    hi = sub(I(h), origin),
    span = sub(I(h), I(l));
  // Difference of powers, factored by the physical interval width.
  // J_n = (hi^n + lo * (hi^(n-1) + ... + lo^(n-1))) / (n+1).
  let top = I(1),
    acc = I(1);
  const out = [span];
  for (let k = 1; k <= degree; k++) {
    top = mul(top, hi);
    acc = add(top, mul(lo, acc));
    out.push(div(mul(span, acc), I(k + 1)));
  }
  return out;
}
export function finiteDonorMoments(source, target) {
  const gate = source.gateGeometry,
    support = gate && source.shutterSupport?.(),
    x = target.axis,
    y = source.axis;
  if (!support || x !== support.x || y === x) return;
  const { z, outer, dark, shear } = support,
    box = source.box.map((r) => r.slice()),
    wall = I(target.qbox[x][0]);
  const bounds = source.directSupport;
  if (!bounds) return;
  box[x] = [Math.max(bounds[x][0], outer[0][0]), Math.min(bounds[x][1], outer[0][1])];
  box[z] = bounds[z];
  const [x0, x1] = box[x],
    X = sub(box[x], wall),
    o = I((box[z][0] + box[z][1]) / 2);
  if (x1 <= x0 || box[z][1] <= box[z][0] || scale(target.sign, X)[0] <= 0) return;
  const light = source.solarDrive(box);
  if (!light) return;
  const knots = [...new Set([x0, x1, ...dark.flatMap((m) => m[0]).filter((u) => u > x0 && u < x1)])].sort(
    (a, b) => a - b,
  );
  const height = (u) => Math.max(0, scale(gate.sign, sub(I(u), gate.box[x]))[0]);
  // The chord in entrance height is an upper bound by convexity. Its
  // affine value is integrated inside every radial moment of the donor.
  const chords = gate.sigma.map((s) => {
    const decay = (u) =>
      I(Math.min(1, beerEnclosure(Math.max(0, mul(s, mul(I(light.entryRate), I(height(u))))[0]))[1]));
    const start = decay(x0),
      slope = div(sub(decay(x1), start), sub(I(x1), I(x0)));
    return [add(start, mul(slope, sub(wall, I(x0)))), slope];
  });
  const sums = chords.map(() => Array.from({ length: 6 }, () => I(0)));
  const integrated = chords.map(() => I(0));
  let spans = 0;
  for (let i = 1; i < knots.length; i++) {
    const l = knots[i - 1],
      h = knots[i],
      shift = scale(shear, [l, h]),
      mom = powers(l, h, wall, 6);
    const XX = chords.map(([a, b]) =>
      mom.slice(1, 6).map((v, k) => scale(target.sign, add(mul(a, v), mul(b, mom[k + 2])))),
    );
    const union = [];
    for (const [a, b] of openIntervals(
      ...outer[1],
      dark.filter((r) => r[0][0] < h && r[0][1] > l).map((r) => r[1]),
    )) {
      const low = Math.max(box[z][0], add(I(a), shift)[0]),
        high = Math.min(box[z][1], add(I(b), shift)[1]);
      if (low >= high) continue;
      const prev = union.at(-1);
      if (prev && prev[1] >= low) prev[1] = Math.max(prev[1], high);
      else union.push([low, high]);
    }
    for (const [low, high] of union) {
      spans++;
      const Z = powers(low, high, o, 4);
      XX.forEach((V, c) => {
        const [a, b] = chords[c];
        integrated[c] = add(integrated[c], mul(Z[0], add(mul(a, mom[0]), mul(b, mom[1]))));
        const f = (p, q) => mul(V[p], Z[q]),
          terms = [
            f(0, 0),
            f(0, 1),
            f(0, 2),
            add(f(2, 0), f(0, 2)),
            add(f(2, 1), f(0, 3)),
            add(f(4, 0), add(scale(2, f(2, 2)), f(0, 4))),
          ];
        terms.forEach((v, n) => (sums[c][n] = add(sums[c][n], v)));
      });
    }
  }
  if (!spans || sums.some((m) => m[0][0] <= 0)) return;
  const stats = sums.map(([mass, ...rest], i) => {
    const [z, z2, r2, zr2, r4] = rest.map((a) => div(a, mass));
    return {
      z,
      r2,
      mass,
      varianceZ: sub(z2, mul(z, z)),
      varianceR2: sub(r4, mul(r2, r2)),
      cov: sub(zr2, mul(z, r2)),
      scale: div(mul(I(light.upper[i]), scale(target.color[i], mass)), pi),
    };
  });
  // When the endpoint is inside air, a donor lying just outside a face
  // loses only its true overhang. A segment with either uncertain end can
  // always use the unattenuated upper bound.
  const medium = source.room.media?.[0];
  const planes = [];
  if (medium)
    for (const j of [0, 1, 2])
      for (const e of [0, 1]) {
        const s = e ? -1 : 1,
          boundary = add(I(medium.center[j]), I(-s * medium.half[j]));
        const a = scale(s, sub(box[j], boundary))[0],
          b = scale(s, sub(target.box[j], boundary))[0];
        if (a < 0 || b < 0) planes.push({ a, boundary, s, j });
      }
  function retained(p) {
    let start = 0,
      end = 1;
    for (const { a, boundary, s, j } of planes) {
      const b = scale(s, sub(I(p[j]), boundary))[0];
      if (a < 0) {
        if (b <= 0) return 0;
        start = Math.max(start, div(I(-a), sub(I(b), I(a)))[1]);
      } else if (b < 0) {
        if (a === 0) return 0;
        end = Math.min(end, div(I(a), sub(I(a), I(b)))[0]);
      }
    }
    return Math.max(0, sub(I(end), I(start))[0]);
  }
  return {
    spans,
    coefficients: 18,
    areaUpper: integrated.map((v, c) => Math.max(0, mul(v, I(light.upper[c]))[1])),
    read(p) {
      const H = scale(source.sign, sub(I(p[y]), box[y]));
      if (H[1] <= 0) return [0, 0, 0];
      const Z = sub(I(p[z]), o),
        Z2 = mul(Z, Z),
        H2 = mul(H, H);
      const a = positiveOrZero(X),
        b = positiveOrZero(sub(box[z], I(p[z])));
      const l = add(H2, add(mul(I(a), I(a)), mul(I(b), I(b))))[0],
        air = retained(p);
      if (l <= 0) return [Infinity, Infinity, Infinity];
      return stats.map((s, c) => {
        const mean = add(H2, add(s.r2, sub(Z2, scale(2, mul(Z, s.z))))),
          gap = sub(mean, I(l));
        const variance = add(s.varianceR2, scale(4, sub(mul(Z2, s.varianceZ), mul(Z, s.cov))));
        // f(t)=exp(-s sqrt(t))/t² has f''' <= 0. Its Hermite
        // quadratic majorant touches the left endpoint and the interior node.
        const v = [Math.max(0, variance[0]), Math.max(0, variance[1])];
        let w = 1,
          node = l;
        if (gap[0] > 0) {
          node = Math.max(l, add(mean, div(v, gap))[0]);
          w = Math.min(1, div(v, add(v, mul(gap, gap)))[1]);
        }
        const rate = mul(gate.sigma[c], I(air));
        const rootL = sqrt(I(l)),
          rootN = sqrt(I(node));
        const decay = (q) => I(beerEnclosure(Math.max(0, mul(rate, q)[0]))[1]);
        const left = decay(rootL),
          right = decay(rootN);
        function blend(t, n, end, interior, w) {
          return add(
            mul(I(w), div(end, mul(I(t), I(t)))),
            mul(sub(I(1), I(w)), div(interior, mul(I(n), I(n)))),
          );
        }
        const ordinary = blend(l, node, left, right, w);
        // Shift the first contact of the Hermite majorant into the
        // support. Correct the undershoot near the closest floor point
        // with the physical disk-segment mass, not an endpoint atom.
        const reach = Math.cbrt(s.mass[0] * w);
        const L = l + Math.min(reach * reach, Math.max(0, gap[0]) / 2);
        const gap2 = sub(mean, I(L));
        let upper = ordinary[1];
        if (L > l && gap2[0] > 0) {
          const n = add(mean, div(v, gap2)),
            start = Math.max(node, n[0]),
            share = Math.min(1, div(v, add(v, mul(gap2, gap2)))[1]);
          const radius = sub(I(L), I(l));
          const movedLeft = div(
            left,
            add(I(1), div(mul(rate, radius), add(scale(2, rootL), div(radius, scale(2, rootL))))),
          );
          // The second node moves to larger distance. Its original Beer
          // value remains an upper bound. The normalized residual below
          // L uses the third divided difference of the unattenuated kernel.
          const cap = div(scale(4, mul(mul(radius, radius), sqrt(radius))), scale(15, s.mass));
          function rem(t) {
            const ratio = sub(I(1), div(I(t), I(n[1])));
            return mul(
              div(mul(ratio, ratio), mul(I(L), I(t))),
              add(div(I(1), I(t)), add(div(I(1), I(L)), div(I(2), I(start)))),
            );
          }
          const coefficient = div(add(scale(4, rem(l)), scale(3, rem(L))), I(7));
          const corrected = add(blend(L, start, movedLeft, right, share), mul(cap, coefficient));
          upper = Math.min(upper, corrected[1]);
        }
        return Math.max(0, mul(s.scale, mul(H, I(upper)))[1]);
      });
    },
  };
}

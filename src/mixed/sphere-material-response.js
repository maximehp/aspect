// Complete homogeneous-sphere powers at invariant impact parameter and
// their average over a clear projected disk. External and internal
// absorption, and the two polarizations, retain the same chord.
import { interval as I, add, mul, div, sqrt, beerEnclosure } from '../elementary-interval.js';
import { exactBoxGeometry } from '../rounded-box.js';
import { sphereRotationAperture, rotationReceiver } from './sphere-rotation-aperture.js';
const one = I(1),
  zero = I(0),
  sub = (a, b) => add(a, [-b[1], -b[0]]),
  sq = (a) => mul(a, a);
const clamp = (a) => [Math.max(0, a[0]), Math.min(1, a[1])];
const plus = (a, b) => (a === zero ? b : b === zero ? a : add(a, b));
const beer = (q) => clamp([beerEnclosure(Math.max(0, q[1]))[0], beerEnclosure(Math.max(0, q[0]))[1]]);
const dot = (u, v) => u.reduce((s, x, j) => add(s, mul(x, v[j])), zero);
export function sphereMaterialResponse(ball, source, drives = {}) {
  const law = ball?.material;
  if (
    law?.kind !== 'dielectric' ||
    law.ior < 1 ||
    !Number.isFinite(law.ior) ||
    law.scattering?.some(Boolean) ||
    !ball.halfSize.every((x) => x === ball.radius) ||
    !(ball.radius > 0) ||
    law.absorption?.length !== 3 ||
    !law.absorption.every((v) => Number.isFinite(v) && v >= 0)
  )
    return;
  const authored = exactBoxGeometry(ball),
    radius = I(authored.radius),
    centre = authored.center.map(I);
  const n = I(law.ior),
    n2 = sq(n),
    g2 = law.ior === 1 ? zero : sub(n2, one);
  const depth = law.absorption.map((s) => (s ? mul(mul(I(2), radius), I(s)) : zero));
  function atImpact(u) {
    if (!(u >= 0 && u <= 1)) return;
    const mu = sqrt(clamp(sub(one, I(u)))),
      g = sqrt(sub(n2, I(u)));
    const optical = depth.map((t) => (t === zero || (law.ior === 1 && u === 1) ? zero : mul(t, div(g, n))));
    const rows = (p) => {
      const a = p ? mul(n2, mu) : mu;
      const T = law.ior === 1 ? one : u === 1 ? zero : clamp(div(mul(I(4), mul(a, g)), sq(add(a, g))));
      const R = T === one ? zero : T === zero ? one : clamp(sub(one, T));
      return optical.map((t) => {
        if (T === zero) return { absorbed: zero, near: one, far: zero };
        if (t === zero) {
          const far = clamp(div(T, add(one, R)));
          return { absorbed: zero, far, near: clamp(sub(one, far)) };
        }
        const A = beer(t),
          loss = clamp(sub(one, A)),
          r = mul(R, A);
        const den = plus(T, mul(R, loss));
        const absorbed = clamp(div(mul(T, loss), den));
        const far = clamp(div(mul(sq(T), A), mul(den, add(one, r))));
        return { absorbed, far, near: clamp(plus(R, mul(r, far))) };
      });
    };
    return { s: rows(false), p: rows(true) };
  }
  function diskAbsorption(b = 1) {
    if (!(b >= 0 && b <= 1)) return;
    if (!b) return atImpact(0).s.map((v) => v.absorbed);
    const m = sqrt(clamp(sub(one, sq(I(b))))),
      m2 = sq(m),
      m3 = mul(m2, m),
      m4 = sq(m2);
    const g = sqrt(add(g2, m2));
    const chord = div(mul(I(2), add(n2, add(mul(n, g), sq(g)))), mul(I(3), mul(n, add(n, g))));
    const u2 = div(add(one, add(m, m2)), I(3)),
      u4 = div(add(add(one, m), add(m2, add(m3, m4))), I(5));
    const meanG = sqrt(add(g2, u2)),
      weightedG = mul(u2, sqrt(add(g2, div(u4, u2))));
    return depth.map((t) => {
      if (t === zero) return zero;
      const average = mul(t, chord),
        upper = clamp(sub(one, beer(average)))[1];
      function lower(w) {
        const term = add(mul(w, weightedG), div(add(mul(g2, meanG), weightedG), w));
        const correction = div(mul(sq(t), term), mul(I(2), mul(n2, add(one, m))));
        const denominator = add(average, add(correction, mul(I(0.25), mul(sq(t), average))));
        return clamp(div(sq(average), denominator))[0];
      }
      return [Math.max(0, mul(I(0.5), add(I(lower(one)), I(lower(n2))))[0]), upper];
    });
  }
  // Every line at projected radius w in a displaced tangent disk of
  // relative radius k has grazing cosine >= sqrt(k(2-k)(1-w)).
  // The projected-disk mean of 1/sqrt(1-w) is 8/3.
  function displacedDiskLower(fraction) {
    if (!(fraction > 0 && fraction <= 1)) return;
    const k = I(fraction),
      s = sqrt(mul(k, sub(I(2), k)));
    const T0 = div(mul(I(4), n), sq(add(one, n)));
    const inverseT = div(I(8), mul(I(3), mul(T0, s)));
    const tangent = sqrt(clamp(div(g2, n2)));
    return depth.map((t) => {
      if (t === zero) return 0;
      if (law.ior === 1) return Math.max(0, mul(div(mul(I(8), s), I(15)), clamp(sub(one, beer(t))))[0]);
      const A = beer(mul(t, tangent)),
        loss = clamp(sub(one, A));
      return Math.max(0, div(loss, add(A, mul(loss, inverseT)))[0]);
    });
  }
  const disk = diskAbsorption(),
    normal = atImpact(0).s;
  const half = div(I(mul(I(0.5), I(radius[0]))[0]), radius)[0],
    offset = displacedDiskLower(half);
  const power = {};
  for (const [name, field] of Object.entries(drives)) {
    const [lo, hi] = field.bounds,
      flat = field.projectedDisk;
    if (!flat) continue;
    const supported = field.supportDisk;
    let inner;
    if (supported) {
      const b = clamp(div(I(supported.radius), radius));
      if (b[0] > 0) {
        const area = sq(div(I(b[0]), I(b[1])));
        inner = diskAbsorption(b[0]).map((f, c) => mul(area, mul(f, I(supported.power[c])))[0]);
      }
    }
    const absorbed = lo.map((_, c) => [
      Math.max(
        0,
        mul(I(flat[c]), I(disk[c][0]))[0],
        inner?.[c] ?? 0,
        field.projectedAny ? mul(I(field.projectedAny[c]), I(Math.min(disk[c][0], offset[c])))[0] : 0,
      ),
      hi[c] && depth[c] !== zero ? mul(I(hi[c]), clamp(sub(one, beer(depth[c]))))[1] : 0,
    ]);
    const escaped = lo.map((p, c) => [
      p ? mul(I(p), beer(depth[c]))[0] : 0,
      hi[c] ? sub(I(hi[c]), I(absorbed[c][0]))[1] : 0,
    ]);
    power[name] = {
      incident: field.bounds,
      absorbed,
      escaped,
      projectedDisk: flat,
      projectedAny: field.projectedAny,
    };
  }
  const input = source?.incidentOn(ball);
  function point(normal, wi) {
    if (![normal, wi].every((v) => v?.length === 3 && v.every(Number.isFinite) && v.some(Boolean))) return;
    const u = normal.map(I),
      d = wi.map(I),
      L = sqrt(dot(u, u));
    if (L[0] <= 0 || dot(u, d)[0] <= 0) return;
    return input?.at(
      undefined,
      centre.map((q, j) => add(q, mul(radius, div(u[j], L)))),
      d,
    );
  }
  function diameter(axis) {
    if (!axis?.length) return;
    const neg = axis.map((x) => -x),
      front = point(axis, axis),
      back = point(neg, neg);
    if (!front || !back) return;
    const outgoing = [0, 1].map((e) =>
      normal.map(({ near, far }, c) => {
        const a = front[e][c] ? mul(I(front[e][c]), near) : zero,
          b = back[e][c] ? mul(I(back[e][c]), far) : zero;
        return Math.max(0, plus(a, b)[e]);
      }),
    );
    return { front, back, outgoing };
  }
  const through = (windows, screens) => sphereRotationAperture(authored, law, windows, screens);
  const emitters = new Map();
  function directEmitter(id) {
    if (!emitters.has(id)) emitters.set(id, source?.sphereEmitter?.(ball, id));
    return emitters.get(id);
  }
  const receiver = (windows,screens) => rotationReceiver(authored,windows,screens);
  const receivers=new Map();
  function toSheet(id){
    if(!receivers.has(id))receivers.set(id,source?.sphereReceiver?.(ball,id));
    return receivers.get(id);
  }
  return { atImpact, diskAbsorption, displacedDiskLower, power, incident: point, diameter, through, directEmitter, receiver, toSheet };
}

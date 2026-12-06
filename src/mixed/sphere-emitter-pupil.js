// Entire apparent sphere as seen from a finite emitter. Orthographic
// projection of the angular cap has uniform measure cos(theta) dOmega.
// A transverse intercept cuts that disk between two parallel chords.
import { interval as I, add, mul, div, sqrt, angle, pi, beerEnclosure } from '../elementary-interval.js';
import { clearBoxFlight } from './convex-flight-clearance.js';
import { subQ } from '../authored-scalar.js';
import { apertureBoundary } from './finite-window-sources.js';
import { exactBoxGeometry } from '../rounded-box.js';
const axes = [0, 1, 2],
  zero = I(0),
  one = I(1),
  neg = (a) => [-a[1], -a[0]],
  sub = (a, b) => add(a, neg(b));
const sq = (x) => {
  const v = [Math.max(0, x[0], -x[1]), Math.max(-x[0], x[1])];
  return mul(v, v);
};
const dot = (a, b) => a.reduce((s, x, j) => add(s, mul(x, b[j])), zero);
const clamp = (x) => x.map((v) => Math.max(0, Math.min(1, v)));
const norm = (v) => sqrt(v.map(sq).reduce(add, zero));
const divide = (x, y) => (y[1] < 0 ? div(neg(x), neg(y)) : div(x, y));
function entrance(C, r, target) {
  const D = target.map((x, j) => sub(x, C[j])),
    L = norm(D);
  return C.map((x, j) => {
    const v = div(D[j], L),
      t = sqrt(sub(one, sq(v)))[1];
    return add(x, mul(r, [v[0] > 0 ? -t : -1, v[1] < 0 ? t : 1]));
  });
}
function frameOutside(box, i, gate, k, uv, sheets) {
  return (
    box.planeAxis === k &&
    box.onPlane(gate.chart.center[k]) &&
    uv.some(
      (j) =>
        subQ(sheets[i].range[j][0], gate.range[j][1]).n >= 0n ||
        subQ(sheets[i].range[j][1], gate.range[j][0]).n <= 0n,
    )
  );
}
// Reverse the integration for a broad parallel source covering the
// entire pane as seen from the sphere. At every clear pane point the
// complete apparent cap has projected measure pi*r²*height/distance³.
function panePupil(C, r, owner, gate, pane, emitter, obstacles, rounded, lampId, sheets) {
  const k = pane.axis,
    uv = axes.filter((j) => j !== k),
    G = gate.box[k];
  if (![emitter.chart.axisU, emitter.chart.axisV].every((v) => !v[k].n && v.filter((x) => x.n).length === 1))
    return;
  const front = entrance(C, r, gate.box);
  const slopes = uv.map((j) => divide(sub(gate.box[j], front[j]), sub(G, front[k])));
  for (const [i, j] of uv.entries()) {
    const hit = add(gate.box[j], mul(slopes[i], sub(emitter.box[k], G)));
    if (hit[0] < I(emitter.range[j][0])[1] || hit[1] > I(emitter.range[j][1])[0]) return;
  }
  const masks = [];
  for (const [i, box] of obstacles.entries()) {
    if (box === owner || i === lampId || i === pane.id || frameOutside(box, i, gate, k, uv, sheets)) continue;
    if (clearBoxFlight(front, gate.box, [box]) && clearBoxFlight(gate.box, emitter.box, [box])) continue;
    const gap = sub(box[k], front[k]);
    if (gap[0] <= 0 && gap[1] >= 0) return;
    const shape = rounded[i - obstacles.length + rounded.length];
    const center = shape && exactBoxGeometry(shape).center.map(I);
    masks.push(
      uv.map((j) => {
        if (!center || !box.supportVector) {
          const slope = divide(sub(box[j], front[j]), gap);
          const a = add(box[j], mul(sub(G, box[k]), slope));
          const b = add(front[j], mul(sub(G, front[k]), slope));
          return [Math.max(a[0], b[0]), Math.min(a[1], b[1])];
        }
        const slope = divide(sub(center[j], front[j]), sub(center[k], front[k]));
        const base = add(center[j], mul(sub(G, center[k]), slope));
        const ratio = add(one, divide(sub(G, box[k]), gap));
        const row = axes.map((i) => (i === j ? one : i === k ? neg(slope) : zero));
        const width = Math.max(box.supportVector(row, center), box.supportVector(row.map(neg), center));
        return add(base, mul(ratio, [-width, width]));
      }),
    );
  }
  const H = mul(I(pane.inward), sub(C[k], G));
  function solidAngle(e) {
    const domain = uv.map((j) => [I(gate.range[j][0])[1 - e], I(gate.range[j][1])[e]]);
    const corners = apertureBoundary(domain, e ? [] : masks);
    let omega = zero;
    for (const [u, row] of corners)
      for (const [v, sign] of row)
        if (sign) {
          const x = sub(I(u), C[uv[0]]),
            y = sub(I(v), C[uv[1]]);
          omega = add(omega, mul(I(sign), angle(div(mul(x, y), mul(H, norm([H, x, y]))))));
        }
    return Math.max(0, mul(mul(pi, sq(r)), omega)[e]);
  }
  const cosine = div(one, sqrt(slopes.map(sq).reduce(add, one)));
  const length = norm(gate.box.map((x, j) => sub(x, front[j])));
  return { measure: [solidAngle(0), solidAngle(1)], cosine: clamp(cosine), length, masks: masks.length };
}
function diskCDF(x) {
  if (x <= -1) return zero;
  if (x >= 1) return one;
  const h = sqrt(sub(one, sq(I(x))));
  const a = h[0] > 0 ? angle(div(I(x), h)) : x < 0 ? neg(mul(I(0.5), pi)) : mul(I(0.5), pi);
  // Near tangency use the complementary angle to avoid division by zero.
  const theta =
    Math.abs(x) > 0.5
      ? x > 0
        ? sub(mul(I(0.5), pi), angle(div(h, I(x))))
        : sub(angle(div(h, I(-x))), mul(I(0.5), pi))
      : a;
  return clamp(add(I(0.5), div(add(theta, mul(I(x), h)), pi)));
}
export function sphereEmitterPupil(
  authored,
  law,
  owner,
  gate,
  pane,
  tint,
  sigma,
  emitter,
  obstacles,
  rounded,
  lampId,
  shutter,
  sheets,
) {
  const C = authored.center.map(I),
    r = I(authored.radius),
    S = emitter.box,
    k = pane.axis,
    uv = axes.filter((j) => j !== k);
  if (![gate.chart.axisU, gate.chart.axisV].every((v) => v.filter((x) => x.n).length === 1)) return;
  const D = S.map((x, j) => sub(x, C[j])),
    L = norm(D);
  if (
    mul(I(pane.inward), sub(owner[k], gate.box[k]))[0] <= 0 ||
    mul(I(pane.inward), sub(gate.box[k], S[k]))[0] <= 0
  )
    return;
  if (L[0] <= r[1]) return;
  const u = div(r, L),
    cosCap = sqrt(sub(one, sq(u)));
  const delta = S.map((x, j) => sub(x, owner[j])),
    distance = norm(delta),
    direction = delta.map((x) => div(x, distance));
  const incidence = clamp(dot(emitter.unit, direction.map(neg)));
  const cosine = clamp(mul(I(-pane.inward), direction[k]));
  if (!cosine[0] || !incidence[0]) return;
  // A visible entrance normal has nonnegative dot product with S-C.
  // Its projection on a coordinate opposed to the source is limited
  // by the corresponding tangent circle. This excludes tangent backing.
  const front = entrance(C, r, S);
  function below(axis, plane, edge) {
    const slope = divide(sub(S[axis], edge), sub(S[k], plane));
    const offset = sub(sub(C[axis], edge), mul(slope, sub(C[k], plane)));
    const w = div(offset, sqrt(add(one, sq(slope))));
    if (w[0] >= r[1]) return zero;
    if (w[1] <= -r[1]) return one;
    const transverse = sqrt(sub(one, sq(div(w, L))));
    if (!(transverse[0] > 0)) return [0, 1];
    const threshold = div(mul(neg(w), [cosCap[0], 1]), mul(r, transverse));
    return [diskCDF(threshold[0])[0], diskCDF(threshold[1])[1]];
  }
  function strip(j, plane, span) {
    if (span[0] >= span[1]) return zero;
    return clamp(sub(below(j, plane, I(span[1])), below(j, plane, I(span[0]))));
  }
  let open = one;
  for (const j of uv) {
    const [l, h] = gate.range[j].map(I);
    const fraction = clamp(sub(below(j, gate.box[k], h), below(j, gate.box[k], l)));
    open = [Math.max(0, sub(add(open, fraction), one)[0]), Math.min(open[1], fraction[1])];
  }
  const groups = shutter?.centredBands?.() ?? [];
  let excluded = zero,
    certain = 0;
  for (const { plane, yi, zi, inner, outer } of groups) {
    const X = I(plane);
    for (const band of [outer, inner]) {
      const long = strip(uv[zi], X, band.z);
      if (!long[1]) continue;
      const short = clamp(band.measure.intervals.reduce((v, span) => add(v, strip(uv[yi], X, span)), zero));
      if (band === outer) excluded = add(excluded, I(Math.min(short[1], long[1])));
      else certain = Math.max(certain, sub(add(short, long), one)[0]);
    }
  }
  let fraction = [Math.max(0, sub(open, excluded)[0]), Math.min(open[1], sub(one, I(certain))[1])];
  const unresolved = [];
  for (const [i, box] of obstacles.entries()) {
    if (
      box === owner ||
      i === pane.id ||
      i === lampId ||
      (groups.length && shutter.containsOwner(i - obstacles.length + rounded.length))
    )
      continue;
    // Coplanar frame sheets disjoint from the open gate have zero measure.
    if (frameOutside(box, i, gate, k, uv, sheets)) continue;
    if (clearBoxFlight(front, S, [box])) continue;
    unresolved.push(i);
  }
  if (unresolved.length) fraction[0] = 0;
  const reverse = panePupil(C, r, owner, gate, pane, emitter, obstacles, rounded, lampId, sheets);
  const plate = clamp(sub(one, pane.law.range(reverse?.cosine ?? cosine, false)));
  const length = div(mul(I(pane.inward), sub(front[k], gate.box[k])), cosine);
  const area = mul(I(4), norm(emitter.normal.map(I)));
  const measure = mul(mul(area, mul(pi, sq(u))), div(incidence, [cosCap[0], 1]));
  const index = I(law.ior),
    T0 = div(mul(I(4), index), sq(add(one, index)));
  const shortest = mul(mul(I(2), r), sqrt(sub(one, div(one, sq(index)))));
  const bands = axes.map((c) => {
    if (!tint[c]) return { incident: zero, absorbed: zero, escaped: zero };
    const depth = mul(reverse?.length ?? length, sigma[c]),
      air = [beerEnclosure(depth[1])[0], beerEnclosure(Math.max(0, depth[0]))[1]];
    const gain = mul(plate, mul(air, I(tint[c])));
    const incident = mul(reverse?.measure ?? mul(measure, fraction), gain).map((x) => Math.max(0, x));
    if (!law.absorption[c]) return { incident, absorbed: zero, escaped: incident };
    const absorption = I(law.absorption[c]),
      A = beerEnclosure(mul(shortest, absorption)[0])[1];
    const least = beerEnclosure(mul(mul(I(2), r), absorption)[1])[0];
    let capture = 0;
    const admitted = reverse ? 1 : fraction[0];
    if (admitted > 0 && A < 1) {
      // 1/absorption = 1/T + A/(1-A). Among subsets of area
      // fraction f the grazing annulus maximizes the integral of 1/mu.
      const inverse = add(div(I(2), mul(T0, sqrt(I(admitted)))), div(I(A), sub(one, I(A))));
      capture = Math.max(0, div(I(incident[0]), inverse)[0]);
    }
    const absorbed = [capture, mul(I(incident[1]), sub(one, I(least)))[1]];
    const escaped = [Math.max(0, mul(I(incident[0]), I(least))[0]), sub(I(incident[1]), I(capture))[1]];
    return { incident, absorbed, escaped };
  });
  return { fraction, open, excluded, certain, unresolved, measure, reverse, bands };
}
export function bindSpherePupil(unit, light) {
  if (!unit) return;
  const bands = unit.bands.map((band, c) =>
    Object.fromEntries(
      Object.entries(band).map(([key, value]) => [
        key,
        light[c] && value[1] ? mul(I(light[c]), value).map((x) => Math.max(0, x)) : I(0),
      ]),
    ),
  );
  return { ...unit, bands };
}

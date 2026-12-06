import { interval as I, add, mul, div, sqrt, beerEnclosure } from '../elementary-interval.js';
import { sheetChart } from '../sheet-geometry.js';
import { crossQ, dotQ, divQ } from '../authored-scalar.js';
import { clearMoments } from './illuminated-air-mass.js';
import { possibleFlightOrigins } from './convex-flight-clearance.js';
import { pairedApertureMoments } from './paired-aperture-moments.js';
import { visibleMass, visibleVolumes } from './illuminated-air-collector.js';
const zero = I(0),
  blank = () => [0, 0, 0];
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const sq = (r) => {
  const a = [Math.max(0, r[0], -r[1]), Math.max(-r[0], r[1])];
  return mul(a, a);
};
const norm2 = (v) => v.reduce((s, x) => add(s, sq(x)), zero);
const dot = (a, b) => a.reduce((s, x, j) => add(s, mul(x, b[j])), zero);
const axes = [0, 1, 2];
const times = (a, b) => (a && b ? Math.max(0, mul(I(a), I(b))[0]) : 0);
const sumRGB = (a, b) => a.map((x, j) => (x && b[j] ? Math.max(0, add(I(x), I(b[j]))[0]) : x || b[j]));

function sheetPower(p, v, area, centre, variance, n, C, target, sigma) {
  const m = v.moments,
    transverse = p.transverse;
  const mean = m.first.map((x) => div(x, m.area)),
    diag = m.second.map((x) => div(x, m.area));
  const xy = div(m.mixed, m.area),
    velocity = p.slopes.slice();
  velocity[p.k] = I(p.sign);
  const covariance = diag.map((_, i) =>
    diag.map((_, j) => sub(i === j ? diag[i] : xy, mul(mean[i], mean[j]))),
  );
  const third = diag.map((_, i) =>
    sub(sub(div(m.radialThird[i], m.area), mul(mean[i], add(...diag))), mul(I(2), dot(covariance[i], mean))),
  );
  const r = v.centre.map((x, j) => sub(x, centre[j]));
  const h = dot(n, r);
  const admitted = h[0];
  if (!(admitted > 0)) return blank();
  const distance2 = add(add(norm2(r), v.variance), variance);
  const n2 = transverse.map((j) => n[j]),
    r2 = transverse.map((j) => r[j]);
  const depthCov = mul(dot(n, velocity), v.varDepth);
  const weightedCov = add(
    mul(depthCov, dot(r, velocity)),
    dot(
      n2,
      covariance.map((row) => dot(row, r2)),
    ),
  );
  const negative = I(
    Math.max(
      0,
      -dot(
        n,
        v.footprint.map((x, j) => sub(x, C[j])),
      )[0],
    ),
  );
  // E[h r²] uses the true source centroid, covariance and third
  // central moment. A possible negative h is charged separately.
  const weighted2 = add(mul(add(h, negative), distance2), add(mul(I(2), weightedCov), dot(n2, third)));
  const reach = norm2(v.footprint.map((x, j) => sub(x, target[j])));
  const rms2 = Math.min(reach[1], div(weighted2, I(admitted))[1]);
  if (!(rms2 > 0 && Number.isFinite(rms2))) return blank();
  const rms = sqrt(I(rms2));
  const incoming = p.metric
    ? Math.min(
        v.incomingMax[1],
        div(add(mul(add(h, negative), v.incoming), mul(I(p.metric), depthCov)), I(admitted))[1],
      )
    : 0;
  const travel = add(rms, I(Math.max(0, incoming)));
  const kernel = div(mul(mul(v.volume, area), I(admitted)), mul(I(rms2), rms));
  if (!(kernel[0] > 0)) return blank();
  return p.floor.map((f, c) =>
    times(f, mul(mul(kernel, sigma[c]), beerEnclosure(Math.max(0, mul(sigma[c], travel)[1])))[0]),
  );
}

// Integrate over the full finite surface and the same illuminated volume
// used by read(). The receiving normal reweights the joint travel law.
export function finiteAirSheetPower(sheet, side, families, sigma, blocks, project) {
  if (![1, -1].includes(side)) return;
  const chart = sheetChart(sheet),
    normal = crossQ(chart.axisU, chart.axisV),
    norm = sqrt(I(dotQ(normal, normal)));
  if (!(norm[0] > 0)) return;
  const n = normal.map((x) => div(mul(I(side), I(x)), norm)),
    A = mul(I(4), norm);
  const C = chart.center.map(I),
    U = chart.axisU.map(I),
    V = chart.axisV.map(I);
  const vertices = [
    [-1, -1],
    [1, -1],
    [1, 1],
    [-1, 1],
  ].map(([a, b]) => C.map((x, j) => add(x, add(mul(I(a), U[j]), mul(I(b), V[j])))));
  const target = C.map((_, j) => [
    Math.min(...vertices.map((p) => p[j][0])),
    Math.max(...vertices.map((p) => p[j][1])),
  ]);
  target.vertices = vertices;
  const receiverVariance = div(add(norm2(U), norm2(V)), I(3));
  const nSquared = dotQ(normal, normal);
  const frame = [crossQ(chart.axisV, normal), crossQ(normal, chart.axisU), normal].map((row) =>
    row.map((x) => I(divQ(x, nSquared))),
  );
  const receiverBox = [
    [-1, 1],
    [-1, 1],
    [0, 0],
  ];
  const projected = new WeakMap();
  function inFrame(box) {
    if (!projected.has(box)) {
      const r = box.map((x, j) => sub(x, C[j]));
      projected.set(
        box,
        frame.map((axis) => dot(axis, r)),
      );
    }
    return projected.get(box);
  }
  let contributing = 0,
    pairs = 0,
    groups = 0;
  function finitePart(p, v, area = A, centre = C, variance = receiverVariance) {
    const answer = sheetPower(p, v, area, centre, variance, n, C, target, sigma);
    if (answer.some(Boolean)) contributing++;
    return answer;
  }
  // A blocker can remove only the product of its possible birth
  // positions and its possible receiving positions. This still leaves
  // illuminated pairs when every single source or receiver is partly
  // occulted. Integrate the union of the exclusions on this common measure.
  function paired(p) {
    const v = visibleMass(p, target, [], p.lo, p.hi, project);
    if (!v) return blank();
    const from = axes.map((j) => (j === p.k ? [p.lo, p.hi] : p.domain[p.transverse.indexOf(j)]));
    const to = project(p, target),
      depth = sub([p.lo, p.hi], I(p.origin));
    const pull = (x, j) => sub(x, mul(p.slopes[j], depth));
    const recv = { from: receiverBox, to: inFrame(v.footprint), pull: () => [-1, 1] };
    const masks = [];
    for (const b of blocks) {
      const birth = possibleFlightOrigins(v.footprint, target, b, p.transverse, {
        from,
        to,
        obstacle: project(p, b),
        pull,
      });
      if (!birth || birth.some(([l, h]) => l >= h)) continue;
      const hit = possibleFlightOrigins(target, v.footprint, b, [0, 1], { ...recv, obstacle: inFrame(b) });
      if (!hit || hit.some(([l, h]) => l >= h)) continue;
      masks.push({ birth, hit, id: masks.length });
    }
    pairs += masks.length;
    let answer = blank();
    for (const { birth, moments } of pairedApertureMoments(masks)) {
      const allowed = birth.length ? clearMoments(p.domain, p.masks.concat(birth)) : v.moments;
      if (!(allowed.area[0] > 0 && moments[0][0] > 0)) continue;
      const donor = birth.length ? visibleMass(p, target, [], p.lo, p.hi, project, allowed) : v;
      const [u, w, u2, uw, w2] = moments.slice(1).map((m) => div(m, moments[0]));
      const centre = C.map((x, j) => add(x, add(mul(u, U[j]), mul(w, V[j]))));
      const variance = add(
        mul(norm2(U), sub(u2, sq(u))),
        add(mul(norm2(V), sub(w2, sq(w))), mul(mul(I(2), dot(U, V)), sub(uw, mul(u, w)))),
      );
      answer = sumRGB(answer, finitePart(p, donor, mul(norm, moments[0]), centre, variance));
      groups++;
    }
    return answer;
  }
  const bySource = families.map((options) => {
    const [first, shared, extra] = options.map((parts) =>
      parts.reduce((a, p) => {
        const clear = visibleVolumes(p, target, blocks, project).reduce(
          (b, v) => sumRGB(b, finitePart(p, v)),
          blank(),
        );
        const joint = paired(p);
        return sumRGB(
          a,
          clear.map((x, c) => Math.max(x, joint[c])),
        );
      }, blank()),
    );
    return sumRGB(
      extra,
      first.map((a, c) => Math.max(a, shared[c])),
    );
  });
  return { power: bySource.reduce((a, b) => sumRGB(a, b), blank()), bySource, contributing, pairs, groups };
}

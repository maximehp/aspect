// Total radiative power entering through one physical pane per unit
// emitter radiance. Each shutter band is an umbra for the entire emitter.
import { exact, addQ, subQ, mulQ, absQ, dotQ, crossQ } from '../authored-scalar.js';
import { interval as I, add, mul, div, sqrt, pi } from '../elementary-interval.js';
import { plateReflector } from './pane-room-return.js';
import { directionalShutterArea } from './directional-shutter-area.js';
import { projectedAperturePrimitive } from './projected-aperture-primitive.js';
const zero = exact(0),
  axes = [0, 1, 2];
const cmp = (a, b) => {
  const v = a.n * b.d - b.n * a.d;
  return v < 0n ? -1 : v > 0n ? 1 : 0;
};
const min = (a, b) => (cmp(a, b) < 0 ? a : b),
  max = (a, b) => (cmp(a, b) > 0 ? a : b);
const limits = (values) => [values.reduce(min), values.reduce(max)];
function available(frame, shadow) {
  const masks = shadow
    .map((b) =>
      b.map(([lo, hi], j) => [
        max(frame[j][0], lo.map((t) => t.b).reduce(max)),
        min(frame[j][1], hi.map((t) => t.b).reduce(min)),
      ]),
    )
    .filter((b) => b.every(([l, h]) => cmp(l, h) < 0));
  const cuts = [...frame[0], ...masks.flatMap((b) => b[0])].sort(cmp);
  let area = zero;
  for (let i = 1; i < cuts.length; i++) {
    const l = cuts[i - 1],
      h = cuts[i];
    if (!cmp(l, h)) continue;
    const intervals = masks
      .filter((b) => cmp(b[0][0], h) < 0 && cmp(b[0][1], l) > 0)
      .map((b) => b[1])
      .sort((a, b) => cmp(a[0], b[0]));
    let z = frame[1][0],
      span = zero;
    for (const [a, b] of intervals) {
      if (cmp(a, z) > 0) span = addQ(span, subQ(a, z));
      z = max(z, b);
    }
    area = addQ(area, mulQ(subQ(h, l), addQ(span, subQ(frame[1][1], z))));
  }
  return area;
}
export function windowBeamGeometry(gate, lamp, sourceChart, k, gateArea, index, tint, shutterMeasure) {
  const uv = axes.filter((j) => j !== k),
    G = axes.map((j) => limits(gate.map((p) => p[j]))),
    E = axes.map((j) => limits(lamp.map((p) => p[j]))),
    frame = uv.map((j) => G[j]);
  let open = gateArea[1];
  const delta = gate.map((p) => p.map((x, j) => subQ(x, sourceChart.center[j])));
  const n = crossQ(sourceChart.axisU, sourceChart.axisV);
  const projected = delta.map((p) => absQ(dotQ(n, p))).reduce(max);
  const gap = axes.map((j) => max(zero, max(subQ(E[j][0], G[j][1]), subQ(G[j][0], E[j][1]))));
  const distance2 = dotQ(gap, gap);
  const axial = limits(lamp.map((p) => absQ(subQ(gate[0][k], p[k]))));
  const slopes = uv.map((j) => {
    const vals = lamp.flatMap((s) => G[j].map((x) => div(I(subQ(s[j], x)), I(absQ(subQ(s[k], gate[0][k]))))));
    return [Math.min(...vals.map((a) => a[0])), Math.max(...vals.map((a) => a[1]))];
  });
  // The native line-intercept measure uses dy/dx with its signed axial
  // coordinate. The original angular primitive uses positive axial distance.
  const signed = cmp(lamp[0][k], gate[0][k]) > 0 ? slopes : slopes.map(([l, h]) => [-h, -l]);
  const cut = shutterMeasure?.bind(signed);
  let transverseOpening;
  if (cut) {
    const outer = cut(frame.map(([l, h]) => [I(l)[0], I(h)[1]]));
    const inner = cut(frame.map(([l, h]) => [I(l)[1], I(h)[0]]));
    // Both coordinates of the lower moment use the inner aperture's
    // lower edge, which only decreases its nonnegative integrand.
    const aligned = gate.every((p) => uv.every((j) => G[j].some((q) => cmp(q, p[j]) === 0)));
    if (outer)
      transverseOpening = {
        area: [aligned ? (inner?.area[0] ?? 0) : 0, Math.min(gateArea[1], outer.area[1])],
        first: outer.first.map((v, j) => [aligned ? (inner?.first[j][0] ?? 0) : 0, v[1]]),
      };
  }
  if (transverseOpening) open = Math.min(open, transverseOpening.area[1]);
  const cone = slopes.flat().every(Number.isFinite)
    ? projectedAperturePrimitive(slopes, [0, 0, 1])[1]
    : pi[1];
  const total = distance2.n
    ? div(mul(I(4), mul(I(projected), I(axial[1]))), I(mulQ(distance2, distance2)))[1]
    : pi[1];
  const projectedAngle = Math.min(pi[1], total, cone);
  // At normal incidence the thin-plate s power is maximal. For index
  // <= 1+sqrt(2) the unpolarized average is also maximal there.
  const n2 = mul(I(index), I(index)),
    normal = div(mul(I(2), I(index)), add(I(1), n2));
  const maxPlate =
    add(n2, [-1, -1])[1] <= mul(I(2), I(index))[0] ? normal[1] : mul(I(0.5), add(I(1), normal))[1];
  function residence(mediumBox, diagonal) {
    if (!cut) return;
    const ax = cmp(lamp[0][k], gate[0][k]) > 0 ? -1 : 1;
    const norm = sqrt(
      signed.reduce((a, r) => {
        const v = I(Math.max(-r[0], r[1]));
        return add(a, mul(v, v));
      }, I(1)),
    )[1];
    if (!Number.isFinite(norm) || !Number.isFinite(diagonal)) return;
    const speeds = signed.map((r) => {
      const [lo, hi] = ax > 0 ? r : [-r[1], -r[0]];
      if (lo > 0) return Math.max(0, div(I(lo), I(norm))[0]);
      if (hi < 0) return -Math.max(0, div(I(-hi), I(norm))[0]);
      return 0;
    });
    const drag = uv.map((j) => [I(mediumBox[j][0])[0], I(mediumBox[j][1])[1]]);
    const travel = ax > 0 ? subQ(mediumBox[k][1], gate[0][k]) : subQ(gate[0][k], mediumBox[k][0]);
    const limit = Math.max(0, Math.min(diagonal, mul(I(travel), I(norm))[1]));
    const aperture = frame.map(([l, h]) => [I(l)[0], I(h)[1]]);
    const mass = cut.residence(aperture, drag, speeds, limit);
    // Radiance-weighted mean path numerator, per unit source radiance.
    // Every surviving ray must pass the same finite physical opening.
    if (!Number.isFinite(mass)) return;
    const moment = tint.map(
      (v) => mul(I(mass), mul(I(v), mul(I(projectedAngle), I(Math.min(1, maxPlate)))))[1],
    );
    return { mass, moment, speeds, limit };
  }
  let planeBeam;
  if (cut && gate.every((p) => uv.every((j) => G[j].some((q) => cmp(q, p[j]) === 0)))) {
    const norm = sqrt(
      signed.reduce((a, r) => {
        const v = I(Math.max(-r[0], r[1]));
        return add(a, mul(v, v));
      }, I(1)),
    )[1];
    const far = G.map(([l, h], j) => max(absQ(subQ(E[j][1], l)), absQ(subQ(h, E[j][0]))));
    const r2 = dotQ(far, far);
    const face = delta.map((d) => dotQ(n, d)).reduce(min);
    const kernel = face.n > 0n && r2.n ? div(mul(I(4), mul(I(face), I(axial[0]))), I(mulQ(r2, r2)))[0] : 0;
    const plate = plateReflector(index),
      mu = div(I(1), I(norm))[0];
    const least = Math.max(0, add(I(1), I(-plate.range([Math.max(0, mu), 1])[1]))[0]);
    const weight = [
      tint.map((v) => (v && kernel ? Math.max(0, mul(I(v), mul(I(least), I(kernel)))[0]) : 0)),
      tint.map((v) => (v ? mul(I(v), mul(I(projectedAngle), I(Math.min(1, maxPlate))))[1] : 0)),
    ];
    const sourceNorm=sqrt(I(dotQ(n,n))),sourceArea=mul(I(4),sourceNorm);
    planeBeam = {
      k,
      uv,
      gate: I(gate[0][k]),
      frame: frame.map((r) => r.map(I)),
      cut,
      slopes: signed,
      sign: cmp(gate[0][k], lamp[0][k]),
      norm,
      weight,
      owns: shutterMeasure.containsOwner,
      perspectiveOpen:shutterMeasure.perspectiveOpen,
      wideSource:signed.some(([l,h])=>l<=0 && h>=0),
      sourceDepthUpper: mul(I(cmp(gate[0][k], lamp[0][k])), [
        I(subQ(E[k][0], gate[0][k]))[0],
        I(subQ(E[k][1], gate[0][k]))[1],
      ])[1],
      plate,
      sourcePupil: {
        u: sourceChart.axisU.map(I),
        v: sourceChart.axisV.map(I),
        radius2: I(
          addQ(
            addQ(dotQ(sourceChart.axisU, sourceChart.axisU), dotQ(sourceChart.axisV, sourceChart.axisV)),
            mulQ(exact(2), absQ(dotQ(sourceChart.axisU, sourceChart.axisV))),
          ),
        ),
        corners: [0, 2, 3, 1].map((i) => lamp[i].map(I)),
        areaRange: sourceArea,

        origin: sourceChart.center.map(I),
        unit: n.map((v) => div(I(v), sourceNorm)),
        area: sourceArea[1],
        box: E.map(([l, h]) => [I(l)[0], I(h)[1]]),
      },
      tint,
      sourceBox: E.map(([l, h]) => [I(l)[0], I(h)[1]]),
    };
  }
  return {
    planeBeam,
    residence,
    sourceShutter: cut && { containsOwner: shutterMeasure.containsOwner, status: cut.status, centredBands:cut.centredBands },
    openArea: open,
    transverseOpening,
    frame,
    slopes,
    cone,
    k,
    g: gate[0][k],
    maxPlate,
    tint,
    projectedAngle,
    power: tint.map((v) =>
      v && open && projectedAngle
        ? mul(I(v), mul(I(Math.min(1, maxPlate)), mul(I(open), I(projectedAngle))))[1]
        : 0,
    ),
  };
}
export function windowEntryPower(beam, shadow, cores) {
  const { frame, slopes, cone, k, g, maxPlate, tint, projectedAngle } = beam;
  const uv = axes.filter((j) => j !== k);
  const open = Math.min(beam.openArea, I(available(frame, shadow))[1]);
  const motion = directionalShutterArea(cores, uv, frame, slopes, g, k);
  const rectangleArea = I(mulQ(subQ(frame[0][1], frame[0][0]), subQ(frame[1][1], frame[1][0])));
  const remaining = add(mul(rectangleArea, I(cone)), I(-(motion?.blocked ?? 0)))[1];
  const etendue = I(Math.max(0, Math.min(mul(I(open), I(projectedAngle))[1], remaining)));
  return {
    ...beam,
    openArea: open,
    shadow: motion,
    power: tint.map((v) =>
      v && open && projectedAngle ? mul(mul(I(v), I(Math.min(1, maxPlate))), etendue)[1] : 0,
    ),
  };
}

// The broad parallel emitter and the pane constrain both angular axes.
// On a perpendicular matte, one axis of the window/shutter arrangement
// depends on normal depth alone; the longitudinal source limit retains
// the arbitrary receiver position along the common extrusion.
import { subQ } from '../authored-scalar.js';
import { interval as I, add, mul, div, sqrt } from '../elementary-interval.js';
import { rationalSlitOpening } from './rational-slit-opening.js';
import { weightedAngularOpening } from './weighted-aperture-moments.js';
import { openIntervals } from './illuminated-diffuse-transfer.js';
const sub = (a, b) => add(a, [-b[1], -b[0]]),
  sq = (a) => mul(a, a),
  scale = (s, a) => mul(I(s), a);
const pos = (x) => Math.max(0, x[0], -x[1]);
const zeros = () => [I(0), I(0), I(0)];
function longitudinal(l, h) {
  if (l >= h) return zeros();
  const width = sub(I(h), I(l)),
    mid = scale(0.5, add(I(h), I(l))),
    v = div(sq(width), I(12)),
    a = sq(mid);
  return [
    width,
    mul(width, add(a, v)),
    mul(width, add(sq(a), add(scale(6, mul(a, v)), div(sq(sq(width)), I(80))))),
  ];
}
function product(y, u) {
  return [
    mul(y[0], u[0]),
    add(mul(y[1], u[0]), mul(y[0], u[1])),
    add(mul(y[2], u[0]), add(scale(2, mul(y[1], u[1])), mul(y[0], u[2]))),
  ];
}
export function perpendicularSkyOpening({
  receiverPlane,
  gate,
  emitter,
  patch,
  k,
  sign,
  jset,
  normal,
  shutters,
  blockers,
  spill,
  entryAir,
  sigma,
  coating,
  plate,
}) {
  if (!normal[0] || emitter.normal !== k || !emitter.axial || shutters.some((b) => b.profile.j !== jset[0]))
    return;
  const [y, z] = jset,
    sy = normal[0],
    plane = patch[y],
    axis = (v) => scale(sign, v),
    extent = axis(patch[k]);
  if (plane[1] - plane[0] > 32 * Number.EPSILON * Math.max(1, Math.abs(plane[0]))) return;
  const X = sign > 0 ? patch[k] : [-patch[k][1], -patch[k][0]];
  const G = axis(gate.centre[k]),
    E = axis(emitter.centre[k]);
  if (X[0] <= G[1] || G[0] <= E[1]) return;
  function vertex(p, e) {
    const h = scale(sy, sub(p[y], plane)),
      pole = axis(p[k]);
    return [h[e], pole[e]];
  }
  const ends = (s, e) =>
    [0, 1].map((b) => {
      const v = s.centre.slice();
      v[y] = I(s.qbox[y][sy > 0 ? b : 1 - b]);
      return vertex(v, e === b ? 0 : 1);
    });
  // For the lower visible measure, admissible windows shrink and
  // shadow intervals widen. The upper reverses these inclusions.
  const core = shutters.map((b) => b.profile.coreRows()),
    exterior = shutters.map((b) => b.profile.outerPoints());
  for (const body of shutters) {
    const bounds = axis(body.box[k]);
    if (bounds[0] <= E[1] || bounds[1] >= X[0]) return;
  }
  const gSlope = div(scale(sy, sub(gate.box[y], plane)), sub(X, G)),
    eSlope = div(scale(sy, sub(emitter.box[y], plane)), sub(X, E));
  const slopes = [Math.max(0, gSlope[0], eSlope[0]), Math.min(gSlope[1], eSlope[1])];
  if (slopes[0] >= slopes[1]) return;
  const tangent = shutters.map((b) => b.profile.pencilSection(slopes, sy, false));
  const laws = [0, 1].map((e) => {
    const frame = [gate, emitter].map((s) => ends(s, 1 - e));
    const masks = shutters.map((_, i) => {
      const points = (e ? tangent[i]?.inner : tangent[i]?.outer) ?? (e ? core[i].flat() : exterior[i]);
      return [points.map((p) => vertex(p, e)), points.map((p) => vertex(p, 1 - e))];
    });
    return rationalSlitOpening(X, [frame.map((v) => v[0]), frame.map((v) => v[1])], masks);
  });
  if (!laws.every(Boolean)) return;
  const coreDepth = shutters.length
    ? [
        Math.min(...shutters.map((b) => axis(b.box[k])[0])),
        Math.max(...shutters.map((b) => axis(b.box[k])[1])),
      ]
    : undefined;
  const coreZ = [
    Math.max(...core.map((rows) => Math.max(...rows.map((r) => r[0][z][1])))),
    Math.min(...core.map((rows) => Math.min(...rows.map((r) => r[1][z][0])))),
  ];
  const interior = [];
  let exteriorCap = 0;
  for (const b of blockers) {
    if (b.sh && BigInt(sy) * subQ(b.sh.qbox[y][sy > 0 ? 1 : 0], receiverPlane).n <= 0n) continue;
    const pole = axis(b.box[k]);
    if (pole[0] >= extent[1] || pole[1] <= E[0]) continue;
    if (pole[0] >= G[1]) {
      interior.push({ at: pole[0], span: b.box[z] });
      continue;
    }
    // Opaque material outside the pane can interrupt the continuation to
    // the sky. Its whole solid angle bounds the missing diffuse response.
    const gap = pos(sub(extent, pole));
    if (gap <= 0) {
      exteriorCap = Infinity;
      continue;
    }
    const width = b.box.map(([l, h]) => sub(I(h), I(l)));
    const area = b.sh
      ? scale(4, sqrt(b.sh.exactNormal.map((v) => sq(I(v))).reduce(add, I(0))))
      : scale(2, add(mul(width[0], width[1]), add(mul(width[0], width[2]), mul(width[1], width[2]))));
    exteriorCap = add(I(exteriorCap), div(area, sq(I(gap))))[1];
  }
  const thresholds = [
    ...new Set([X[0], ...interior.map((b) => b.at).filter((x) => x > X[0] && x < X[1])]),
  ].sort((a, b) => a - b);
  const span = [Math.min(patch[z][0], gate.box[z][0]), Math.max(patch[z][1], gate.box[z][1])];
  const clear = thresholds.map((x) =>
    openIntervals(
      ...span,
      interior.filter((b) => b.at <= x).map((b) => b.span),
    ),
  );
  const zEnds = (s) => s.qbox[z].map(I);
  const gZ = zEnds(gate),
    eZ = zEnds(emitter);
  function read(p) {
    const x = sign > 0 ? p[k] : [-p[k][1], -p[k][0]];
    if (x[0] < X[0] || x[1] > X[1]) return;
    const H = sub(x, G),
      D = sub(x, E);
    const v = laws.map((l) => l.read(x[0], x[1]));
    if (!v.every(Boolean)) return;
    function along(ends, depth, e) {
      const low = div(sub(ends[0], p[z]), depth),
        high = div(sub(ends[1], p[z]), depth);
      return [low[1 - e], high[e]];
    }
    const clipped = (a, b) => [Math.max(a[0], b[0]), Math.min(a[1], b[1])];
    const window = [0, 1].map((e) => clipped(along(gZ, H, e), along(eZ, D, e)));
    let l = 0,
      h = thresholds.length - 1;
    while (l < h) {
      const j = (l + h + 1) >> 1;
      if (x[1] >= thresholds[j]) l = j;
      else h = j - 1;
    }
    const bands = clear[l],
      P = p[z][0];
    l = 0;
    h = bands.length;
    while (l < h) {
      const j = (l + h) >> 1;
      if (bands[j][1] <= P) l = j + 1;
      else h = j;
    }
    const gap = bands[l];
    let open = [0, 0];
    if (gap && gap[0] < P && p[z][1] < gap[1]) open = clipped(window[0], along(gap.map(I), H, 0));
    return [0, 1].map((e) => {
      const vertical = v[e],
        u = window[e];
      if (!vertical || u[0] >= u[1] || vertical.vertical[0] >= vertical.vertical[1]) return [0, 0, 0];
      let m;
      if (!e) m = product(vertical.open, longitudinal(...open));
      else if (!coreDepth) m = product(vertical.open, longitudinal(...u));
      else {
        const c = clipped(u, along(coreZ.map(I), sub(x, coreDepth), 0));
        if (c[0] >= c[1]) m = product(vertical.bare(), longitudinal(...u));
        else {
          const left = longitudinal(u[0], c[0]),
            right = longitudinal(c[1], u[1]);
          const full = product(
            vertical.bare(),
            left.map((a, i) => add(a, right[i])),
          );
          m = product(vertical.open, longitudinal(...c)).map((a, i) => add(a, full[i]));
        }
      }
      if (m[0][1] <= 0 || (!e && exteriorCap === Infinity)) return [0, 0, 0];
      const lengths = e ? mul(I(entryAir), H)[0] : add(H, I(spill))[1];
      const r = [u, vertical.vertical].map((a) => [pos(a), Math.max(-a[0], a[1])]);
      const range = add(sq(r[0]), sq(r[1]));
      const light = weightedAngularOpening(
        { mass: m[0], first: m[1], second: m[2], range: [Math.max(0, range[0]), range[1]] },
        e,
        Math.max(0, lengths),
        sigma,
        coating,
        plate,
      );
      return e || !exteriorCap
        ? light
        : light.map((q, i) => Math.max(0, sub(I(q), mul(I(exteriorCap), coating[i]))[0]));
    });
  }
  return {
    read,
    programs: laws.map((l) => ({
      events: l.events,
      programs: l.programs,
      coefficients: l.coefficients,
      maxPoles: l.maxPoles,
    })),
    donor: {
      x: k,
      y,
      z,
      sign,
      sy,
      G,
      E,
      gateZ: gZ,
      emitterZ: eZ,
      coating,
      sigma,
      plate,
      spill,
      exteriorCap,
      integral: laws[0].integral,
      momentSignature: laws[0].momentSignature,
      depthPrimitive: laws[0].depthPrimitive,
      slabs: thresholds.map((l, i) => ({ l, h: thresholds[i + 1] ?? X[1], clear: clear[i] })),
    },
    clearance: clear.length,
    exteriorCap,
  };
}

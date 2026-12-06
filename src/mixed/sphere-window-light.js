// Unscattered finite emission entering a homogeneous sphere through a
// pane. All screens restrict the same rotating line before its emitter.
import { interval as I, add, mul, div, sqrt, beerEnclosure } from '../elementary-interval.js';
import { exact, addQ, subQ, mulQ, divQ, dotQ, crossQ } from '../authored-scalar.js';
import { exactBoxGeometry } from '../rounded-box.js';
import { clearBoxFlight } from './convex-flight-clearance.js';
import { rotationWindows, finiteRotationReceiver } from './sphere-rotation-aperture.js';
const axes = [0, 1, 2],
  one = I(1),
  zero = I(0);
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const dot = (a, b) => a.reduce((s, x, j) => add(s, mul(x, b[j])), zero);
const scale = (v, x) => v.map((a) => mulQ(a, x));
function faces(center, vectors, kind) {
  const out = [];
  for (const [i, v] of vectors.entries())
    for (const sign of [-1, 1]) {
      const shift = scale(v, exact(sign));
      const axisU = vectors[(i + 1) % 3],
        axisV = vectors[(i + 2) % 3];
      if (!axisU.some((x) => x.n) || !axisV.some((x) => x.n)) continue;
      out.push({ kind, chart: { center: center.map((x, j) => addQ(x, shift[j])), axisU, axisV } });
    }
  return out;
}
function outerBox(box) {
  const half = exact(0.5),
    center = box.map(([l, h]) => mulQ(half, addQ(exact(l), exact(h))));
  const vectors = box.map(([l, h], i) =>
    axes.map((j) => (i === j ? mulQ(half, subQ(exact(h), exact(l))) : exact(0))),
  );
  return faces(center, vectors, 'possible');
}
function roundedScreens(shape) {
  const { center, axes: rows, halfSize, radius } = exactBoxGeometry(shape);
  const columns = axes.map((i) => crossQ(rows[(i + 1) % 3], rows[(i + 2) % 3]));
  const det = dotQ(rows[0], columns[0]);
  if (!det.n) return;
  const vectors = columns.map((v, j) => scale(v, divQ(halfSize[j], det)));
  if (!radius.n) return faces(center, vectors);
  // The native rounded solid is the sum of a core and a ball in
  // local coordinates. Extruding that core by the radius on any one
  // axis stays inside. Use its thinnest dimension for the extrusion.
  const thin = axes.reduce((a, b) => (subQ(halfSize[a], halfSize[b]).n < 0n ? a : b));
  const inner = columns.map((v, j) =>
    scale(v, divQ(j === thin ? halfSize[j] : subQ(halfSize[j], radius), det)),
  );
  return [...faces(center, vectors, 'possible'), ...faces(center, inner, 'certain')];
}
function shutterScreens(shutter, k) {
  const groups = shutter?.centredBands?.();
  if (!groups?.length) return;
  const uv = axes.filter((j) => j !== k),
    screens = [],
    half = exact(0.5);
  for (const { plane, yi, zi, inner, outer } of groups) {
    if (
      !inner.measure.intervals.length ||
      inner.z[1] <= inner.z[0] ||
      inner.measure.intervals.length !== outer.measure.intervals.length
    )
      return;
    for (const [band, kind] of [
      [inner, 'certain'],
      [outer, 'possible'],
    ]) {
      for (const span of band.measure.intervals) {
        const center = axes.map(() => exact(0)),
          axisU = center.slice(),
          axisV = center.slice();
        center[k] = plane;
        for (const [axis, j, [l, h]] of [
          [axisU, uv[yi], span],
          [axisV, uv[zi], band.z],
        ]) {
          center[j] = mulQ(half, addQ(exact(l), exact(h)));
          axis[j] = mulQ(half, subQ(exact(h), exact(l)));
        }
        screens.push({ kind, chart: { center, axisU, axisV } });
      }
    }
  }
  return screens;
}
function flightScreens(owner, target, terminal, sheets, obstacles, rounded, gate, pane, bands, shutter) {
  const screens = bands ?? [];
  let uncertain = false;
  for (const [i, box] of obstacles.entries()) {
    if (box === owner || i === terminal || i === pane?.id) continue;
    if (
      gate
        ? clearBoxFlight(owner, gate.box, [box]) && clearBoxFlight(gate.box, target, [box])
        : clearBoxFlight(owner, target, [box])
    )
      continue;
    if (i < sheets.length) {
      screens.push({ chart: sheets[i].chart });
      continue;
    }
    // An enclosing volume can hide the whole segment without a boundary
    // crossing only if it contains both ends.
    if ([owner, target].every((b) => b.every(([l, h], j) => h >= box[j][0] && l <= box[j][1])))
      uncertain = true;
    const index = i - (obstacles.length - rounded.length);
    if (bands && shutter.containsOwner(index)) continue;
    const shape = rounded[index];
    const masks = shape ? roundedScreens(shape) : outerBox(box);
    if (!masks) return;
    screens.push(...masks);
  }
  return { screens, uncertain };
}
// The enclosing shell can extend beyond the actual gas. Clip the
// common flight parameter against the six affine clearance minima.
function gasFraction(ball, sheet, medium) {
  if (!medium) return 0;
  const { center, radius } = exactBoxGeometry(ball);
  let l = 0,
    h = 1;
  for (const j of axes)
    for (const e of [0, 1]) {
      const sign = exact(e ? -1 : 1);
      const margin = (x) => addQ(exact(medium.half[j]), mulQ(sign, subQ(x, exact(medium.center[j]))));
      const a = subQ(margin(center[j]), radius),
        b = margin(sheet.range[j][e]);
      if (a.n < 0n && b.n < 0n) return 0;
      if (a.n < 0n) l = Math.max(l, I(divQ(a, subQ(a, b)))[1]);
      if (b.n < 0n) h = Math.min(h, I(divQ(a, subQ(a, b)))[0]);
    }
  return Math.max(0, sub(I(h), I(l))[0]);
}
export function sphereSheetReceiver(ball, owner, id, sigma, sheets, obstacles, rounded, shell, medium, planes) {
  const sheet = sheets[id];
  if (
    !owner ||
    !sheet ||
    sheet.range.some(([l, h], j) => subQ(l, shell[j][0]).n < 0n || subQ(h, shell[j][1]).n > 0n)
  )
    return;
  const masks = flightScreens(owner, sheet.box, id, sheets, obstacles, rounded);
  if (!masks) return;
  const delta = sheet.box.map((x, j) => sub(x, owner[j]));
  const far = sqrt(dot(delta, delta))[1];
  return finiteRotationReceiver(
    exactBoxGeometry(ball),
    sheet.chart,
    masks.screens,
    {
      sigma,
      far,
      fraction: gasFraction(ball, sheet, medium),
      uncertain: masks.uncertain,
    },
    ball.material,
    id,
    planes,
  );
}
export function sphereWindowLight(
  ball,
  owner,
  gate,
  pane,
  tint,
  sigma,
  sheets,
  obstacles,
  rounded,
  lampId,
  light,
  shutter,
  pupil,
  medium,
  planes,
) {
  const authored = exactBoxGeometry(ball),
    center = authored.center.map(I),
    radius = I(authored.radius);
  const emitter = sheets[lampId],
    k = pane.axis,
    sign = I(pane.inward);
  const before = mul(sign, sub(owner[k], gate.box[k])),
    after = mul(sign, sub(gate.box[k], emitter.box[k]));
  const facing = dot(
    emitter.unit,
    owner.map((x, j) => sub(x, emitter.origin[j])),
  );
  if (before[0] <= 0 || after[0] <= 0 || facing[0] <= 0) return;
  const bands = shutterScreens(shutter, k);
  const masks = flightScreens(
    owner,
    emitter.box,
    lampId,
    sheets,
    obstacles,
    rounded,
    gate,
    pane,
    bands,
    shutter,
  );
  if (!masks) return;
  const { screens, uncertain } = masks;
  const delta = emitter.box.map((v, j) => sub(v, owner[j]));
  const length = sqrt(dot(delta, delta));
  const cone = length[0] > 0 ? div(mul(sign, [-delta[k][1], -delta[k][0]]), length) : [0, 1];
  const far = sqrt(
    gate.box.reduce((s, x, j) => {
      const q = sub(x, owner[j]);
      return add(s, mul(q, q));
    }, zero),
  )[1];
  const fraction = gasFraction(ball, gate, medium);
  function supply(n, d, perp) {
    const axial = mul(sign, [-d[k][1], -d[k][0]]);
    const cosine = [Math.max(0, cone[0], axial[0]), Math.min(1, cone[1], axial[1])];
    // An outer angular interval may include no true ray.
    if (cosine[0] > cosine[1]) return [axes.map(() => zero), axes.map(() => zero)];
    const height = mul(sign, sub(add(center[k], mul(radius, n[k])), gate.box[k]));
    const travel = cosine[0] > 0 ? div(height, cosine) : [0, far];
    // Project the plate eigenaxes onto the conserved sphere meridian.
    // The squared overlap is (paneNormal.perp)^2 / (1-cosine^2).
    const [s, p] = pane.law.polarRanges(cosine).map((r) => sub(one, r));
    const den = sub(one, mul(cosine, cosine));
    const overlap =
      den[0] > 0 ? div(mul(perp[k], perp[k]), den).map((x) => Math.min(1, Math.max(0, x))) : [0, 1];
    const base = axes.map((c) => {
      if (!light[c] || !tint[c]) return zero;
      const depth = mul(sigma[c], [Math.max(0, mul(I(fraction), travel)[0]), Math.min(far, travel[1])]);
      const air = [beerEnclosure(Math.max(0, depth[1]))[0], beerEnclosure(Math.max(0, depth[0]))[1]];
      const q = mul(mul(I(light[c]), I(tint[c])), air);
      return [uncertain ? 0 : Math.max(0, q[0]), q[1]];
    });
    return [overlap, sub(one, overlap)].map((f) => {
      const mix = add(p, mul(f, sub(s, p)));
      const T = [Math.max(0, Math.min(s[0], p[0]), mix[0]), Math.min(1, Math.max(s[1], p[1]), mix[1])];
      return base.map((x) => (x === zero ? zero : mul(x, T)));
    });
  }
  const read = rotationWindows(authored, ball.material, [gate.chart, emitter.chart], screens, true, supply, planes);
  if (read) return { lampId, screens: screens.length, centred: !!bands, read, pupil };
}

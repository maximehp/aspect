// Exterior light whose first room material after the transmitting pane is
// one planar mirror. Its first air collision and every later air/mirror
// return are disjoint from exterior light which scattered before that mirror.
import { interval as I, add, mul, div, sqrt, pi, angle, beerEnclosure } from '../elementary-interval.js';
import { sheetChart } from '../sheet-geometry.js';
import { crossQ, absQ, addQ, subQ } from '../authored-scalar.js';
import { obstacleBoxes } from './clear-air-volume.js';
import { negativeFraction } from './halfspace-volume.js';
import { clearBoxFlight } from './convex-flight-clearance.js';
import { clearMoments, apertureMeasure } from './illuminated-air-mass.js';
import { volumeCollisionResponse } from './volume-collision-response.js';
const dims = [0, 1, 2],
  zero = () => [0, 0, 0],
  sub = (a, b) => add(a, [-b[1], -b[0]]);
const boxOf = (points) =>
  dims.map((j) => [Math.min(...points.map((p) => p[j][0])), Math.max(...points.map((p) => p[j][1]))]);
const vertices = (b) => Array.from({ length: 8 }, (_, i) => b.map((r, j) => I(r[(i >> j) & 1])));
const upper = (a, b) => (a && b ? mul(I(a), I(b))[1] : 0);
const sum = (a, b) => (a && b ? add(I(a), I(b))[1] : a || b);
const gap2 = (a, b) =>
  dims.reduce((s, j) => {
    const g = I(Math.max(0, sub(a[j], b[j])[0], sub(b[j], a[j])[0]));
    return add(s, mul(g, g));
  }, I(0))[0];
const angleCap = (area, d2) => (d2 > 0 ? Math.min(mul(I(2), pi)[1], div(area, I(d2))[1]) : mul(I(2), pi)[1]);
function sheetBounds(c, inner) {
  return dims.map((j) => {
    const width = addQ(absQ(c.axisU[j]), absQ(c.axisV[j]));
    return [I(subQ(c.center[j], width))[inner ? 1 : 0], I(addQ(c.center[j], width))[inner ? 0 : 1]];
  });
}

export function mirrorExternalDrive({
  obstacles,
  room,
  emitter,
  aperture,
  index,
  k,
  polarity,
  gateCoord,
  mirror,
  power,
  spectrum,
  bodyVolume,
  medium,
  sigma,
  sourceRange,
  sourceArea,
  gateRange,
  gateArea,
  gateInAir,
}) {
  if (mirror.dark || !power.some((v, i) => v && mirror.reflectance[i]))
    return {
      geometricZero: mirror.dark,
      peak: zero(),
      firstReflectedPower: zero(),
      equivalentVolume: zero(),
      later: zero(),
      hull: () => [zero(), zero()],
      matteUpper: zero,
    };
  const mb = mirror.bounds,
    gateBox = boxOf(gateRange),
    sourceBox = boxOf(sourceRange);
  const omega = Math.min(angleCap(gateArea, gap2(gateBox, mb)), angleCap(sourceArea, gap2(sourceBox, mb)));
  const albedo = dims.map((i) =>
    medium.scattering[i] ? Math.min(1, div(I(medium.scattering[i]), sigma[i])[1]) : 0,
  );
  const reflected = spectrum.map((v, i) => upper(v, mirror.reflectance[i]));
  const peak = reflected.map((v) => (v && omega ? div(mul(I(v), I(omega)), mul(I(4), pi))[1] : 0));
  // The mirror's outgoing flux is bounded by its area times the admitted
  // incident solid angle and radiance. Each chord deposits at most free[i].
  const equivalent = peak.map((p, i) =>
    p
      ? Math.min(
          bodyVolume,
          div(
            mul(I(mirror.area), mul(I(omega), mul(I(reflected[i]), I(mirror.free[i])))),
            mul(mul(mul(I(4), pi), sigma[i]), I(p)),
          )[1],
        )
      : 0,
  );
  const kernel = volumeCollisionResponse(medium.scattering, medium.absorption, bodyVolume, equivalent);
  if (!kernel) return;
  const before = kernel.gains(0);
  const repeated = peak.map((p, i) => {
    if (!p) return 0;
    const loss = sub(I(1), mul(I(mirror.reflectance[i]), I(mirror.returnGain[i])));
    if (loss[0] <= 0) return Infinity;
    const source = upper(p, before[i].all);
    return div(mul(I(mirror.reflectance[i]), mul(I(mirror.free[i]), I(sum(p, source)))), loss)[1];
  });
  const later = peak.map((p, i) =>
    sum(
      upper(p, before[i].all),
      upper(upper(repeated[i], upper(0.5, albedo[i])), sum(1, mirror.post[i].all)),
    ),
  );
  const transverse = dims.filter((j) => j !== k),
    gate = room.rectangles[aperture],
    lamp = room.rectangles[emitter],
    glass = gate.material,
    lc = sheetChart(lamp),
    gc = sheetChart(gate);
  const axial = (c) => [c.axisU, c.axisV].every((v) => !v[k].n && v.filter((q) => q.n).length === 1);
  const parallel = axial(lc) && axial(gc) && BigInt(polarity) * crossQ(lc.axisU, lc.axisV)[k].n > 0n;
  const opening = sheetBounds(gc, true),
    source = sheetBounds(lc, true);
  const depth = (v) => mul(I(polarity), sub(v, gateCoord));
  const outside = depth(I(lc.center[k])),
    outsideAir = Math.max(
      0,
      -depth([
        sub(I(medium.center[k]), I(medium.half[k]))[0],
        add(I(medium.center[k]), I(medium.half[k]))[1],
      ])[0],
    );
  const mirrorChart = sheetChart(room.rectangles[index]),
    mirrorPoints = [-1, 1].flatMap((u) =>
      [-1, 1].map((v) =>
        dims.map((j) =>
          add(
            I(mirrorChart.center[j]),
            add(mul(I(u), I(mirrorChart.axisU[j])), mul(I(v), I(mirrorChart.axisV[j]))),
          ),
        ),
      ),
    );
  const wholeGate = transverse.map((j) => gateBox[j]);
  const gateCorners = wholeGate[0].flatMap((u, i) =>
    wholeGate[1].map((v, j) => ({ u, v, weight: i === j ? 1 : -1 })),
  );
  function solidAngle(eye, corners) {
    const depthRange = depth(eye[k]),
      H = [Math.max(0, depthRange[0], -depthRange[1]), Math.max(-depthRange[0], depthRange[1])];
    if (!(H[0] > 0)) return [0, mul(I(2), pi)[1]];
    let sum = I(0);
    const sq = (r) => {
      const h = [Math.max(0, r[0], -r[1]), Math.max(-r[0], r[1])];
      return mul(h, h);
    };
    for (const { u, v, weight } of corners) {
      const a = sub(I(u), eye[transverse[0]]),
        b = sub(I(v), eye[transverse[1]]);
      const r = sqrt(add(sq(H), add(sq(a), sq(b))));
      const f = angle(div(mul(a, b), mul(H, r)));
      sum = add(sum, mul(I(weight), f));
    }
    return [Math.max(0, sum[0]), Math.min(mul(I(2), pi)[1], sum[1])];
  }
  function possibleGateAngle(d) {
    let fraction = 1;
    for (const { normal, origin, bias } of d.possible) {
      const intercept = transverse.reduce(
        (s, j, t) => add(s, mul(normal[j], sub(I(wholeGate[t][0]), origin[j]))),
        add(I(bias), mul(normal[k], sub(gateCoord, origin[k]))),
      );
      const loss = negativeFraction(
        intercept,
        transverse.map((j, t) => mul(normal[j], sub(I(wholeGate[t][1]), I(wholeGate[t][0])))),
      );
      if (loss[0] === 1) return 0;
      fraction = Math.min(fraction, sub(I(1), I(loss[0]))[1]);
    }
    const area = wholeGate.reduce((s, r) => mul(s, sub(I(r[1]), I(r[0]))), I(fraction));
    return angleCap(area, gap2(d.imageBox, gateBox));
  }
  function lower(point, d) {
    if (!parallel || !d || outside[1] >= 0) return zero();
    obstacles ??= obstacleBoxes(room, emitter, aperture);
    if (!obstacles || !clearBoxFlight(mb, point, obstacles, index, mirrorPoints, undefined, d.terminal))
      return zero();
    const eye = d.imageBox,
      H = depth(eye[k]);
    // The target leg must remain inside the window halfspace. Thus neither
    // the pane nor the exterior emitter can intervene on that leg.
    if (H[0] <= 0 || depth(point[k])[0] <= 0 || depth(mb[k])[0] <= 0) return zero();
    const s = div(H, sub(H, outside));
    const cut = transverse.map((j) => [
      Math.max(opening[j][0], add(eye[j], mul(s, sub(I(source[j][0]), eye[j])))[1]),
      Math.min(opening[j][1], add(eye[j], mul(s, sub(I(source[j][1]), eye[j])))[0]),
    ]);
    if (cut.some((r) => !(r[1] > r[0]))) return zero();
    const masks = [];
    for (const box of obstacles) {
      if (box.receiver === index) continue;
      let level = depth(box[k]);
      if (level[1] < outside[0] || level[0] >= H[1]) continue;
      let pts = box.vertices ?? vertices(box);
      const front = d.planes[0];
      if (
        pts.every(
          (p) => p.reduce((v, x, j) => add(v, mul(front.normal[j], sub(x, front.origin[j]))), I(0))[1] < 0,
        )
      )
        continue;
      if (level[1] > 0 && clearBoxFlight(gateBox, mb, [box], undefined, gateRange, mirrorPoints)) {
        if (level[0] >= 0) continue;
        // The interior leg clears this material. Only its exterior cap
        // can obstruct the emitter, even for a wall ending on the pane.
        level = [level[0], 0];
        const cap = box.slice();
        cap[k] = add(gateCoord, mul(I(polarity), level));
        pts = vertices(cap);
      }
      if (level[1] >= H[0]) return zero();
      const projected = pts.map((p) => {
        const t = div(H, sub(H, depth(p[k])));
        return transverse.map((j) => add(eye[j], mul(t, sub(p[j], eye[j]))));
      });
      const rect = cut.map((r, j) => [
        Math.max(r[0], Math.min(...projected.map((p) => p[j][0]))),
        Math.min(r[1], Math.max(...projected.map((p) => p[j][1]))),
      ]);
      if (rect.every((r) => r[1] > r[0])) masks.push(rect);
    }
    const m = clearMoments(cut, masks),
      constraints = d.planes.map(({ normal, origin: centre, bias }) => ({
        normal,
        centre,
        base: add(I(bias), mul(normal[k], sub(gateCoord, centre[k]))),
        depthCoefficient: I(0),
      }));
    const allowed = apertureMeasure(m.corners, cut, transverse, constraints, m.area);
    if (!(allowed > 0)) return zero();
    const distance = sqrt(
      transverse.reduce(
        (s, j, t) => {
          const u = sub(eye[j], cut[t]),
            far = I(Math.max(-u[0], u[1]));
          return add(s, mul(far, far));
        },
        mul(H, H),
      ),
    )[1];
    const cosine = I(Math.min(1, div(I(H[0]), I(distance))[0]));
    if (!(cosine[0] > 0)) return zero();
    const missed = div(sub(m.area, I(allowed)), mul(I(H[0]), I(H[0])));
    const projected = sub(solidAngle(eye, m.corners), missed)[0];
    const admitted = I(Math.max(projected, div(mul(I(allowed), cosine), mul(I(distance), I(distance)))[0]));
    const n = I(glass.ior),
      cs = mul(cosine, cosine),
      ct = sqrt(add(sub(mul(n, n), I(1)), cs));
    const plate = div(mul(I(2), mul(cosine, ct)), add(cs, mul(ct, ct)))[0];
    const travel = add(I(distance), div(I(outsideAir), cosine))[1];
    return power.map((v, i) => {
      if (!v || !medium.scattering[i] || !mirror.reflectance[i]) return 0;
      let value = div(mul(admitted, I(v)), mul(I(4), pi));
      for (const factor of [
        I(mirror.reflectance[i]),
        I(glass.transmittance[i]),
        I(plate),
        div(I(medium.scattering[i]), sigma[i]),
        beerEnclosure(mul(sigma[i], I(travel))[1]),
      ])
        value = mul(value, factor);
      return Math.max(0, value[0]);
    });
  }
  return {
    geometricZero: mirror.dark,
    firstReflectedPower: power.map((p, i) =>
      upper(upper(mirror.area, omega), upper(p, upper(glass.transmittance[i], mirror.reflectance[i]))),
    ),
    peak: peak.slice(),
    equivalentVolume: equivalent.slice(),
    later: later.slice(),
    // The last flight can start outside the scattering volume. Move the
    // occupied radial length inward only in its volume majorant. Keep the
    // clear beam separate from isotropic scattering and later mirror visits.
    matteUpper(projection, height, diagonal, mirrorAccess) {
      const air = kernel.matteGain(0, height, height, diagonal, false);
      const aperture = Math.min(
        upper(4, projection.fraction),
        div(mul(I(omega), I(projection.cosine[1])), pi)[1],
      );
      return power.map((p, i) => {
        const beam = upper(upper(p, glass.transmittance[i]), mirror.reflectance[i]);
        return sum(upper(beam, aperture), sum(upper(peak[i], air[i]), upper(repeated[i], mirrorAccess[i])));
      });
    },
    hull(points, terminal, firstOnly = false, projection) {
      const point = boxOf(points.map((p) => p.map(I)));
      if (!peak.some(Boolean)) return [zero(), zero()];
      const d = mirror.domain(point, points, terminal);
      const angle = d
        ? Math.min(
            omega,
            solidAngle(d.imageBox, gateCorners)[1],
            possibleGateAngle(d),
            angleCap(gateArea, gap2(d.imageBox, gateBox)),
            angleCap(sourceArea, gap2(d.imageBox, sourceBox)),
            angleCap(I(mirror.area), gap2(point, mb)),
          )
        : omega;
      const firstLength = sqrt(I(Math.max(0, gap2(point, mb))))[0];
      const through = gateInAir
        ? Math.max(
            d ? sqrt(I(Math.max(0, gap2(d.imageBox, gateBox))))[0] : 0,
            add(I(firstLength), sqrt(I(Math.max(0, gap2(mb, gateBox)))))[0],
          )
        : firstLength;
      const projected = projection
        ? Math.min(upper(angle, projection.cosine[1]), mul(mul(I(4), pi), I(projection.fraction))[1])
        : angle;
      const high = peak.map((p, i) => {
        const first =
          reflected[i] && projected ? div(mul(I(reflected[i]), I(projected)), mul(I(4), pi))[1] : 0;
        const beer = beerEnclosure(Math.max(0, mul(I(through), sigma[i])[0]))[1];
        return sum(upper(Math.min(p, first), beer), firstOnly ? 0 : later[i]);
      });
      return [lower(point, d), high];
    },
  };
}

// Geometry and source binding for the complete ballistic entrance and all
// first collisions. Full volume and material feedback consume this same
// preparation. No view, emission samples or scattering solve enters here.
import { exact, addQ, subQ, mulQ, divQ, absQ, crossQ, dotQ } from '../authored-scalar.js';
import { sheetChart } from '../sheet-geometry.js';
import { exactBoxGeometry } from '../rounded-box.js';
import { interval, add, mul, div, sqrt, beerEnclosure } from '../elementary-interval.js';
import { transverseShutters } from './transverse-shutter-measure.js';
import { windowBeamGeometry } from './window-entry-power.js';
import { gatePlaneCollection, flightGeometryKey } from './gate-plane-collection.js';
const q = exact,
  zero = q(0),
  axes = [0, 1, 2],
  cmp = (a, b) => Math.sign(Number(a.n * b.d - b.n * a.d));
const max = (xs) => xs.reduce((a, b) => (cmp(a, b) > 0 ? a : b));
const rgb = (v) => v?.length === 3 && v.every((x) => Number.isFinite(x) && x >= 0);
// An observable stores responses per unit source radiance. Use the same
// outward rounding for direct reads and for downstream energy accounting.
export function bindFlightPower(observation, power) {
  if (!observation) return;
  return {
    ...observation,
    power: observation.unit.map((row, edge) =>
      row.map((x, c) => (x && power[c] ? Math.max(0, mul(interval(x), interval(power[c]))[edge]) : 0)),
    ),
  };
}
function corners({ center, axisU, axisV }) {
  return [-1, 1].flatMap((u) =>
    [-1, 1].map((v) => center.map((c, k) => addQ(c, addQ(mulQ(q(u), axisU[k]), mulQ(q(v), axisV[k]))))),
  );
}

function nativeCore(b, k, transverse) {
  const { center, axes: frame, halfSize, radius } = exactBoxGeometry(b);
  // One local axis spans the opening, the other two lie in the tilt
  // plane. Invert the local coordinates exactly to put a physical face
  // strictly within the authored rounded core, even with binary64 axes.
  const z = transverse.find(
    (j) =>
      frame.filter((a) => a[j].n).length === 1 &&
      frame.some((a) => a[j].n && axes.every((i) => i === j || !a[i].n)),
  );
  if (z === undefined) return;
  const y = transverse.find((j) => j !== z),
    iz = frame.findIndex((a) => a[z].n);
  const [u, v] = axes.filter((i) => i !== iz),
    A = frame[u],
    B = frame[v];
  const det = subQ(mulQ(A[k], B[y]), mulQ(A[y], B[k]));
  if (!det.n) return;
  const hw = halfSize.map((h) => subQ(h, radius));
  if (hw.some((h) => h.n <= 0n)) return;
  const dz = divQ(hw[iz], absQ(frame[iz][z]));
  const core = [-1, 1].flatMap((s) =>
    [-1, 1].map((t) => {
      const a = mulQ(q(s), hw[u]),
        b = mulQ(q(t), hw[v]),
        p = [...center];
      p[k] = addQ(p[k], divQ(subQ(mulQ(a, B[y]), mulQ(b, A[y])), det));
      p[y] = addQ(p[y], divQ(subQ(mulQ(b, A[k]), mulQ(a, B[k])), det));
      return p;
    }),
  );
  return {
    y,
    z,
    core,
    loZ: subQ(center[z], dz),
    hiZ: addQ(center[z], dz),
    native: { chart: frame, halfSize, radius, center, u, v, iz, det },
  };
}
export function prepareWindowFlight(room, emitter, aperture, cache) {
  const source = room.rectangles[emitter],
    pane = room.rectangles[aperture];
  if (
    !source ||
    !pane ||
    pane.material?.kind !== 'thinGlass' ||
    !Number.isFinite(pane.material.ior) ||
    pane.material.ior < 1 ||
    !rgb(pane.material.transmittance) ||
    pane.material.transmittance.some((x) => x > 1) ||
    source.emission?.length !== 1 ||
    !rgb(source.emission[0].rgb) ||
    source.emission[0].powers?.some((v) => v !== 0) ||
    room.media?.length !== 1
  )
    return;
  const medium = room.media[0];
  if (
    medium.center?.length !== 3 ||
    !medium.center.every(Number.isFinite) ||
    !rgb(medium.scattering) ||
    !rgb(medium.absorption) ||
    !rgb(medium.half) ||
    medium.half.includes(0) ||
    (medium.phase ?? 'isotropic') !== 'isotropic' ||
    (medium.anisotropy ?? 0) !== 0
  )
    return;
  const gateChart = sheetChart(pane),
    gateVector = crossQ(gateChart.axisU, gateChart.axisV);
  if (!gateVector.some((v) => v.n)) return;
  const chart = sheetChart(source),
    Q = corners(chart),
    gate = corners(gateChart);
  if (!crossQ(chart.axisU, chart.axisV).some((v) => v.n)) return;
  const k = axes.find((i) => gate.every((p) => !cmp(p[i], gate[0][i])));
  if (k === undefined) return;
  const g = gate[0][k],
    sign = q(cmp(g, Q[0][k])),
    transverse = axes.filter((i) => i !== k);
  if (!sign.n || Q.some((p) => cmp(g, p[k]) !== Number(sign.n))) return;
  const depth = (p) => mulQ(sign, subQ(p[k], g));
  const box = axes.map((i) => [
    subQ(q(medium.center[i]), q(medium.half[i])),
    addQ(q(medium.center[i]), q(medium.half[i])),
  ]);
  const end = max([zero, ...box[k].map((x) => mulQ(sign, subQ(x, g)))]);
  const cores = [];
  for (const [owner, b] of (room.roundedBoxes ?? []).entries()) {
    if (!['diffuse', 'mirror', 'glossy'].includes(b.material?.kind ?? 'diffuse')) continue;
    let row;
    if (cache) {
      const key = flightGeometryKey([k, b.center, b.halfSize, b.axes, b.radius, b.definition]);
      if (cache.current.has(key)) row = cache.current.get(key);
      else {
        if (cache.previous?.has(key)) {
          row = cache.previous.get(key);
          cache.reused++;
        } else {
          row = nativeCore(b, k, transverse);
          cache.built++;
        }
        cache.current.set(key, row);
      }
    } else row = nativeCore(b, k, transverse);
    if (row && !row.core.some((e) => depth(e).n > 0n || Q.some((s) => cmp(depth(e), depth(s)) <= 0)))
      cores.push({ ...row, owner });
  }
  const gateArea = mul(interval(4), sqrt(interval(dotQ(gateVector, gateVector))));
  const gateX = interval(g),
    sourceX = Q.map((p) => interval(p[k]));
  const depthRange =
    sign.n > 0n
      ? [Math.max(...sourceX.map((s) => s[1])), gateX[0]]
      : [gateX[1], Math.min(...sourceX.map((s) => s[0]))];
  const shutterMeasure = transverseShutters(cores, g, depthRange, k, transverse);
  const sigma = medium.scattering.map((s, i) => add(interval(s), interval(medium.absorption[i])));
  const entry = windowBeamGeometry(
    gate,
    Q,
    chart,
    k,
    gateArea,
    pane.material.ior,
    pane.material.transmittance,
    shutterMeasure,
  );
  const bodyDiagonal = mul(interval(2), sqrt(interval(dotQ(medium.half.map(q), medium.half.map(q)))));
  const residence = entry.residence(box, bodyDiagonal[1]);
  let planes;
  function planesFor(power, closedRoom) {
    if (!entry.planeBeam) return;
    planes ??= gatePlaneCollection(room, emitter, aperture, entry.planeBeam, sigma, cache);
    if (!planes) return;
    const bind = (observation) => bindFlightPower(observation, power);
    const terminal = closedRoom && planes.inClosedRoom(closedRoom);
    return {
      terminal: terminal && ((score) => bind(terminal(score))),
      collectDiffuse: (detector, owner) => bind(planes.collectDiffuse(terminal, detector, owner)),
      compareDiffuseCollection:
        terminal && ((detector, owner) => bind(planes.collectDiffuse(terminal, detector, owner, true))),
      diffuseExit:
        terminal &&
        ((axis, cutoff) => {
          const score = planes.diffuseExit(axis, cutoff);
          return score && bind(terminal(score));
        }),
      airSource: (point) => bind(planes.airSource(point)),
      radiance: (owner, point, direction) => bind(planes.radiance(owner, point, direction)),
      onSheet: (id) => bind(planes.onSheet(id)),
      across: (b) => bind(planes.across(b)),
      obstacles: planes.obstacles,
    };
  }
  function bind(power) {
    if (!rgb(power)) return;
    const entryPower = entry.power.map((v, c) =>
      v && power[c] ? mul(interval(v), interval(power[c]))[1] : 0,
    );
    const firstAir = entryPower.map((E, c) => {
      if (!E || !medium.scattering[c]) return 0;
      let length = bodyDiagonal[1];
      if (residence && entry.power[c])
        length = Math.min(length, div(interval(residence.moment[c]), interval(entry.power[c]))[1]);
      const loss = add(interval(1), interval(-beerEnclosure(mul(sigma[c], interval(length))[1])[0]));
      return mul(interval(E), mul(div(interval(medium.scattering[c]), sigma[c]), loss))[1];
    });
    return {
      entryPowerUpper: entryPower,
      firstAirUpper: firstAir,
      firstFlightResidence: residence,
      shutterMeasure,
      transverseOpening: entry.transverseOpening,
      sourceShutter: entry.sourceShutter,
      firstFlightPlanes: planesFor(power.slice()),
      withPower: bind,
    };
  }
  return {
    source,
    pane,
    medium,
    chart,
    Q,
    gate,
    k,
    g,
    sign,
    transverse,
    depth,
    box,
    end,
    cores,
    gateArea,
    shutterMeasure,
    entry,
    bodyDiagonal,
    sigma,
    residence,
    planesFor,
    bind,
  };
}

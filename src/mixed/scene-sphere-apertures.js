// Geometry-only operand shared by the player and its continuation fields.
// A material's radiance and the air along the path remain separate inputs.
import { prepareSphereDonorSupport } from './sphere-donor-support.js';
import { authoredRelayGeometry } from './sphere-relay-aperture.js';
import { sheetChart } from '../sheet-geometry.js';
import { exact, addQ, subQ, roundedNumber } from '../authored-scalar.js';
import { interval } from '../elementary-interval.js';
import { exactBoxGeometry } from '../rounded-box.js';

const bindings = new WeakMap(),
  donorCaches = new WeakMap();
export function bindSceneSphereApertures(room, field) {
  bindings.set(room, field);
}
function bounds(q) {
  const n = roundedNumber(q);
  return subQ(exact(n), q).n ? interval(q) : [n, n];
}

// A donor uses *outer* dimensions. An opaque occluder uses an inscribed
// rectangle, including when a saved absolute edge is between two doubles.
function sheetAperture(sheet) {
  const axes = [sheet.axisU, sheet.axisV];
  const dims = axes.map((a) => a.findIndex((x) => x !== 0));
  if (dims[0] === dims[1] || dims.some((k, i) => k < 0 || axes[i].some((x, j) => j !== k && x !== 0))) return;
  const chart = sheetChart(sheet),
    axis = [0, 1, 2].find((k) => !dims.includes(k));
  const domain = sheet.center.map((x) => [x, x]),
    inside = domain.map((p) => p.slice());
  for (const [i, k] of dims.entries()) {
    const a = [chart.axisU, chart.axisV][i][k],
      c = chart.center[k];
    const [l, h] = [bounds(subQ(c, a)), bounds(addQ(c, a))].sort((p, q) => p[0] - q[0]);
    domain[k] = [l[0], h[1]];
    inside[k] = [l[1], h[0]];
  }
  const corners = [
    [0, 0],
    [1, 0],
    [1, 1],
    [0, 1],
  ];
  const vertices = corners.map((signs) => inside.map((p, k) => p[signs[dims.indexOf(k)] ?? 0]));
  const blocker = inside.every(([l, h]) => l <= h) ? { vertices, m: { kind: 'diffuse' } } : undefined;
  return { axis, domain, blocker };
}

export function sceneSphereApertures(room, previous) {
  if (!room) return;
  if (bindings.has(room)) return bindings.get(room);
  const cache = donorCaches.get(previous) ?? new Map();
  let sheets;
  const work = { geometryBuilds: 0, donorBuilds: 0, donorReuses: 0, dependencyGateTests: 0 };
  function donor(ballId, surface, domain) {
    const def = room.roundedBoxes[ballId - room.rectangles.length];
    if (
      def?.material?.kind !== 'dielectric' ||
      def.material.scattering?.some(Boolean) ||
      !(def.radius > 0) ||
      !def.halfSize.every((x) => x === def.radius)
    )
      return;
    const sphere = exactBoxGeometry(def);
    if (
      subQ(sphere.radius, exact(def.radius)).n ||
      sphere.center.some((q, k) => subQ(q, exact(def.center[k])).n) ||
      sphere.halfSize.some((q) => subQ(q, sphere.radius).n)
    )
      return;
    if (!sheets) {
      sheets = room.rectangles.map((s) =>
        (s.material?.kind ?? 'diffuse') === 'diffuse' ? sheetAperture(s) : undefined,
      );
      work.geometryBuilds++;
    }
    const receiver = sheets[surface];
    if (!receiver) return;
    const { axis, domain: bounds } = receiver,
      box = domain ?? bounds;
    if (
      box.length !== 3 ||
      !box.every(
        ([lo, hi], k) =>
          Number.isFinite(lo) && Number.isFinite(hi) && bounds[k][0] <= lo && lo <= hi && hi <= bounds[k][1],
      )
    )
      return;
    // Only an opaque rectangle separating the donor and the sphere's centre
    // can enter this proof. Omitting another obstruction enlarges support.
    const blockers = [];
    for (const s of sheets) {
      work.dependencyGateTests++;
      if (
        s?.blocker &&
        s.axis === axis &&
        Math.min(bounds[axis][0], def.center[axis]) < s.domain[axis][0] &&
        s.domain[axis][0] < Math.max(bounds[axis][0], def.center[axis])
      )
        blockers.push(s.blocker);
    }
    const key = ballId + '/' + surface + '/' + (domain ? 'portion' : 'whole');
    const operands = JSON.stringify([def.center, def.radius, axis, box, blockers.map((s) => s.vertices)]);
    const last = cache.get(key);
    if (last?.operands === operands) {
      work.donorReuses++;
      return last.field;
    }
    const field = prepareSphereDonorSupport({ center: def.center, radius: def.radius }, box, axis, blockers);
    cache.set(key, { operands, field });
    work.donorBuilds++;
    return field;
  }
  let relays;
  const field = {
    donor,
    work,
    relayTest(ball, gate, reflected) {
      relays ??= authoredRelayGeometry(room, (work.relay ??= { edgePlanes: 0, boxPlaneTests: 0 }));
      return relays(ball, gate, reflected);
    },
  };
  donorCaches.set(field, cache);
  bindSceneSphereApertures(room, field);
  return field;
}

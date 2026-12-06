import { sealedMatteRegions } from './sealed-matte-region.js';
// First diffuse reflection of a finite external emitter through one axial
// pane. All transport domains are defined by authored material and aperture
// boundaries. The ray slope measures contain no registered directions.
import { projectedShutterSupport, stripMassUpper } from './perpendicular-diffuse-aperture.js';
import {
  angularOpeningMoments,
  apertureBoundaryWeight,
  weightedAngularOpening,
} from './weighted-aperture-moments.js';
import { finiteEmitterCoverage } from './finite-emitter-coverage.js';
import { preparedWindowMoments } from './prepared-window-moments.js';
import { exactBoxGeometry } from '../rounded-box.js';
import { sheetChart } from '../sheet-geometry.js';
import { exact, addQ, subQ, mulQ, absQ, crossQ, dotQ, roundedNumber } from '../authored-scalar.js';
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
import { obstacleBoxes } from './clear-air-volume.js';
import { clearBoxFlight } from './convex-flight-clearance.js';
import { shutterAngularShadow } from './shutter-angular-shadow.js';
import { shutterProjection } from './cumulative-projection.js';
import { movingApertureWidth } from './moving-aperture-width.js';
import { projectedAperturePrimitive, orientedProjectedAperture } from './projected-aperture-primitive.js';
const dims = [0, 1, 2],
  sub = (a, b) => add(a, [-b[1], -b[0]]),
  neg = (a) => [-a[1], -a[0]];
const empty = (r) => !r || r.some((s) => s[1] <= s[0]);
const intersect = (a, b) => a.map((r, t) => [Math.max(r[0], b[t][0]), Math.min(r[1], b[t][1])]);
const square = (a) => {
  const r = [Math.max(0, a[0], -a[1]), Math.max(-a[0], a[1])];
  return mul(r, r);
};
const zero = () => [0, 0, 0],
  dark = () => [zero(), zero()];
const rgb = (v) => v?.length === 3 && v.every((x) => Number.isFinite(x) && x >= 0);
const cmp = (a, b) => Math.sign(Number(subQ(a, b).n));
const sum = (a, b, k) => (a && b ? Math.max(0, add(I(a), I(b))[k]) : a || b);
function sheet(c) {
  const n = crossQ(c.axisU, c.axisV);
  const normal = dims.find((j) => n[j].n && dims.every((i) => i === j || !n[i].n));
  const axial = [c.axisU, c.axisV].every((row) => row.filter((v) => v.n).length === 1);
  const extent = dims.map((j) => addQ(absQ(c.axisU[j]), absQ(c.axisV[j])));
  const qbox = dims.map((j) => [subQ(c.center[j], extent[j]), addQ(c.center[j], extent[j])]);
  const points = [
    [-1, -1],
    [1, -1],
    [1, 1],
    [-1, 1],
  ].map(([u, v]) =>
    dims.map((j) => addQ(c.center[j], addQ(mulQ(exact(u), c.axisU[j]), mulQ(exact(v), c.axisV[j])))),
  );
  return {
    normal,
    axial,
    chart: c,
    exactNormal: n,
    n: n.map(I),
    centre: c.center.map(I),
    qbox,
    points: points.map((p) => p.map(I)),
    edges: points.map((p, i) => points[(i + 1) % 4].map((q, j) => I(subQ(q, p[j])))),
    box: qbox.map(([l, h]) => [I(l)[0], I(h)[1]]),
  };
}
function slopesToBox(p, box, depth, jset) {
  if (depth[1] <= 0) return;
  return jset.map((j) => {
    const n = sub(box[j], p[j]);
    if (depth[0] > 0) return div(n, depth);
    return [
      n[0] < 0 ? -Infinity : div(I(n[0]), I(depth[1]))[0],
      n[1] > 0 ? Infinity : div(I(n[1]), I(depth[1]))[1],
    ];
  });
}
const product = (a, b) => dims.reduce((s, j) => add(s, mul(a[j], b[j])), I(0));
function sheetShadow(sh, p, k, sign, jset) {
  const depth = (z) => mul(I(sign), sub(p[k], z)),
    D = depth(sh.box[k]);
  const outer = slopesToBox(p, sh.box, D, jset);
  if (!outer || D[0] <= 0) return { outer };
  const slopes = sh.points.map((v) => jset.map((j) => div(sub(v[j], p[j]), depth(v[k]))));
  const edges = jset.map((_, t) => [
    Math.min(...slopes.map((s) => s[t][0])),
    Math.max(...slopes.map((s) => s[t][1])),
  ]);
  if (sh.normal === k && sh.axial)
    return {
      outer: edges,
      inner: jset.map((_, t) => [
        Math.min(...slopes.map((s) => s[t][1])),
        Math.max(...slopes.map((s) => s[t][0])),
      ]),
    };
  // A common inscribed cone of an oblique emitting or interrupting sheet.
  // Its four edge predicates are affine in receiver and ray coordinates.
  const centre = jset.map((j) => {
    const h = div(sub(sh.centre[j], p[j]), depth(sh.centre[k]));
    return (h[0] + h[1]) / 2;
  });
  const r = dims.map((j) => I(j === k ? -sign : centre[jset.indexOf(j)]));
  const half = edges.map(([l, h]) => (h - l) / 2);
  const facing = product(
    sh.n,
    sh.centre.map((v, j) => sub(v, p[j])),
  );
  if (facing[0] <= 0 && facing[1] >= 0) return { outer: edges };
  let scale = 1;
  for (const [i, v] of sh.points.entries()) {
    const d = v.map((x, j) => sub(x, p[j])),
      e = sh.edges[i];
    const normal = dims.map((j) => {
      const a = (j + 1) % 3,
        b = (j + 2) % 3;
      const q = sub(mul(d[a], e[b]), mul(d[b], e[a]));
      return facing[0] > 0 ? q : neg(q);
    });
    const clearance = product(normal, r)[0];
    if (clearance <= 0) return { outer: edges };
    const variation = jset.reduce(
      (s, j, t) => add(s, mul(I(Math.max(-normal[j][0], normal[j][1])), I(half[t]))),
      I(0),
    )[1];
    if (variation > 0) scale = Math.min(scale, div(I(clearance), I(variation))[0]);
  }
  return {
    outer: edges,
    inner: centre.map((x, t) => [
      sub(I(x), mul(I(half[t]), I(scale)))[1],
      add(I(x), mul(I(half[t]), I(scale)))[0],
    ]),
  };
}
// Transport the four supporting slope limits to a new chart position. For
// a physical point at depth d and old slope m, the new slope is
// m - (dx + m*dh)/(d+dh). Positive perspective preserves convexity.
// Each old inner corner has a material witness. Their new projections
// reach the four outer quadrants of the eroded rectangle, hence their
// convex hull contains it (apply the support inequality in each quadrant).
function carryShadow(base, origin, k, sign, jset) {
  if (!base?.outer || !base.distance || base.distance[0] <= 0) return;
  const depth = base.distance;
  return (p) => {
    const dh = mul(I(sign), sub(p[k], origin[k])),
      D = add(depth, dh);
    if (D[0] <= 0) return;
    const across = jset.map((a) => sub(p[a], origin[a]));
    function carry(rect, inside) {
      if (empty(rect)) return;
      return rect.map((r, t) =>
        r.map((m, h) => {
          const slope = sub(I(m), div(add(across[t], mul(I(m), dh)), D));
          return slope[inside ? 1 - h : h];
        }),
      );
    }
    return { outer: carry(base.outer, false), inner: carry(base.inner, true), distance: D };
  };
}
// Equal rounded sections share one body-coordinate law even when the
// source, receiver, or every blade changes position in the next frame.
export function translatedShutter(shape, k, sign, shared) {
  if (shape.material?.kind === 'dielectric' && shape.halfSize.every((h) => h === shape.radius)) return;
  const { center, axes, halfSize, radius } = exactBoxGeometry(shape);
  const key = [k, sign, ...[...axes.flat(), ...halfSize, radius].map((v) => v.n + '/' + v.d)].join(',');
  const classes = (shared.profileClasses ??= new Map());
  if (!classes.has(key)) {
    let law;
    if (shared.previousClasses?.has(key)) {
      law = shared.previousClasses.get(key);
      if (shared.work) shared.work.reused++;
    } else {
      const canonical = {
        ...shape,
        center: [0, 0, 0],
        definition: { ...shape.definition, center: undefined },
      };
      const profile = shutterAngularShadow(canonical, k, sign);
      if (profile) {
        const origin = dims.map((a) => I(a === k ? sign * profile.referenceDepth : 0));
        const base = profile.project(origin),
          move = carryShadow(base, origin, k, sign, [profile.j, profile.t]);
        const contact = profile.contacts(base);
        if (move)
          law = {
            j: profile.j,
            coreRows: profile.coreRows,
            outerCorners: profile.outerCorners,
            pencilSection: profile.pencilSection,
            project(p) {
              const s = move(p);
              return contact ? contact(p, s) : s;
            },
          };
      }
      if (shared.work) shared.work.built++;
    }
    classes.set(key, law);
  }
  const law = classes.get(key);
  if (!law) return;
  const c = center.map(I);
  if (shared.work) shared.work.placements++;
  return {
    j: law.j,
    pencilSection(range, faceSign, inverseSlope = true) {
      const section = law.pencilSection(range, faceSign, inverseSlope);
      if (!section) return;
      const move = (p) => p.map((v, i) => add(v, c[i]));
      const t = dims.find((a) => a !== k && a !== law.j);
      return {
        ...section,
        inner: section.inner.map(move),
        outer: section.outer.map(move),
        axial: section.axial.map((v) => add(v, c[t])),
      };
    },
    outerPoints: () => law.outerCorners.map((p) => p.map((v, i) => add(v, c[i]))),
    coreRows: () => law.coreRows.map((row) => row.map((p) => p.map((v, i) => add(v, c[i])))),
    centre: c[law.j][0],
    project: (p) => law.project(p.map((x, i) => sub(x, c[i]))),
  };
}
// Positive integral over the openings between physical shadow intervals.
// Prefix/suffix extrema certify each gap even when obstacles exchange order.
// The upper opens uncertain ends of each finite shadow explicitly.
function gaps(window, masks, lower, integral) {
  const active = masks
    .filter((r) => !empty(r))
    .map((r) => intersect(window, r))
    .filter((r) => !empty(r));
  const [u, v] = window;
  const k = lower ? 0 : 1;
  let value = zero();
  const take = (a, b, c, d) => {
    if (b <= a || d <= c) return;
    const weight = integral(
      [
        [a, b],
        [c, d],
      ],
      k,
    );
    value = value.map((x, i) => sum(x, weight[i], k));
  };
  let cursor = u[0];
  const suffix = [u[1]];
  if (lower)
    for (let i = active.length - 1; i >= 0; i--) suffix.push(Math.min(suffix.at(-1), active[i][0][0]));
  for (const [i, [r, z]] of active.entries()) {
    if (lower) {
      const right = suffix[active.length - 1 - i];
      take(cursor, Math.min(r[0], right), ...v);
      const l = Math.max(cursor, r[0]),
        h = Math.min(right, r[1]);
      take(l, h, v[0], z[0]);
      take(l, h, z[1], v[1]);
    } else {
      take(cursor, r[0], ...v);
      const l = Math.max(cursor, r[0]);
      take(l, r[1], v[0], z[0]);
      take(l, r[1], z[1], v[1]);
    }
    cursor = Math.max(cursor, r[1]);
  }
  take(cursor, u[1], ...v);
  return value;
}
const domains = new WeakMap();
export const matteDomain = (field) => domains.get(field);

// Closed-room discovery supplies all admitting emitter/pane pairs. Direct
// transmission and volume collisions before the next material are disjoint
// source terms. Keep normalized fields for independent spectral edits.
export function externalMatteSupply(room, receiver, box, side, air, shared) {
  const collisions = air?.collectMatte(receiver, box, side);
  if (!collisions || !air.entries.length) return;
  const emitters = [...new Set(air.entries.map((e) => e.emitter))];
  const fields = [];
  const mirrors = new Map();
  for (const emitter of emitters) {
    const pairs = air.entries.filter((e) => e.emitter === emitter);
    const direct = pairs.map((entry) =>
      directApertureMatte(room, { ...entry, receiver, side }, shared)?.bind(box),
    );
    if (!direct.every(Boolean)) return;
    const one = [1, 1, 1],
      power = room.rectangles[emitter].emission[0].rgb.slice();
    const weights = new Map(emitters.map((e) => [e, e === emitter ? one : zero()]));
    const volume = collisions.withPowers(weights);
    function combine(terms, spectrum) {
      if (!rgb(spectrum) || !terms.every(Boolean)) return;
      return [0, 1].map((e) =>
        dims.map((i) => {
          const v = terms.reduce((v, t) => sum(v, t[e][i], e), 0);
          return v && spectrum[i] ? Math.max(0, mul(I(v), I(spectrum[i]))[e]) : 0;
        }),
      );
    }
    function collect(p, wo, spectrum, method) {
      const v = volume.read(p, wo);
      if (v && d.sealed?.contains(p.map(I))) return rgb(spectrum) ? dark() : undefined;
      return v && combine([v, ...direct.map((d) => d[method](p, wo, one))], spectrum);
    }
    let unit;
    const f = {
      bounds(spectrum = power) {
        if (d.sealed?.contains(d.box)) return rgb(spectrum) ? dark() : undefined;
        unit ??= combine([volume.interval, ...direct.map((d) => d.bounds(one))], one);
        return combine([unit], spectrum);
      },
      read(p, wo, spectrum = power) {
        return collect(p, wo, spectrum, 'read');
      },
    };
    if (direct.every((d) => d.readPrepared))
      f.readPrepared = (p, wo, spectrum = power) => collect(p, wo, spectrum, 'readPrepared');
    const d = matteDomain(direct[0]);
    domains.set(f, {
      ...d,
      preparedRange(cell, spectrum = power, omitDirect) {
        if (d.sealed?.contains(cell)) return rgb(spectrum) ? dark() : undefined;
        return combine(
          [volume.interval, ...direct.map((f) => matteDomain(f).preparedRange(cell, one, omitDirect))],
          spectrum,
        );
      },
      directSupport: undefined,
      gateGeometry: undefined,
      components: {
        externalAt: (target, patch, facing) => externalMatteSupply(room, target, patch, facing, air, shared),
        direct,
        volume: volume.interval,
        volumeArea: volume.areaUpper,
        entryPower: volume.entryPowerUpper,
        mirror(index) {
          if (!mirrors.has(index)) {
            const exterior = air.collectMatte(receiver, box, side, index);
            const response = exterior && air.mirrorReturns(index);
            const access = response?.matteAccess(d.box, d.axis, d.sign);
            mirrors.set(index, access && { exterior, access, response });
          }
          const m = mirrors.get(index);
          if (!m) return;
          const field = m.exterior.withPowers(weights);
          return {
            access: m.access,
            patch: box,
            incident: field.mirrorInterval,
            collectVolume: m.response.collectVolume,
            area: m.response.area,
            firstExternalPower: field.firstExternalMirrorPower,
          };
        },
      },
      jointDrive: (geometry) => [
        direct
          .map((f) => matteDomain(f).jointDrive(geometry)[0])
          .reduce((a, b) => a.map((x, i) => sum(x, b[i], 0))),
        [Infinity, Infinity, Infinity],
      ],
      terms: [...pairs.map((e) => e.emitter + ',' + e.aperture), emitter + ',volume'],
    });
    fields.push(f);
  }
  function total(op) {
    const a = fields.map(op);
    return a.every(Boolean)
      ? [0, 1].map((e) => dims.map((i) => a.reduce((v, t) => sum(v, t[e][i], e), 0)))
      : undefined;
  }
  return {
    emitters,
    fields,
    readPrepared: fields.every((f) => f.readPrepared)
      ? (p, wo) => total((f) => f.readPrepared(p, wo))
      : undefined,
    bounds: () => total((f) => f.bounds()),
    read: (p, wo) => total((f) => f.read(p, wo)),
  };
}

function sheetProjection(sh, origin, k, sign, jset) {
  // For a plane perpendicular to the projection axis all four edges
  // have the same depth, giving the exact displacement for free.
  if (sh.normal === k && sh.axial)
    return (p) => {
      const D = mul(I(sign), sub(p[k], sh.centre[k]));
      if (D[0] <= 0) return { outer: slopesToBox(p, sh.box, D, jset) };
      const a = jset.map((j) => sh.qbox[j].map((x) => div(sub(I(x), p[j]), D)));
      return { outer: a.map(([l, h]) => [l[0], h[1]]), inner: a.map(([l, h]) => [l[1], h[0]]) };
    };
  const distance = mul(I(sign), sub(origin[k], sh.box[k]));
  const move = carryShadow(
    { ...sheetShadow(sh, origin, k, sign, jset), distance },
    origin,
    k,
    sign,
    jset,
  );
  return (p) => move?.(p) ?? { outer: slopesToBox(p, sh.box, mul(I(sign), sub(p[k], sh.box[k])), jset) };
}

// A blocker can meet the interior connector or the exterior connector.
// Each predicate has only two physical endpoints. Reuse it across all
// opposite endpoints, sides, spectra and edits retaining those operands.
const connections = new WeakMap();
function connector(gate, end, direction, exterior, patch, reusable = true) {
  const test = (box, sh) => intersectsConnector(gate, end, direction, exterior, patch, box, sh);
  if (!reusable) return test;
  if (!connections.has(gate)) connections.set(gate, new WeakMap());
  const byEnd = connections.get(gate);
  if (!byEnd.has(end)) byEnd.set(end, new Map());
  const modes = byEnd.get(end),
    mode = direction * (exterior ? 2 : 1);
  if (!modes.has(mode)) modes.set(mode, new WeakMap());
  const known = modes.get(mode);
  return (box, sh, token) => {
    if (known.has(token)) return known.get(token);
    const result = test(box, sh);
    known.set(token, result);
    return result;
  };
}
function intersectsConnector(gate, end, direction, exterior, patch, box, sh) {
  const k = gate.normal,
    plane = gate.qbox[k][0];
  if (sh) {
    const [l, h] = sh.qbox[k];
    const low = cmp(l, plane),
      high = cmp(h, plane);
    if (!low && !high)
      return dims.every(
        (a) =>
          a === k || (cmp(sh.qbox[a][0], gate.qbox[a][1]) < 0 && cmp(sh.qbox[a][1], gate.qbox[a][0]) > 0),
      );
    if (direction > 0 ? high <= 0 : low >= 0) return false;
    const a = sh.normal;
    if (a !== undefined) {
      const q = sh.qbox[a][0];
      for (const side of [-1, 1]) {
        const i = side < 0 ? 1 : 0,
          x = side * cmp(end.qbox[a][i], q),
          y = side * cmp(gate.qbox[a][i], q);
        if (x >= 0 && y >= 0 && (x > 0 || y > 0)) return false;
      }
    }
  }
  // Preserve actual corners in the local frame of an oblique stop.
  return exterior
    ? !clearBoxFlight(gate.box, end.box, [box], undefined, gate.points, end.points)
    : !clearBoxFlight(patch, gate.box, [box]);
}
export function directApertureMatte(room, { emitter, aperture, receiver, side = 1 }, shared = {}) {
  const rr = room.rectangles?.[receiver],
    pane = room.rectangles?.[aperture],
    lamp = room.rectangles?.[emitter];
  const material = rr?.material ?? { kind: 'diffuse', color: rr?.color };
  if (
    !rr ||
    !pane ||
    !lamp ||
    new Set([emitter, aperture, receiver]).size !== 3 ||
    rr.emission ||
    material.kind !== 'diffuse' ||
    !rgb(material.color) ||
    material.color.some((x) => x > 1) ||
    ![1, -1].includes(side) ||
    pane.material?.kind !== 'thinGlass' ||
    !rgb(pane.material.transmittance) ||
    pane.material.transmittance.some((v) => v > 1) ||
    !Number.isFinite(pane.material.ior) ||
    pane.material.ior < 1 ||
    lamp.emission?.length !== 1 ||
    !rgb(lamp.emission[0].rgb) ||
    lamp.emission[0].powers?.some((v) => v !== 0) ||
    room.media?.length > 1
  )
    return;
  const sheets = (shared.sheets ??= new Map());
  const geometry = (shared.apertureGeometry ??= {});
  const resident = (geometry.charts ??= new Map());
  function geometryOf(index) {
    if (!sheets.has(index)) {
      const chart = sheetChart(room.rectangles[index]);
      const key = [...chart.center, ...chart.axisU, ...chart.axisV].map((q) => q.n + '/' + q.d).join(',');
      if (resident.get(index)?.key !== key) resident.set(index, { key, value: sheet(chart) });
      sheets.set(index,resident.get(index).value);
    }
    return sheets.get(index);
  }
  const R = geometryOf(receiver),
    G = geometryOf(aperture),
    E = geometryOf(emitter),
    k = G.normal;
  if (k === undefined || !G.axial) return;
  const gate = G.qbox[k][0],
    sign = cmp(gate, E.qbox[k][1]) > 0 ? 1 : cmp(E.qbox[k][0], gate) > 0 ? -1 : 0;
  if (!sign) return;
  const simple = R.normal !== undefined && R.axial;
  const viewSign = simple ? side * Math.sign(R.n[R.normal][0]) : undefined;
  const size = sqrt(R.n.reduce((s, x) => add(s, square(x)), I(0)));
  if (size[0] <= 0) return;
  const worldNormal = R.n.map((x, j) => (R.exactNormal[j].n ? div(mul(I(side), x), size) : I(0)));
  const faceCoordinates = simple
    ? undefined
    : [crossQ(R.chart.axisV, R.exactNormal), crossQ(R.exactNormal, R.chart.axisU)];
  const faceDet = dotQ(R.exactNormal, R.exactNormal);
  const obs = (shared.obstacles ??= obstacleBoxes(room));
  if (!obs) return;
  const fixed = (shared.fixedSheets ??= obs
    .filter((o) => o.receiver !== undefined)
    .map((o) => ({ box: o, sh: geometryOf(o.receiver), index: o.receiver })));
  const rest = (shared.otherObstacles ??= obs.filter((o) => o.receiver === undefined)),
    slabs = room.roundedBoxes ?? [],
    solids = room.solids ?? [];
  // The flight test reads both the exact plane and the obstacle's local frame.
  // Retain just those identities when the room supplies fresh box objects.
  if (!shared.connectorTokens) {
    const prior = (geometry.blockers ??= new Map());
    shared.connectorTokens = new WeakMap();
    obs.forEach((box, i) => {
      const sh = box.receiver === undefined ? undefined : geometryOf(box.receiver);
      const key = JSON.stringify([Array.from(box), box.local], (_, v) =>
        typeof v === 'number' && !Number.isFinite(v) ? String(v) : v,
      );
      if (prior.get(i)?.key !== key || prior.get(i).sh !== sh) prior.set(i, { key, sh });
      shared.connectorTokens.set(box, prior.get(i));
    });
  }
  const profiles = (shared.profiles ??= new Map()),
    profileKey = k + ',' + sign;
  if (!profiles.has(profileKey))
    profiles.set(
      profileKey,
      slabs.map((b) => translatedShutter(b, k, sign, shared)),
    );
  const rounded = profiles.get(profileKey);
  const j =
      rounded.find((p) => p?.j === R.normal)?.j ??
      rounded.find(Boolean)?.j ??
      (simple && R.normal !== k ? R.normal : dims.find((a) => a !== k)),
    t = dims.find((a) => a !== j && a !== k),
    jset = [j, t];
  const normal = [j, t, k].map((a) => (a === R.normal ? (a === k ? -sign : 1) * viewSign : 0));
  const tilted = [j, t, k].map((a, i) => (i === 2 && sign > 0 ? neg(worldNormal[a]) : worldNormal[a]));
  const glass = pane.material,
    medium = room.media?.[0];
  if (
    medium &&
    (!rgb(medium.scattering) ||
      !rgb(medium.absorption) ||
      !rgb(medium.half) ||
      !medium.center?.every(Number.isFinite))
  )
    return;
  const sigma = dims.map((i) => (medium ? add(I(medium.scattering[i]), I(medium.absorption[i])) : I(0)));
  const air =
    medium &&
    dims.map((a) => [
      subQ(exact(medium.center[a]), exact(medium.half[a])),
      addQ(exact(medium.center[a]), exact(medium.half[a])),
    ]);
  const gateInAir =
    air && dims.every((a) => cmp(G.qbox[a][0], air[a][0]) >= 0 && cmp(G.qbox[a][1], air[a][1]) <= 0);
  function airMargins(box) {
    return (
      air &&
      dims.map((j) =>
        [subQ(box[j][0], air[j][0]), subQ(air[j][1], box[j][1])].map((d) => (d.n ? I(d)[0] : 0)),
      )
    );
  }
  const gateMargins = airMargins(G.qbox);
  const spill = air ? Math.max(0, I(sign > 0 ? subQ(gate, air[k][0]) : subQ(air[k][1], gate))[1]) : 0;
  const eta2 = mul(I(glass.ior), I(glass.ior)),
    eta4 = mul(eta2, eta2),
    delta = sub(eta2, I(1));
  const monotonePlate = delta[1] <= mul(I(2), I(glass.ior))[0];
  const coating = dims.map((i) => div(mul(I(material.color[i]), I(glass.transmittance[i])), pi));
  function plate(metric) {
    const q = sqrt(add(I(1), mul(delta, square(metric))));
    const s = div(mul(I(2), q), add(I(1), square(q)));
    const p = div(mul(mul(I(2), eta2), q), add(eta4, square(q)));
    return mul(I(0.5), add(s, p));
  }
  const maxPlate = monotonePlate ? Math.min(1, plate(I(1))[1]) : 1;
  const throughput = dims.map(
    (i) => mul(I(material.color[i]), mul(I(glass.transmittance[i]), I(maxPlate)))[1],
  );
  const gateGeometry = {
    axis: k,
    sign,
    box: G.box,
    throughput,
    inAir: gateInAir,
    margins: gateMargins,
    sigma,
  };
  // Project the entire emitter/pane relationship onto the physical donor.
  // At either fixed endpoint the intersection is linear-fractional in the
  // other, with one denominator sign. Extrema occur at authored corner pairs.
  let footprint;
  if (simple) {
    const a = R.normal,
      d = sub(G.box[a], E.box[a]);
    if (d[0] > 0 || d[1] < 0) {
      const rays = G.points.flatMap((g) =>
        E.points.map((e) => {
          const den = sub(g[a], e[a]),
            num = sub(R.centre[a], g[a]);
          const t = d[0] > 0 ? div(num, den) : div(neg(num), neg(den));
          return dims.map((j) => add(g[j], mul(t, sub(g[j], e[j]))));
        }),
      );
      footprint = dims.map((j) => [
        Math.min(...rays.map((q) => q[j][0])),
        Math.max(...rays.map((q) => q[j][1])),
      ]);
    }
  }
  let projected;
  function shutterSupport() {
    if (!simple || !footprint || R.normal === k) return;
    if (projected === undefined)
      projected =
        projectedShutterSupport(
          G,
          E,
          R,
          rounded.filter((b) => b?.j === R.normal),
          k,
        ) ?? null;
    return projected;
  }
  function bind(box) {
    const full = box === undefined;
    if (
      !full &&
      (box?.length !== 3 ||
        box.some(
          (r, a) =>
            r?.length !== 2 ||
            !r.every(Number.isFinite) ||
            r[0] > r[1] ||
            cmp(exact(r[0]), R.qbox[a][0]) < 0 ||
            cmp(exact(r[1]), R.qbox[a][1]) > 0,
        ))
    )
      return;
    // All bounds cover the exact authored sheet even when one endpoint lies
    // between adjacent doubles. Only true material points pass membership.
    const qbox = full ? R.qbox : box.map((r) => r.map(exact));
    const endpoints = full
      ? qbox.map((r) =>
          r.map((q) => {
            const x = roundedNumber(q);
            return cmp(exact(x), q) === 0 ? I(x) : I(q);
          }),
        )
      : box.map((r) => r.map(I));
    const patch = endpoints.map(([l, h]) => [l[0], h[1]]),
      innerBox = endpoints.map(([l, h]) => [l[1], h[0]]);
    if (sign * cmp(qbox[k][sign > 0 ? 0 : 1], gate) < 0) return;
    const sealed = simple
      ? (shared.sealedMatteRegions ??= sealedMatteRegions(room, obs))(R.normal, viewSign, qbox)
      : undefined;
    const onGate = qbox[k].every((q) => cmp(q, gate) === 0);
    const coplanarDark =
      onGate && jset.some((a) => cmp(qbox[a][1], G.qbox[a][0]) <= 0 || cmp(qbox[a][0], G.qbox[a][1]) >= 0);
    if (onGate && !coplanarDark) return;
    const origin = patch.map(([l, h]) => I(l + (h - l) / 2));
    const inAir =
      air && dims.every((a) => cmp(qbox[a][0], air[a][0]) >= 0 && cmp(qbox[a][1], air[a][1]) <= 0);
    const margins = airMargins(qbox);
    let entryAir = gateInAir ? 1 : 0;
    if (entryAir)
      for (const j of dims)
        for (const e of [0, 1]) {
          const miss = -margins[j][e],
            inside = gateMargins[j][e];
          if (miss > 0)
            entryAir = inside > 0 ? Math.min(entryAir, div(I(inside), add(I(inside), I(miss)))[0]) : 0;
        }
    const facePower = (p) =>
      product(
        E.n,
        p.map((v, a) => sub(v, E.centre[a])),
      );
    // Preparation of a positional bound in the physical window plane.
    // Uncollided sunlight can also be identically absent over a whole face.
    const emptySupport = footprint && intersect(patch, footprint).some((r) => r[0] > r[1]);
    const darkSide =
      sealed?.contains(patch) ||
      coplanarDark ||
      (simple && normal[2] < 0) ||
      emptySupport ||
      facePower(patch)[1] <= 0;
    const blockers = [],
      shutters = [];
    const interior = connector(G, full ? R : { qbox }, sign, false, patch, full);
    const exterior = connector(G, E, -sign, true);
    function relevant(o, sh) {
      const token = shared.connectorTokens.get(o);
      return interior(o, sh, token) || exterior(o, sh, token);
    }
    for (const { box: o, sh, index } of fixed)
      if (index !== receiver && index !== emitter && index !== aperture && relevant(o, sh)) blockers.push({ box: o, sh });
    for (const [i, o] of rest.entries()) {
      if (!relevant(o)) continue;
      const profile = rounded[i - solids.length];
      if (profile && profile.j === j) shutters.push({ box: o, profile });
      else blockers.push({ box: o, rounded: slabs[i - solids.length] });
    }
    shutters.sort((a, b) => a.profile.centre - b.profile.centre);
    // Opposite sides and different lights can use the same perspective
    // displacement. Only a full chart has a unique origin for this receiver.
    let projections;
    if (full) {
      const charts = (geometry.sheetProjections ??= new WeakMap());
      if (!charts.has(R)) charts.set(R, new Map());
      const orientations = charts.get(R);
      const orientation = [k, sign, ...jset].join(',');
      if (!orientations.has(orientation)) orientations.set(orientation, new WeakMap());
      projections = orientations.get(orientation);
    }
    function preparedSheet(sh) {
      const known = projections?.get(sh);
      if (known) return known;
      const project = sheetProjection(sh, origin, k, sign, jset);
      projections?.set(sh, project);
      return project;
    }
    // Keep the public blocker counts even when a whole-domain exclusion
    // proves that no projected obstacle can affect this direct drive.
    const shutterCount = shutters.length, blockerCount = blockers.length;
    let gateAt, sourceAt;
    if (darkSide) {
      shutters.length = 0;
      blockers.length = 0;
    } else {
      gateAt = preparedSheet(G);
      sourceAt = preparedSheet(E);
      for (const o of shutters) o.project = o.profile.project;
      for (const o of blockers) if (o.sh) o.project = preparedSheet(o.sh);
    }
    // A small near-contact sheet may span both positive and negative
    // projective depths. Intersect the segment with its own plane instead.
    function cutsOpening(sh, p) {
      if (!sh.axial || sh.normal === undefined) return false;
      const a = sh.normal,
        h = sub(sh.centre[a], p[a]),
        d = sub(G.box[a], p[a]);
      const t = d[0] > 0 ? div(h, d) : d[1] < 0 ? div(neg(h), neg(d)) : undefined;
      return (
        t &&
        t[0] > 0 &&
        t[1] < 1 &&
        dims.every((j) => {
          if (j === a) return true;
          const q = add(p[j], mul(t, sub(G.box[j], p[j])));
          return q[0] >= I(sh.qbox[j][0])[1] && q[1] <= I(sh.qbox[j][1])[0];
        })
      );
    }
    // The parallel view density decreases in each absolute lateral offset.
    // Centring the actual pane gives a uniform bound at every translation.
    let parallelCap = 1;
    const fixedDepth = mul(I(sign), sub(patch[k], I(gate)));
    if (simple && R.normal === k && fixedDepth[0] > 0) {
      const slopes = jset.map((j) => {
        const half = div(sub(I(G.box[j][1]), I(G.box[j][0])), mul(I(2), fixedDepth))[1];
        return [-half, half];
      });
      parallelCap = Math.min(1, div(projectedAperturePrimitive(slopes, normal), pi)[1]);
    }
    function finiteSourceCap(p, facing, H) {
      const d2 = dims.reduce((s, j) => add(s, square(sub(E.box[j], p[j]))), I(0));
      const j = R.normal,
        height = simple
          ? mul(I(viewSign), sub(E.box[j], p[j]))
          : product(
              worldNormal,
              E.box.map((x, i) => sub(x, p[i])),
            );
      if (height[1] <= 0 || facing[1] <= 0) return zero();
      const area =
        d2[0] > 0
          ? Math.min(pi[1], div(mul(I(4), mul(I(facing[1]), I(Math.max(0, height[1])))), square(d2))[1])
          : pi[1];
      const strip =
        simple && j !== k ? stripMassUpper(mul(I(viewSign), sub(G.box[j], p[j])), H) : parallelCap;
      return dims.map((i) =>
        material.color[i] && glass.transmittance[i]
          ? Math.max(
              0,
              Math.min(mul(coating[i], mul(I(maxPlate), I(area)))[1], mul(I(throughput[i]), I(strip))[1]),
            )
          : 0,
      );
    }
    function unit(p, work, whole = false, joint, projected = false) {
      if (darkSide || sealed?.contains(p)) return dark();
      const facing = facePower(p);
      if (
        (footprint && p.some((r, j) => r[0] > footprint[j][1] || r[1] < footprint[j][0])) ||
        coplanarDark ||
        (simple && normal[2] < 0) ||
        blockers.some((o) => o.sh && cutsOpening(o.sh, p)) ||
        facing[1] <= 0
      )
        return dark();
      const H = mul(I(sign), sub(p[k], I(gate)));

      if (H[0] <= 0) return [zero(), joint ? [Infinity, Infinity, Infinity] : finiteSourceCap(p, facing, H)];
      const wg = gateAt(p),
        we = sourceAt(p);
      const outer = intersect(wg.outer, we.outer);
      if (empty(outer)) return dark();
      const positive = facing[0] > 0;
      const inner = positive && we.inner && wg.inner && intersect(wg.inner, we.inner);
      const front = [],
        back = [],
        other = [];
      const emitDepth = mul(I(sign), sub(p[k], E.box[k]));
      function mask(o, project) {
        const D = mul(I(sign), sub(p[k], o[k]));
        if (D[1] <= 0 || D[0] >= emitDepth[1]) return {};
        const projected = project ? project(p) : { outer: slopesToBox(p, o, D, jset) };
        // A wholly intervening opaque sheet yields guaranteed shadow.
        if (D[0] <= 0 || D[1] >= emitDepth[0]) return { outer: projected.outer };
        return projected;
      }
      for (const { box: o, project } of shutters) {
        // Reject a whole material at the finite-source cone before reading
        // its curved support. This is an inequality in the authored chart.
        const depth = mul(I(sign), sub(p[k], o[k]));
        if (
          depth[1] <= 0 ||
          (depth[0] > 0 &&
            jset.some((j, t) => {
              const ray = add(p[j], mul(outer[t], depth));
              return ray[0] > o[j][1] || ray[1] < o[j][0];
            }))
        )
          continue;
        const s = project?.(p);
        if (!s || s.distance[1] >= emitDepth[0]) {
          other.push({ ...mask(o), body: o });
          continue;
        }
        front.push(s.outer);
        back.push(s.inner);
      }
      for (const { box: o, project } of blockers) other.push({ ...mask(o, project), body: o });
      const meanHeight = joint ? mul(I(sign), sub(joint.mean[k], I(gate))) : undefined;
      function integrate(rect, edge, m) {
        if (m === undefined) {
          if (work) work.boundaryPrimitives = (work.boundaryPrimitives ?? 0) + 1;
          m = (simple ? projectedAperturePrimitive(rect, normal) : orientedProjectedAperture(rect, tilted))[
            edge
          ];
        }
        if (!m) return zero();
        const metric = sqrt(add(I(1), add(square(rect[0]), square(rect[1]))));
        // The unpolarized plate is (1+eta²)z/(z²+(eta²-1)²), with
        // z=q+eta²/q. Its monotonicity holds when eta²-1 <= 2*eta.
        const weight = monotonePlate ? plate(I(metric[1 - edge]))[edge] : edge ? 1 : plate(metric)[0];
        const length = joint
          ? add(mul(add(meanHeight, I(spill)), I(metric[1])), joint.rms)[1]
          : edge
            ? mul(I(entryAir), mul(H, I(metric[0])))[0]
            : mul(add(H, I(spill)), I(metric[1]))[1];
        return dims.map((i) => {
          if (!material.color[i] || !glass.transmittance[i]) return 0;
          const e =
            joint && edge
              ? joint.upper(i, H, meanHeight, metric[0], sigma[i], inAir && gateInAir)
              : beerEnclosure(Math.max(0, mul(I(Math.max(0, length)), sigma[i])[1 - edge]))[edge];
          return Math.max(0, mul(coating[i], mul(I(Math.max(0, weight)), mul(I(e), I(m))))[edge]);
        });
      }
      let moving;
      if (
        simple &&
        whole &&
        positive &&
        E.normal === k &&
        E.axial &&
        shutters.every(({ box }) => mul(I(sign), sub(p[k], box[k]))[0] > 0)
      ) {
        moving = zero();
        for (const { rect, moment } of movingApertureWidth(
          G,
          E,
          shutters,
          p,
          k,
          jset,
          sign,
          normal,
          other.filter((o) => o.outer && !empty(intersect(outer, o.outer))),
        )) {
          const part = integrate(rect, 0, moment);
          moving = moving.map((v, i) => sum(v, part[i], 0));
        }
      }
      if (simple && !joint && !work?.boundaryReference) {
        const length = [add(H, I(spill))[1], Math.max(0, mul(I(entryAir), H)[0])];
        const collect = (window, masks, e) => {
          const law = apertureBoundaryWeight(e, length[e], sigma, plate, eta2, monotonePlate);
          const moments = angularOpeningMoments(window, masks, normal, law);
          return weightedAngularOpening(moments, e, length[e], sigma, coating, plate);
        };
        const lower = collect(inner, [...front, ...other.map((o) => o.outer)], 0);
        const upper = collect(outer, [...back, ...other.map((o) => o.inner)], 1);
        const cap = finiteSourceCap(p, facing, H);
        const bound = upper.map((v, i) => Math.min(v, cap[i]));
        if (
          dims.every((i) => Number.isFinite(lower[i]) && Number.isFinite(bound[i]) && lower[i] <= bound[i])
        ) {
          const result = [moving ? lower.map((v, i) => Math.max(v, moving[i])) : lower, bound];
          // A tilted finite source loses its angular correlations in
          // bounding slope rectangles. Keep its true perimeter through
          // the cumulative shutter measure on direct material reads.
          if (projected && !E.axial && facing[0] > 0 && bound.some(Boolean)) {
            const rays = E.points.map(q => q.map((x,i) => sub(x,p[i])));
            const masks = front.map((outer,i)=>({outer,inner:back[i]})).concat(other);
            const mass = shutterProjection(rays,worldNormal,k,-sign,j,t,masks,wg);
            if (mass && mass.every(Number.isFinite) && mass[0] <= mass[1]) {
              const low = integrate(outer,0,mass[0]), high = integrate(outer,1,mass[1]);
              const tighter = [low.map((x,i)=>Math.max(x,result[0][i])),high.map((x,i)=>Math.min(x,result[1][i]))];
              if (dims.every(i=>tighter[0][i]<=tighter[1][i])) return tighter;
            }
          }
          return result;
        }
      }
      const remaining = other.map((o) => o.outer).filter((r) => r && !empty(intersect(outer, r)));
      const masks = remaining.length ? [...front, ...remaining].sort((a, b) => a[0][0] - b[0][0]) : front;
      const low = empty(inner) ? zero() : gaps(inner, masks, true, integrate);
      const high =
        joint && !joint.upper ? [Infinity, Infinity, Infinity] : gaps(outer, back, false, integrate);
      if (joint) return [moving ? low.map((x, i) => Math.max(x, moving[i])) : low, high];
      for (const { inner: core } of other) {
        if (core && !empty(intersect(outer, core))) {
          const limit = gaps(outer, [core], false, integrate);
          dims.forEach((i) => (high[i] = Math.min(high[i], limit[i])));
        }
      }
      const cap = finiteSourceCap(p, facing, H);
      return [
        moving ? low.map((v, i) => Math.max(v, moving[i])) : low,
        high.map((v, i) => Math.min(v, cap[i])),
      ];
    }
    const member = (p) =>
      p?.length === 3 &&
      p.every(
        (v, j) =>
          v >= patch[j][0] &&
          v <= patch[j][1] &&
          ((v >= innerBox[j][0] && v <= innerBox[j][1]) ||
            (cmp(exact(v), qbox[j][0]) >= 0 && cmp(exact(v), qbox[j][1]) <= 0)),
      );
    function onSurface(p) {
      if (simple) return true;
      const delta = p.map((x, i) => subQ(exact(x), R.chart.center[i]));
      return (
        !dotQ(delta, R.exactNormal).n && faceCoordinates.every((v) => cmp(absQ(dotQ(delta, v)), faceDet) <= 0)
      );
    }
    function outward(wo) {
      return simple ? wo[R.normal] * viewSign > 0 : BigInt(side) * dotQ(R.exactNormal, wo.map(exact)).n > 0n;
    }
    const power = lamp.emission[0].rgb.slice();
    function scale(value, rgb) {
      return value.map((r, e) => r.map((v, i) => (v && rgb[i] ? Math.max(0, mul(I(v), I(rgb[i]))[e]) : 0)));
    }
    let patchUnit;
    // Only full receivers in the same immutable interior can share the
    // finite pupil. Another emitter acting as a stop changes that pupil.
    let pair;
    if (full && !darkSide && shared.pupils &&
        !blockers.some((b) => b.sh && room.rectangles[b.box.receiver]?.emission)) {
      const source = shared.originalLamp ?? lamp;
      if (!shared.pupils.has(source)) shared.pupils.set(source, new WeakMap());
      const panes = shared.pupils.get(source);
      if (!panes.has(pane)) panes.set(pane, new WeakMap());
      const receivers = panes.get(pane);
      if (!receivers.has(rr)) receivers.set(rr, new Map());
      pair = receivers.get(rr);
    }
    const prior = pair?.get(side);
    const planeWindow = prior ? prior.planeWindow :
      !darkSide &&
      simple &&
      normal[2] >= 0 &&
      facePower(patch)[0] > 0 &&
      preparedWindowMoments({
        receiverExtent: qbox,
        matched: glass.ior === 1,
        receiverPlane: R.qbox[R.normal][0],
        gate: G,
        emitter: E,
        patch,
        k,
        sign,
        jset,
        shutters,
        blockers,
        normal,
        spill,
        entryAir,
        sigma,
        coating,
        plate,
      });
    const coverage = prior ? prior.coverage :
      planeWindow &&
      footprint &&
      finiteEmitterCoverage(
        shutterSupport(),
        [...shutters, ...blockers],
        patch,
        E,
        sign,
        viewSign,
        qbox[R.normal][0],
      );
    if (!prior && planeWindow) pair?.set(side, { planeWindow, coverage });
    const basis = [E.chart.axisU, E.chart.axisV].map((row) => row.map(I));
    const variance = div(
      basis.reduce((s, v) => add(s, product(v, v)), I(0)),
      I(3),
    );
    const crossBasis = product(basis[0], basis[1]),
      radialCap = add(mul(I(3), variance), mul(I(2), I(Math.max(-crossBasis[0], crossBasis[1]))));
    function fullSource(p, fraction, attenuated = true, density = false) {
      const j = R.normal,
        s = I(viewSign),
        offset = E.centre.map((v, a) => sub(v, p[a]));
      const height = mul(s, offset[j]),
        facing = facePower(p);
      if (!monotonePlate || mul(s, sub(E.box[j], p[j]))[0] <= 0 || height[0] <= 0 || facing[0] <= 0) return;
      const linear = basis.map((b) => product(b, offset)),
        centre2 = product(offset, offset);
      const cov = basis.reduce((v, b, i) => add(v, mul(mul(s, b[j]), linear[i])), I(0));
      const mean = add(add(centre2, variance), div(mul(I(2), cov), mul(I(3), height)));
      // Preserve the tilt of the actual emitter. On a nearly radial
      // emitter its two tangents can contribute much less distance
      // variation than independently moving the three world coordinates.
      const variation = mul(
        I(2),
        linear.reduce((v, a) => add(v, I(Math.max(-a[0], a[1]))), I(0)),
      );
      const boxRange = dims.reduce((v, i) => add(v, square(sub(E.box[i], p[i]))), I(0));
      const d2 = [
        Math.max(boxRange[0], sub(centre2, variation)[0]),
        Math.min(boxRange[1], add(centre2, add(variation, radialCap))[1]),
      ];
      const axial = mul(I(sign), sub(p[k], E.box[k])),
        H = mul(I(sign), sub(p[k], I(gate)));
      if (d2[0] <= 0 || axial[0] <= 0 || mean[0] <= 0) return;
      const mass = mul(I(4), mul(height, facing));
      const weight = (t, e) => {
        const metric = div(sqrt(t), I(axial[e]));
        const T = e && d2[0] < square(I(axial[1]))[1] ? maxPlate : plate(metric)[e];
        const distance = attenuated ? mul(metric, e ? mul(I(entryAir), H) : add(H, I(spill))) : I(0);
        return sigma.map(
          (v) => div(mul(I(T), I(beerEnclosure(Math.max(0, mul(v, distance)[1 - e]))[e])), square(t))[e],
        );
      };
      const lower = fraction[0] > 0 ? weight(mean, 0) : zero(),
        floorWeight = fraction[1] < 1 || (fraction[0] > 0 && fraction[0] < 1) ? weight(I(d2[1]), 0) : zero(),
        left = weight(I(d2[0]), 1),
        right = weight(I(d2[1]), 1);
      const span = sub(I(d2[1]), I(d2[0]));
      if(density)return [floorWeight,left].map((row,e)=>row.map((v,c)=>Math.max(0,mul(coating[c],mul(mass,I(v)))[e])));
      // On the full emitter the cosine-weighted mean of distance squared
      // is analytic. Jensen and the endpoint chord retain the same
      // distance in projected area, Fresnel and Beer attenuation.
      const mix = span[0] > 0 ? Math.min(1, Math.max(0, div(sub(I(d2[1]), mean), span)[1])) : 1;
      return [0, 1].map((e) =>
        dims.map((i) => {
          if (!material.color[i] || !glass.transmittance[i]) return 0;
          const full = add(mul(I(mix), I(left[i])), mul(sub(I(1), I(mix)), I(right[i])));
          // The same normalized positive cosine measure covers the retained
          // light and its complement. Bound each from the full joint kernel.
          const f = I(fraction[e]),
            rest = sub(I(1), f);
          const optical = e
            ? I(Math.min(full[1], mul(f, I(left[i]))[1], sub(full, mul(rest, I(floorWeight[i])))[1]))
            : I(Math.max(0, mul(f, I(floorWeight[i]))[0], sub(I(lower[i]), mul(rest, I(left[i])))[0]));
          return Math.max(0, mul(coating[i], mul(mass, optical))[e]);
        }),
      );
    }
    const uniform = planeWindow && (patchUnit = unit(patch, undefined, true));
    const firstFlightRead = !darkSide && !planeWindow && simple ? shared.windowRadiance?.(emitter, aperture) : undefined;
    const field = {
      // Chart coordinates retain exact physical membership on an oblique
      // face even when its world-space coordinates cannot all be doubles.
      readUV(u, v, wo, spectrum = power) {
        if (
          !full ||
          ![u, v].every((x) => Number.isFinite(x) && Math.abs(x) <= 1) ||
          !rgb(spectrum) ||
          wo?.length !== 3 ||
          !wo.every(Number.isFinite)
        )
          return;
        const p = dims.map((a) =>
          I(
            addQ(R.chart.center[a], addQ(mulQ(exact(u), R.chart.axisU[a]), mulQ(exact(v), R.chart.axisV[a]))),
          ),
        );
        return outward(wo) ? scale(unit(p), spectrum) : dark();
      },
      preparedWindow: planeWindow
        ? {
            integrationPlane: planeWindow.integrationPlane,
            sourceGaps: planeWindow.sourceGaps,
            finiteEmitter: coverage?.size,
            skySlits: planeWindow.slits,
            minimumDepth: planeWindow.minimumDepth,
            measureUnit: planeWindow.measureUnit,
            coefficients: planeWindow.coefficients,
            longitudinalBands: planeWindow.longitudinalBands,
            supportLines: planeWindow.supportLines,
            areas: planeWindow.areas.map((r) => r.slice()),
          }
        : undefined,
      readPrepared:
        darkSide || planeWindow || firstFlightRead
          ? (point, wo, spectrum = power) => {
              if (
                !member(point) ||
                !onSurface(point) ||
                !rgb(spectrum) ||
                wo?.length !== 3 ||
                !wo.every(Number.isFinite)
              )
                return;
              if (darkSide || !outward(wo) || sealed?.contains(point.map(I))) return dark();
              if (footprint && point.some((v, i) => v < footprint[i][0] || v > footprint[i][1]))
                return dark();
              const phase = coverage?.(point);
              if (phase?.[1] === 0) return dark();
              if (firstFlightRead) {
                const incoming = firstFlightRead(receiver, point, wo);
                return incoming && scale(incoming.unit, spectrum);
              }
              const p = point.map(I),
                current = planeWindow.read(p);
              const finite = phase && fullSource(p, phase);
              if (finite)
                for (const i of dims) {
                  current[0][i] = Math.max(current[0][i], finite[0][i]);
                  current[1][i] = Math.min(current[1][i], finite[1][i]);
                }
              const value = current.map((r, e) =>
                r.map((x, i) => (e ? Math.min(x, uniform[e][i]) : Math.max(x, uniform[e][i]))),
              );
              return scale(value, spectrum);
            }
          : undefined,
      firstFlightRead: Boolean(firstFlightRead),
      shutters: shutterCount,
      otherBlockers: blockerCount,
      bounds: (spectrum = power) =>
        rgb(spectrum) ? scale((patchUnit ??= unit(patch, undefined, true)), spectrum) : undefined,
      read(point, wo, spectrum = power, work) {
        if (
          !member(point) ||
          !onSurface(point) ||
          !rgb(spectrum) ||
          wo?.length !== 3 ||
          !wo.every(Number.isFinite)
        )
          return;
        return outward(wo) ? scale(unit(point.map(I), work, false, undefined, true), spectrum) : dark();
      },
    };
    domains.set(field, {
      room,
      receiver,
      emitter,
      aperture,
      side,
      box: patch,
      sealed,
      power,
      gateGeometry,
      qbox,
      rebind: bind,
      accepts: (p) => member(p) && onSurface(p),
      limitAt: (p, spectrum = power) => scale(unit(p), spectrum),
      // The caller establishes membership on this material. Every
      // coordinate of the true endpoint lies within the supplied cell.
      preparedRange(cell, spectrum = power, omitDirect) {
        if (
          sealed?.contains(cell) ||
          omitDirect?.has(gateGeometry) ||
          darkSide ||
          (footprint && intersect(cell, footprint).some(([l, h]) => l > h))
        )
          return dark();
        if (!planeWindow) return field.bounds(spectrum);
        const phase = coverage?.range(cell);
        if (phase?.[1] === 0) return dark();
        const value = planeWindow.read(cell);
        const finite = phase && fullSource(cell, phase);
        return scale(
          value.map((r, e) =>
            r.map((v, c) =>
              e
                ? Math.min(v, uniform[e][c], finite?.[e][c] ?? Infinity)
                : Math.max(v, uniform[e][c], finite?.[e][c] ?? 0),
            ),
          ),
          spectrum,
        );
      },
      inAir,
      margins,
      areaUpper() {
        if (!simple) return dims.map(() => Infinity);
        const bounds = footprint ? intersect(footprint, patch) : patch;
        if (bounds.some(([l, h]) => l > h)) return zero();
        const area = dims.reduce(
          (m, j) => (j === R.normal ? m : mul(m, sub(I(bounds[j][1]), I(bounds[j][0])))),
          I(1),
        );
        const cell = field.bounds([1, 1, 1])[1];
        const sheetArea = (sh) => mul(I(4), sqrt(I(dotQ(sh.exactNormal, sh.exactNormal))));
        const gap = mul(I(sign), sub(I(gate), E.box[k]))[0];
        const angular = gap > 0 ? Math.min(1, div(sheetArea(E), mul(pi, square(I(gap))))[1]) : 1;
        const through = mul(I(angular), sheetArea(G));
        return cell.map((v, c) => (v ? Math.min(mul(I(v), area)[1], mul(I(throughput[c]), through)[1]) : 0));
      },
      unattenuatedUpper(b) {
        return finiteSourceCap(b, facePower(b), mul(I(sign), sub(b[k], I(gate))));
      },
      shutterSupport,
      clearSolarDomain: coverage?.clearDomain,
      unitPupil: pair?.get(side),
      unoccludedSolar: (cell) => fullSource(cell, [1, 1]),
      solarDensity: (cell) => fullSource(cell, [0, 0], true, true),
      skyDonor: planeWindow?.skyDonor,
      solarDrive(box) {
        const unit = fullSource(box, [1, 1], false);
        const axial = mul(I(sign), sub(box[k], E.box[k]));
        if (!unit || axial[0] <= 0) return;
        const distance = sqrt(dims.reduce((v, i) => add(v, square(sub(E.box[i], box[i]))), I(0)));
        const metric = div(distance, axial);
        return {
          unit: unit[0],
          upper: unit[1],
          metric: metric[1],
          entryRate: mul(I(entryAir), I(Math.max(1, metric[0])))[0],
          spill,
        };
      },
      directSupport: footprint && intersect(footprint, patch),
      jointDrive: (geometry) => unit(patch, undefined, true, geometry),
      innerBox,
      axis: simple ? R.normal : undefined,
      sign: viewSign,
      color: material.color.slice(),
    });
    return field;
  }
  return { bind };
}

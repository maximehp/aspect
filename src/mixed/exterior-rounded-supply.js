// Exterior Lambertian rounded solids, one glazed boundary, and the same
// interior room field. Source-facing and room-facing normals stay coupled
// in the finite-lamp power bound via the whole-solid surface measure.
import { interval as I, add, mul, div, sqrt, pi } from '../elementary-interval.js';
import { roundedLambertMeasure } from './rounded-lambert-measure.js';
import { finitePupilMeasure } from './finite-pupil-measure.js';
import { clearBoxFlight } from './convex-flight-clearance.js';
import { directionsBetween } from './ggx-directional-measure.js';
import { mirroredEmitterWindow } from './mirrored-emitter-window.js';
import {
  exteriorFaceWindow,
  directionalSourceMoments,
  finiteBundleSeparation,
} from './exterior-face-window.js';
import { dotQ } from '../authored-scalar.js';
import { exteriorWindowField } from './exterior-window-field.js';
import { apertureCorners, exteriorExchange } from './exterior-exchange.js';
import { apertureMeasures, convexPupilFloor } from './projected-boundary-mass.js';
import { clearSourceFloor } from './common-source-opening.js';
const axes = [0, 1, 2],
  one = I(1),
  sub = (a, b) => add(a, [-b[1], -b[0]]);
const dot = (a, b) => axes.reduce((v, j) => add(v, mul(a[j], b[j])), I(0));
const times = (a, b, e = 1) => (a && b ? Math.max(0, mul(I(a), I(b))[e]) : 0);
const plus = (a, b, e = 1) => (a && b ? Math.max(0, add(I(a), I(b))[e]) : a || b);
const range = (v) => [Math.max(0, v[0], -v[1]), Math.max(-v[0], v[1])];
const dist2 = (v) => v.reduce((s, x) => add(s, mul(range(x), range(x))), I(0));
const mix = (p, M) => Math.min(1, add(I(p), mul(sub(one, I(p)), I(M)))[1]);
export function finiteIncidentFlux(body, source, inward) {
  const delta = source.box.map((x, j) => sub(x, body.box[j]));
  const face = dot(
    source.unit,
    source.origin.map((x, j) => sub(body.box[j], x)),
  );
  const direct = Math.min(1, times(4, finitePupilMeasure(source, body.box)));
  const mid = (box) => box.map(([l, h]) => I(l / 2 + h / 2));
  const axis = directionsBetween(mid(body.box), mid(source.box)),
    all = directionsBetween(body.box, source.box);
  const nearest = dist2(delta)[0];
  let incident = times(pi[1], times(direct, body.measure.area[1])),
    toward = times(0.5, incident);
  if (face[1] <= 0) {
    incident = 0;
    toward = 0;
  } else if (axis && all && nearest > 0) {
    const spread = Math.min(2, sqrt(dist2(all.map((x, j) => sub(x, axis[j]))))[1]);
    const error = times(spread, body.measure.area[1]);
    const scale = div(
      mul(I(source.area), I(Math.min(1, div(I(face[1]), sqrt(I(nearest)))[1]))),
      I(nearest),
    )[1];
    const mass = body.measure.flux(axis, inward);
    incident = Math.min(incident, times(scale, plus(mass.projected[1], error)));
    toward = Math.min(toward, times(scale, plus(mass.toward[1], times(0.5, error))));
  }
  return { face, direct, incident, toward, nearest };
}
function sourceAt(body, source, obstacles, own, emitter, inward, retained) {
  const { face, direct, incident, toward, nearest } = finiteIncidentFlux(body, source, inward);
  const coarse = obstacles.filter(
    (o) => o !== own && o.receiver !== emitter && !clearBoxFlight(body.box, source.box, [o]),
  );
  const separated = coarse.length && finiteBundleSeparation(body.box, source.box);
  const block = coarse.filter((o) => !separated(o));
  const moments = directionalSourceMoments(body.box, source, block);
  const emittingArea = mul(I(4), sqrt(I(dotQ(source.normal, source.normal))));
  function at(cell, n) {
    const upper = finitePupilMeasure(source, cell, n);
    if (!upper || face[1] <= 0) return [0, 0];
    const sky = moments
      ? Math.max(0, div(I(moments.reduce((s, m) => plus(s, Math.max(0, dot(n, m)[0]), 0), 0)), pi)[0])
      : 0;
    if (block.length && !clearBoxFlight(cell, source.box, block)) return [sky, upper];
    const ray = source.box.map((v, i) => sub(v, cell[i]));
    const H = dot(n, ray)[0],
      G = dot(
        source.unit,
        source.origin.map((v, j) => sub(cell[j], v)),
      )[0];
    if (!(H > 0 && G > 0)) return [sky, upper];
    const d = dist2(ray);
    const low = div(mul(emittingArea, mul(I(H), I(G))), mul(pi, mul(I(d[1]), I(d[1]))))[0];
    return [Math.max(sky, low), upper];
  }
  const finite = body.measure.finiteScattering(
    source.origin.map((v, j) => sub(v, body.measure.centre[j])),
    source.chart.axisU.map(I),
    source.chart.axisV.map(I),
  );
  const arrival = source.unit.map(([l, h]) => [-h, -l]);
  const geometry =
    nearest > 0
      ? div(mul(emittingArea, I(Math.max(0, face[1]))), mul(pi, mul(I(nearest), I(nearest))))[1]
      : Infinity;
  function weighted(direction, area) {
    if (face[1] <= 0) return 0;
    const pupil = times(direct, area);
    // Compare the exact signed-hemisphere moment with the finite source
    // integral. Either constrains the same reflected flux.
    return Math.min(
      pupil,
      body.measure.flux(direction, arrival).toward[1],
      Number.isFinite(geometry) ? times(geometry, finite(direction)) : Infinity,
    );
  }
  const pupil = convexPupilFloor(
    apertureCorners(source.origin, [source.chart.axisU.map(I), source.chart.axisV.map(I)]),
    source.unit,
    retained,
  );
  function floor(cell, n, vertices) {
    const lower = at(cell, n)[0];
    if (block.length && !clearBoxFlight(cell, source.box, block))
      return Math.max(lower, clearSourceFloor(source, vertices, n, cell, block, retained));
    return Math.max(lower, pupil.across(vertices, n));
  }
  function contact(cell, n) {
    const [lo, hi] = at(cell, n);
    if (!hi) return [lo, hi];
    const mass = pupil.measure(cell, n);
    const clear = !block.length || clearBoxFlight(cell, source.box, block);
    return [clear ? Math.max(lo, mass[0]) : lo, Math.min(hi, mass[1])];
  }
  return { direct: face[1] > 0 ? direct : 0, toward, incident, at, floor, contact, weighted };
}
export function exteriorRoundedSupply(
  room,
  pane,
  sheets,
  lamps,
  obstacles,
  shell,
  sigma,
  sourceShutter,
  owner,
) {
  const gate = sheets[pane.id],
    inward = axes.map((i) => I(i === pane.axis ? pane.inward : 0));
  const all = room.roundedBoxes ?? [],
    possible = all.length ? obstacles.slice(-all.length) : [];
  const bodies = [];
  for (const [id, b] of all.entries()) {
    const side = mul(I(pane.inward), sub(possible[id][pane.axis], gate.box[pane.axis]));
    if (side[1] >= 0 || (b.material && b.material.kind !== 'diffuse')) continue;
    const color = b.material?.color ?? b.color;
    if (!color?.every((v) => Number.isFinite(v) && v >= 0 && v <= 1) || color.length !== 3) return;
    const measure = roundedLambertMeasure(b);
    if (!measure) return;
    bodies.push({ id, color, measure, box: possible[id] });
  }
  if (!bodies.length) return;
  for (const b of bodies) b.faces = exteriorFaceWindow(b, gate, pane, sheets, obstacles);
  const tint = room.rectangles[pane.id].material.transmittance;
  const retained = apertureMeasures(owner?.apertureMeasures);
  const exchange = exteriorExchange(bodies, obstacles, retained);
  const sources = lamps.map((lamp) => {
    const source = sheets[lamp.id],
      image = mirroredEmitterWindow(gate.chart, source.chart, gate.chart);
    const terms = bodies.map((b) => {
      const primary = sourceAt(b, source, obstacles, b.box, lamp.id, inward, retained);
      const reflected = Math.min(
        pane.law.ceiling(gate, b.box),
        times(4, pane.law.pupil(gate, b.box)),
        times(4, finitePupilMeasure(image.virtualSource, b.box, undefined, image(b.box))),
      );
      const q = Math.min(1, plus(primary.direct, reflected));
      const faces = b.faces.map((f) => primary.floor(f.cell, f.normal, f.extremes));
      const transmitted = b.faces.reduce(
        (sum, f, j) => plus(sum, times(faces[j], times(f.area[0], f.throughput, 0), 0), 0),
        0,
      );
      return { primary, q, reflected, image, transmitted, faces };
    });
    const radiance = exchange.illuminate(terms);
    for (const [i, b] of bodies.entries()) {
      terms[i].returned = b.faces.map((f) => exchange.collect(i, f.cell, f.normal, radiance, f.extremes));
      terms[i].outgoing = b.faces.map((f, j) => {
        const returned = terms[i].returned[j];
        const primary = terms[i].faces[j];
        return b.color.map((rho, c) => plus(times(rho, primary, 0), returned[c], 0));
      });
    }
    const common = axes.map((c) =>
      Math.max(
        lamp.peak[c].previousCommon,
        ...bodies.map((b, i) => {
          const r = b.color[c],
            q = terms[i].q,
            A = mul(I(r), I(q)),
            den = add(sub(one, I(r)), A);
          return !r ? 0 : den[0] > 0 ? Math.min(1, div(A, den)[1]) : 1;
        }),
      ),
    );
    const peaks = bodies.map((b, i) =>
      axes.map((c) => Math.min(common[c], times(b.color[c], mix(terms[i].q, common[c])))),
    );
    const exterior = axes.map((c) => Math.max(...peaks.map((p) => p[c])));
    const directPower = axes.map((c) =>
      bodies.reduce((sum, b, i) => plus(sum, times(b.color[c], terms[i].primary.toward)), 0),
    );
    const throughPowerLower = axes.map((c) =>
      times(
        tint[c],
        bodies.reduce((s, b, i) => plus(s, times(b.color[c], terms[i].transmitted, 0), 0), 0),
        0,
      ),
    );
    const throughWithReturns = axes.map((c) =>
      times(
        tint[c],
        bodies.reduce(
          (sum, b, i) =>
            b.faces.reduce(
              (value, f, j) =>
                plus(value, times(terms[i].outgoing[j][c], times(f.area[0], f.throughput, 0), 0), 0),
              sum,
            ),
          0,
        ),
        0,
      ),
    );
    return { terms, common, exterior, directPower, throughPowerLower, throughWithReturns, peaks, radiance };
  });
  retained.finish(owner);
  const window = exteriorWindowField(
    bodies,
    sources,
    gate,
    pane,
    tint,
    sheets,
    obstacles,
    shell,
    sigma,
    room.solids ?? [],
    lamps.map((l) => l.id),
    room.roundedBoxes ?? [],
    sourceShutter,
    room.media?.[0],
  );
  function bind(weights) {
    const light = new Map();
    const bound = (f) => {
      if (!light.has(f))
        light.set(
          f,
          axes.map((c) =>
            sources.reduce((v, s, i) => plus(v, times(weights[i][c], s.radiance(f)[c], 0), 0), 0),
          ),
        );
      return light.get(f);
    };
    return {
      exchange: exchange.work,
      window: window(weights),
      sources: sources.map(({ common, exterior, directPower, throughPowerLower, throughWithReturns }, i) => ({
        emitter: lamps[i].id,
        common,
        exterior,
        directPower,
        throughPowerLower,
        throughWithReturns,
      })),
      bodies: bodies.map((b, j) => {
        function atContact(cell, n) {
          const point = { cell, normal: n };
          const face = b.faces.findIndex((f) => f.containsContact(cell));
          const lower = [0, 0, 0],
            upper = [0, 0, 0],
            uniform = [0, 0, 0],
            straight = [0, 0, 0];
          for (const [i, s] of sources.entries()) {
            if (!weights[i].some(Boolean)) continue;
            const t = s.terms[j],
              P = t.primary.contact(cell, n);
            const imageCap = Math.min(
              pane.law.pupil(gate, cell, n),
              finitePupilMeasure(t.image.virtualSource, cell, n, t.image(cell)),
            );
            const q = Math.min(t.q, plus(P[1], imageCap));
            for (const c of axes) {
              const primary = Math.max(P[0], face < 0 ? 0 : t.faces[face]);
              lower[c] = plus(lower[c], times(weights[i][c], times(b.color[c], primary, 0), 0), 0);
              if (face >= 0) uniform[c] = plus(uniform[c], times(weights[i][c], t.returned[face][c], 0), 0);
              straight[c] = plus(straight[c], times(weights[i][c], times(b.color[c], P[1])));
              upper[c] = plus(
                upper[c],
                times(weights[i][c], Math.min(s.peaks[j][c], times(b.color[c], mix(q, s.common[c])))),
              );
            }
          }
          const returned = exchange.collect(j, cell, n, bound).map((v, c) => Math.max(v, uniform[c]));
          return {
            bounds: [lower.map((v, c) => plus(v, returned[c], 0)), upper],
            directLower: lower,
            returned,
            directUpper: straight,
            point,
          };
        }
        return {
          roundedBox: b.id,
          color: b.color,
          atContact,
          readSurface(coreFraction, normal) {
            const point = b.measure.point(coreFraction, normal);
            if (point) return atContact(point.cell, point.normal);
          },
        };
      }),
    };
  }
  return { bodies, sources, bind, unitPupil: window.unitPupil };
}

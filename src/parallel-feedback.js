// One rectangular aperture facing disjoint coplanar rectangles. Retain the
// exact direct term and every spatial view factor, then eliminate all returns.
import { exact, addQ, subQ, mulQ, divQ, absQ, dotQ, crossQ } from './authored-scalar.js';
import * as range from './elementary-interval.js';
import { clearRectangleRange, rectangleRange } from './rectangle-aperture.js';
import { sheetChart } from './sheet-geometry.js';
import { horizonApertures, polygonRange } from './polygon-aperture.js';
import { sheetForms, sheetVertices, boundSheet } from './optical-incidence.js';
import { dot as integerDot, point } from './projective-geometry.js';
import { panelRange } from './panel-observation.js';
import { squaredLamp } from './transfer-density.js';

const zero = exact(0),
  one = exact(1),
  two = exact(2);
const min = (a, b) => (subQ(a, b).n <= 0n ? a : b);
const max = (a, b) => (subQ(a, b).n >= 0n ? a : b);
const diff = (a, b) => a.map((x, i) => subQ(x, b[i]));
const offset = (point, axis, value) => point.map((v, i) => addQ(v, mulQ(axis[i], value)));
const middle = ([a, b]) => divQ(addQ(a, b), two);
const radius = ([a, b], m) => max(absQ(subQ(a, m)), absQ(subQ(b, m)));
const nearest = (lo, hi) => max(lo, min(hi, zero));
const farthest = (lo, hi) => (absQ(lo).n * hi.d >= absQ(hi).n * lo.d ? lo : hi);

function gainBounds(receiver, source, law) {
  const frame = [source.axisU, source.axisV],
    normal = crossQ(...frame);
  const delta = diff(receiver.center, source.center);
  const origin = offset(source.center, normal, divQ(dotQ(delta, normal), dotQ(normal, normal)));
  const nearestPoint = frame.reduce((p, axis) => {
    const n = dotQ(axis, axis),
      d = divQ(dotQ(axis, delta), n);
    const width = divQ(addQ(absQ(dotQ(axis, receiver.axisU)), absQ(dotQ(axis, receiver.axisV))), n);
    return offset(p, axis, nearest(subQ(d, width), addQ(d, width)));
  }, origin);
  const farthestPoint = frame.reduce((p, axis) => {
    const n = dotQ(axis, axis),
      d = divQ(dotQ(axis, delta), n);
    const width = divQ(addQ(absQ(dotQ(axis, receiver.axisU)), absQ(dotQ(axis, receiver.axisV))), n);
    return offset(p, axis, farthest(subQ(d, width), addQ(d, width)));
  }, origin);
  // The view factor is even and decreases in each absolute source coordinate.
  // The receiver's projected bounding rectangle also covers an in-plane rotation.
  const lo = rectangleRange(law, farthestPoint)[0],
    hi = rectangleRange(law, nearestPoint)[1];
  if (!Number.isFinite(lo) || !Number.isFinite(hi) || Math.max(0, lo) > Math.min(1, hi)) return null;
  return [exact(Math.max(0, lo)), exact(Math.min(1, hi))];
}

function commonFace(shapes) {
  const planes = new Map();
  for (const [i, shape] of shapes.entries()) {
    const row = sheetForms(shape).support;
    const key = (row.find((v) => v !== 0n) < 0n ? row.map((v) => -v) : row).join(',');
    if (!planes.has(key)) planes.set(key, []);
    planes.get(key).push(i);
  }
  if (planes.size === 2) return [...planes.values()].find((plane) => plane.length === 1)?.[0];
}

export function parallelRelationship(shapes, compileLaw, cache) {
  if (shapes.length < 2 || shapes.some((s) => s.axes)) return null;
  const charts = shapes.map(sheetChart);
  const axes = charts.map((c) => [c.axisU, c.axisV]);
  if (axes.some(([u, v]) => dotQ(u, v).n || !dotQ(u, u).n || !dotQ(v, v).n)) return null;
  const normals = axes.map(([u, v]) => crossQ(u, v));
  const skew = normals.some((n) => crossQ(normals[0], n).some((q) => q.n));
  const center = commonFace(shapes);
  if (center === undefined) return null;
  const others = charts.map((_, i) => i).filter((i) => i !== center);
  const keys = charts.map((c, i) => [...c.center, ...axes[i].flat()].map((v) => v.n + '/' + v.d).join(','));
  const active = new Map();
  const edges = shapes.map(() => []);
  for (const leaf of others)
    for (const [i, j] of [
      [center, leaf],
      [leaf, center],
    ]) {
      const key = keys[i] + '|' + keys[j];
      let edge = cache?.edges?.get(key);
      if (!edge) {
        // All third-party sheets are on endpoint planes, with disjoint interiors.
        const law = compileLaw(shapes[i], shapes[j], [shapes[i], shapes[j]]);
        if (!law || !['rectangular-aperture', 'polygon-aperture'].includes(law.kind)) return null;
        const bounds = law.bounds ?? gainBounds(charts[i], charts[j], law);
        if (!bounds) return null;
        const mean = middle(bounds);
        edge = { law, bounds, high: bounds[1], mean, deviation: radius(bounds, mean) };
      }
      active.set(key, edge);
      edges[i].push({ ...edge, source: j });
    }
  // A single amplitude on the common sheet belongs to one oriented optical face.
  if (edges[center].some((e) => e.law.receivingSide !== edges[center][0].law.receivingSide)) return null;
  if (cache) cache.edges = active;
  return { center, others, charts, normals, edges, skew };
}

// Project the full receiver onto its parallel partner as seen from the lamp.
function lampVisibility(receiver, other, lamp, normal) {
  const delta = diff(receiver.center, lamp);
  const t = divQ(dotQ(normal, diff(other.center, lamp)), dotQ(normal, delta));
  if (t.n <= 0n || subQ(t, one).n >= 0n) return 'clear';
  const center = diff(offset(lamp, delta, t), other.center);
  const projected = [receiver.axisU, receiver.axisV].map((axis) => axis.map((x) => mulQ(t, x)));
  const block = [other.axisU, other.axisV];
  const extent = (axes, dir) => addQ(...axes.map((axis) => absQ(dotQ(axis, dir))));
  let contained = true;
  for (const axis of [...block, ...projected]) {
    const d = absQ(dotQ(axis, center)),
      r = extent(projected, axis),
      b = extent(block, axis);
    if (subQ(d, addQ(b, r)).n > 0n) return 'clear';
    if (block.includes(axis) && subQ(addQ(d, r), b).n > 0n) contained = false;
  }
  return contained ? 'blocked' : 'partial';
}

function skewLampVisibility(receiver, other, lamp, polygon = sheetVertices(receiver)) {
  const b = boundSheet(sheetForms(other), point(lamp));
  if (b.onPlane) {
    const row = sheetForms(other).support;
    return [1n, -1n].some((s) => polygon.every((p) => s * integerDot(row, p) > 0n)) ? 'clear' : 'partial';
  }
  // A single closed shadow cone allows exact empty and full classifications.
  if (
    polygon.every((p) => integerDot(b.behind, p) <= 0n) ||
    b.sides.some((l) => polygon.every((p) => integerDot(l, p) < 0n))
  )
    return 'clear';
  if (polygon.every((p) => integerDot(b.behind, p) > 0n && b.sides.every((l) => integerDot(l, p) >= 0n)))
    return 'blocked';
  return 'partial';
}

function lampExpression(base, color, lampRGB, h, normal, visibility) {
  const display = { base: base.map(range.interval), visibility };
  if (visibility !== 'blocked') {
    const height = range.sqrt(range.interval(divQ(mulQ(h, h), dotQ(normal, normal))));
    display.numerator = color.map((v, k) =>
      range.mul(height, range.interval(mulQ(exact(v), exact(lampRGB[k])))),
    );
  }
  return display;
}

// A closed cone uses a strict behind-plane test and closed silhouette sides.
function shadowForms(geometry, i, lamp) {
  const vertices = geometry[i].vertices;
  const forms = (row) => row.map((v) => range.interval({ n: v, d: 1n }));
  return geometry.flatMap((g, j) => {
    if (i === j) return [];
    const mask = boundSheet(g.sheet, lamp);
    const signs = (row) => vertices.map((p) => integerDot(row, p));
    if (mask.onPlane) {
      const values = signs(g.sheet.support);
      return values.every((v) => v > 0n) || values.every((v) => v < 0n)
        ? []
        : [{ coplanar: forms(g.sheet.support) }];
    }
    const behind = signs(mask.behind);
    if (behind.every((v) => v <= 0n) || mask.sides.some((row) => signs(row).every((v) => v < 0n))) return [];
    const partlyBehind = !behind.every((v) => v > 0n);
    const sides = mask.sides.filter((row) => signs(row).some((v) => v < 0n));
    return [
      {
        behind: partlyBehind ? forms(mask.behind) : null,
        sides: sides.map(forms),
        inequalities: [...(partlyBehind ? [[mask.behind, true]] : []), ...sides.map((row) => [row, false])],
      },
    ];
  });
}
function coneVisibility(masks, position) {
  const form = (row) => position.reduce((z, v, k) => range.add(z, range.mul(v, row[k])), row[3]);
  let possible = false;
  for (const mask of masks) {
    if (mask.coplanar) {
      const [a, b] = form(mask.coplanar);
      if (a <= 0 && b >= 0) possible = true;
      continue;
    }
    const behind = mask.behind ? form(mask.behind) : [1, 1];
    if (behind[1] <= 0) continue;
    const rest = mask.sides.map(form);
    if (rest.some((v) => v[1] < 0)) continue;
    if (behind[0] > 0 && rest.every((v) => v[0] >= 0)) return 'blocked';
    possible = true;
  }
  return possible ? 'partial' : 'clear';
}
// A convex outer sheet sees its lamp through an empty open half-space.
// This also covers a separate planar direct field with the same geometric proof.
export function directSheetDisplay(pose, incidence, emission, sides) {
  if (incidence.some((g) => !g.sheet)) return sides;
  const lamp = pose.lightPosition.map(exact),
    light = point(lamp);
  return sides.map((traces, i) => {
    const chart = sheetChart(pose.shapes[i]);
    const normal = crossQ(chart.axisU, chart.axisV);
    const h = dotQ(normal, diff(lamp, chart.center));
    const support = incidence[i].sheet.support,
      sign = integerDot(support, light);
    const clear = incidence.every(
      (other, j) => i === j || other.vertices.every((p) => integerDot(support, p) * sign <= 0n),
    );
    return traces.map((trace, side) => {
      if (trace.planeDirect || trace.laws?.length) return trace;
      const base = trace.exactConstant ?? emission[i].exactConstant;
      if (!base) return trace;
      const toward = side ? h.n < 0n : h.n > 0n;
      const lit = !trace.exactConstant && toward && pose.lampRGB.some((v) => v > 0);

      const display = lampExpression(
        base,
        pose.shapes[i].color,
        pose.lampRGB,
        h,
        normal,
        lit ? (clear ? 'clear' : 'partial') : 'blocked',
      );
      return {
        ...trace,
        planeDirect: {
          ...display,
          ...(lit && !clear ? { masks: shadowForms(incidence, i, light) } : {}),
          indirect: [
            [0, 0],
            [0, 0],
            [0, 0],
          ],
        },
      };
    });
  });
}

function directLaw(pair, pose, emission, i, side) {
  const chart = pair.charts[i],
    color = pose.shapes[i].color;
  const base = emission[i].exactConstant;
  if (!base) return null;
  const lamp = pose.lightPosition.map(exact),
    delta = diff(lamp, chart.center);
  const normal = pair.normals[i].map((x) => (side ? subQ(zero, x) : x));
  const h = dotQ(normal, delta);
  let visibility = 'blocked';
  if (h.n > 0n && pose.lampRGB.some((x) => x)) {
    const blockers = pair.blockers?.[i] ?? pair.edges[i].map((edge) => pose.shapes[edge.source]);
    const masks = blockers.map((other) =>
      pair.skew
        ? skewLampVisibility(pose.shapes[i], other, lamp, pair.domains?.[i])
        : lampVisibility(chart, sheetChart(other), lamp, normal),
    );
    if (!masks.includes('blocked')) {
      const partial = masks.filter((m) => m === 'partial').length;
      // Several partial shadows can cover a whole receiver jointly.
      if (partial > 1) return null;
      visibility = partial ? 'partial' : 'clear';
    }
  }
  const display = lampExpression(base, color, pose.lampRGB, h, normal, visibility);
  if (visibility === 'blocked') return { bounds: base.map((q) => [q, q]), display };
  const endpoints = [false, true].map((far) =>
    [chart.axisU, chart.axisV].reduce((p, axis) => {
      const projection = divQ(dotQ(axis, delta), dotQ(axis, axis));
      const k = far ? (projection.n >= 0n ? exact(-1) : one) : max(exact(-1), min(one, projection));
      return offset(p, axis, k);
    }, chart.center),
  );
  const lifted = endpoints.map((p) =>
    squaredLamp(p, normal, undefined, pose.lightPosition, color, pose.lampRGB).map((v) =>
      range.sqrt(range.interval(v)),
    ),
  );
  if (lifted.flat(2).some((x) => !Number.isFinite(x))) return null;
  const bounds = base.map((q, c) => [
    visibility === 'clear' ? addQ(q, exact(Math.max(0, lifted[1][c][0]))) : q,
    addQ(q, exact(lifted[0][c][1])),
  ]);
  return { bounds, display };
}

// Eliminate the independent leaf amplitudes into the common face, then lift.
function starSolve(pair, weights, rhs) {
  const { center, others } = pair;
  let det = one,
    drive = rhs[center];
  for (const [k, j] of others.entries()) {
    const out = weights[center][k];
    det = subQ(det, mulQ(out, weights[j][0]));
    drive = addQ(drive, mulQ(out, rhs[j]));
  }
  if (det.n <= 0n) return null;
  const root = divQ(drive, det);
  return rhs.map((e, i) => (i === center ? root : addQ(e, mulQ(weights[i][0], root))));
}

export function settleParallelRelationship(pair, pose, emission, budget) {
  const direct = emission.map((_, i) => [0, 1].map((side) => directLaw(pair, pose, emission, i, side)));
  if (direct.flat().some((v) => !v)) return null;
  const drives = direct.map((v, i) => v[pair.edges[i][0].law.receivingSide].bounds);
  const coefficients = pair.edges.map((edges) => edges.map(() => []));
  const residuals = drives.map(() => []),
    errors = drives.map(() => []);
  for (let c = 0; c < 3; c++) {
    const rho = pose.shapes.map((s) => exact(s.color[c]));
    const drive = drives.map((d) => middle(d[c]));
    const weights = (key) => pair.edges.map((edges, i) => edges.map((e) => mulQ(rho[i], e[key])));
    const upper = weights('high');
    const amp = starSolve(pair, weights('mean'), drive);
    if (!amp) return null;
    const variation = pair.edges.map((edges, i) =>
      edges.reduce(
        (sum, e, k) => {
          const weight = mulQ(rho[i], amp[e.source]);
          coefficients[i][k].push(weight);
          return addQ(sum, mulQ(weight, e.deviation));
        },
        radius(drives[i][c], drive[i]),
      ),
    );
    const residual = pair.edges.map((edges, i) =>
      edges.reduce((sum, e, k) => addQ(sum, mulQ(upper[i][k], variation[e.source])), zero),
    );
    const error = starSolve(pair, upper, residual);
    if (!error || error.some((v) => subQ(v, budget).n > 0n)) return null;
    for (let i = 0; i < drives.length; i++) {
      errors[i].push(range.interval(error[i])[1]);
      residuals[i].push(range.interval(residual[i])[1]);
    }
  }
  const sides = pair.edges.map((edges, i) =>
    direct[i].map(({ display }, side) => ({
      supplied: true,
      planeDirect: {
        ...display,
        indirect: [0, 1, 2].map((c) =>
          edges.reduce(
            (v, e, k) =>
              e.law.receivingSide === side
                ? range.add(
                    v,
                    range.mul(
                      [range.interval(e.bounds[0])[0], range.interval(e.bounds[1])[1]],
                      range.interval(coefficients[i][k][c]),
                    ),
                  )
                : v,
            [0, 0],
          ),
        ),
      },
      laws: edges.flatMap((e, k) =>
        e.law.receivingSide === side
          ? [
              {
                ...e.law,
                gainRGB: coefficients[i][k],
                coefficientRanges: coefficients[i][k].map(range.interval),
              },
            ]
          : [],
      ),
    })),
  );
  return {
    sides,
    certificate: {
      method:
        drives.length === 2
          ? 'two finite-aperture feedback moments'
          : 'common-plane aperture feedback moments',
      moments: drives.length,
      directedRelationships: 2 * pair.others.length,
      residualRGB: residuals,
      settledErrorRGB: errors,
      absoluteBudget: range.interval(budget)[1],
    },
  };
}

// Clipping by the two supporting planes gives independent optical domains.
// Disjoint coplanar leaves share a clipped common sheet and exchange no light
// directly. Each nonempty sign pair therefore has the same star Schur solve.
export function horizonRelationship(pose, geometry, emission, budget, cache) {
  if (geometry.some((g) => !g.sheet)) return null;
  const center = commonFace(pose.shapes);
  if (center === undefined) return null;
  const charts = pose.shapes.map(sheetChart),
    normals = charts.map((c) => crossQ(c.axisU, c.axisV));
  if (charts.some((c) => dotQ(c.axisU, c.axisV).n)) return null;
  const others = charts.map((_, i) => i).filter((i) => i !== center);
  const keys = charts.map((c) => [...c.center, ...c.axisU, ...c.axisV].map((q) => q.n + '/' + q.d).join(' '));
  const programs = new Map(),
    groups = new Map();
  for (const j of others) {
    const key = keys[center] + '|' + keys[j];
    let pair = cache?.horizon?.get(key);
    if (!pair) {
      // Every other sheet is coplanar with a disjoint endpoint. Additional
      // leaves cannot change the open chords between these two rectangles.
      const shapes = [pose.shapes[center], pose.shapes[j]];
      const geom = [geometry[center], geometry[j]].map((g, i) => ({ ...g, owner: i }));
      pair = [0, 1].map((i) => horizonApertures(shapes, geom, i, 1 - i));
      if (pair.some((p) => !p?.length)) return null;
    }
    programs.set(key, pair);
    const flip = dotQ(normals[j], normals[others[0]]).n < 0n ? 1 : 0;
    for (const first of pair[0]) {
      const second = pair[1].find(
        (l) => l.sourceSide === first.receivingSide && l.receivingSide === first.sourceSide,
      );
      if (!second) return null;
      const domain = first.receivingSide + ',' + (first.sourceSide ^ flip);
      if (!groups.has(domain)) groups.set(domain, []);
      groups.get(domain).push({ j, first, second });
    }
  }
  if (cache) cache.horizon = programs;
  const sides = charts.map(() => [0, 1].map(() => ({ supplied: true, laws: [] })));
  const errors = charts.map(() => [0, 0, 0]),
    defects = charts.map(() => [0, 0, 0]);
  const blockers = charts.map((_, i) =>
    i === center ? others.map((j) => pose.shapes[j]) : [pose.shapes[center]],
  );
  const domains = [];
  const edge = (law, source) => {
    const bounds = law.activeBounds,
      mean = middle(bounds);
    return { source, law, bounds, mean, high: bounds[1], deviation: radius(bounds, mean) };
  };
  for (const group of groups.values()) {
    const ids = [center, ...group.map((g) => g.j)];
    const edges = [group.map((g, k) => edge(g.first, k + 1)), ...group.map((g) => [edge(g.second, 0)])];
    const pair = {
      charts: ids.map((i) => charts[i]),
      normals: ids.map((i) => normals[i]),
      edges,
      center: 0,
      others: group.map((_, i) => i + 1),
      domains: edges.map((row) => row[0].law.domain),
      blockers: ids.map((i) => blockers[i]),
      skew: true,
    };
    const settled = settleParallelRelationship(
      pair,
      { ...pose, shapes: ids.map((i) => pose.shapes[i]) },
      ids.map((i) => emission[i]),
      budget,
    );
    if (!settled) return null;
    const traceSides = edges.map((row) => row[0].law.receivingSide);
    for (const [local, i] of ids.entries()) {
      const side = traceSides[local];
      sides[i][side].laws.push(...settled.sides[local][side].laws);
      for (let k = 0; k < 3; k++) {
        errors[i][k] = Math.max(errors[i][k], settled.certificate.settledErrorRGB[local][k]);
        defects[i][k] = Math.max(defects[i][k], settled.certificate.residualRGB[local][k]);
      }
    }
    domains.push(ids.map((id, k) => [id, traceSides[k]]));
  }
  const whole = { charts, normals, skew: true, blockers };
  for (const [i, traces] of sides.entries())
    for (const [side, trace] of traces.entries()) {
      const direct = directLaw(whole, pose, emission, i, side);
      if (!direct) continue;
      const indirect = [0, 1, 2].map((k) =>
        trace.laws.reduce(
          (sum, l) => range.add(sum, range.mul([0, range.interval(l.bounds[1])[1]], l.coefficientRanges[k])),
          [0, 0],
        ),
      );
      trace.planeDirect = { ...direct.display, indirect };
    }
  return {
    sides,
    certificate: {
      method: 'oriented finite-aperture feedback',
      domains,
      moments: domains.reduce((n, d) => n + d.length, 0),
      directedRelationships: domains.reduce((n, d) => n + 2 * (d.length - 1), 0),
      residualRGB: defects,
      settledErrorRGB: errors,
      absoluteBudget: range.interval(budget)[1],
    },
  };
}

// Enclose a whole projected interval of one planar trace in linear radiance.
// The camera intersection is fractional-linear on a visible row and has
// positive depth throughout, so its endpoint coordinate ranges contain it.
export function planeDirectRange(trace, position, lamp, knownVisibility) {
  const direct = trace.planeDirect;
  if (!direct) return null;
  const values = direct.base.slice();
  const visibility =
    knownVisibility ?? (direct.masks ? coneVisibility(direct.masks, position) : direct.visibility);
  if (visibility !== 'blocked') {
    let r2 = [0, 0];
    for (let k = 0; k < 3; k++) {
      const d = range.add(position[k], [-lamp[k], -lamp[k]]);
      const sq = range.mul(d, d);
      r2 = range.add(r2, [Math.max(0, sq[0]), sq[1]]);
    }
    if (r2[0] <= 0) return null;
    const den = range.mul(r2, range.sqrt(r2));
    for (let k = 0; k < 3; k++) {
      const v = range.div(direct.numerator[k], den);
      values[k] = range.add(values[k], visibility === 'clear' ? v : [0, v[1]]);
    }
  }
  return values;
}
export function planeTraceRange(trace, position, direct, fast = true) {
  const values = direct.slice();
  if (trace.panelGroups) {
    const b = panelRange(trace.panelGroups, position, trace.planeDirect.power, fast);
    if (!b) return null;
    for (let k = 0; k < 3; k++) values[k] = range.add(values[k], b[k]);
  }
  for (const law of trace.laws ?? []) {
    const gain =
      law.kind === 'polygon-aperture' ? polygonRange(law, position) : clearRectangleRange(law, position);
    if (!gain) return null;
    for (let k = 0; k < 3; k++) values[k] = range.add(values[k], range.mul(gain, law.coefficientRanges[k]));
  }
  return values;
}

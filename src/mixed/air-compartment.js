// Photons in this component enter through the given pane and stop on
// reaching a material. Every straight leg between points of the convex
// host lies in its closure, however many air scatters precede reception.
import { exact as Q, addQ, subQ, mulQ, absQ, crossQ } from '../authored-scalar.js';
import { currentEdges, sheetChart } from '../sheet-geometry.js';
import { interval as I, mul, add } from '../elementary-interval.js';
import { closedBoxes } from './glazed-enclosures.js';
import { compartmentColor, compartmentPanels, occupiedArea } from './sealed-matte-region.js';
const axes = [0, 1, 2],
  zero = Q(0);
const cmp = (a, b) => {
  const v = a.n * b.d - b.n * a.d;
  return v > 0n ? 1 : v < 0n ? -1 : 0;
};
const min = (a, b) => (cmp(a, b) < 0 ? a : b),
  max = (a, b) => (cmp(a, b) > 0 ? a : b);
function bounds(chart) {
  return axes.map((j) => {
    const w = addQ(absQ(chart.axisU[j]), absQ(chart.axisV[j]));
    return [subQ(chart.center[j], w), addQ(chart.center[j], w)];
  });
}
function inside(inner, outer) {
  return axes.every((j) => cmp(inner[j][0], outer[j][0]) >= 0 && cmp(inner[j][1], outer[j][1]) <= 0);
}
function inBox(b, d, box, pointwise) {
  return (
    inside(b, box) &&
    axes.every((j) => cmp(b[j][pointwise ? 0 : 1], box[j][0]) > 0 || d[j] > 0) &&
    axes.every((j) => cmp(b[j][pointwise ? 1 : 0], box[j][1]) < 0 || d[j] < 0)
  );
}
const sharedCuts = new WeakMap();
// The cache owns one geometry revision. Moving exterior lights, changing
// their spectra or moving rounded slats leaves these opaque cuts intact.
export function airCompartments(room, cache) {
  let geometryKey;
  if (cache) {
    const shapes = room.rectangles
      .filter(compartmentColor)
      .map((r) => [r.center, r.axisU, r.axisV, currentEdges(r)]);
    geometryKey = JSON.stringify([room.media[0].center, room.media[0].half, shapes]);
    if (cache.key === geometryKey) return cache.operation;
    const peer = sharedCuts.get(room.media[0]);
    if (peer?.key === geometryKey) {
      cache.key = geometryKey;
      cache.operation = peer.operation;
      return peer.operation;
    }
  }
  const med = room.media[0],
    whole = axes.map((j) => [subQ(Q(med.center[j]), Q(med.half[j])), addQ(Q(med.center[j]), Q(med.half[j]))]);
  const panels = compartmentPanels(room),
    sealed = closedBoxes(panels.ranked, false).map(({ lo, hi }) =>
      axes.map((j) => [panels.positions[j][lo[j]], panels.positions[j][hi[j]]]),
    );
  const planes = new Map();
  const faceKey = (j, c) => [j, c.n, c.d].join('/');
  for (const panel of panels.panes) {
    const j = panel.axis,
      c = panel.b[j][0],
      key = faceKey(j, c);
    if (!planes.has(key)) planes.set(key, { j, c, faces: [] });
    planes.get(key).faces.push(panel.b);
  }
  function faceGap(box, j, c) {
    const tangent = axes.filter((i) => i !== j);
    const masks = (planes.get(faceKey(j, c))?.faces ?? [])
      .map((face) => tangent.map((i) => [max(box[i][0], face[i][0]), min(box[i][1], face[i][1])]))
      .filter((mask) => mask.every(([l, h]) => cmp(l, h) < 0));
    const area = tangent.reduce((v, k) => mulQ(v, subQ(box[k][1], box[k][0])), Q(1));
    const covered = occupiedArea(masks),
      gap = subQ(area, covered);
    return { covered: covered.n > 0n, gap: gap.n ? I(gap)[1] : 0 };
  }
  const cuts = [...planes.values()]
    .filter(({ j, c }) => cmp(c, whole[j][0]) > 0 && cmp(c, whole[j][1]) < 0)
    .map(({ j, c }) => ({ j, c, gap: faceGap(whole, j, c).gap }));
  // Opposed physical caps and their lateral walls delimit a continuous
  // control volume. Lifting a cap opens side strips even when no single
  // face contains all the openings.
  const compartments = [],
    keys = new Set();
  for (const lower of panels.panes)
    for (const upper of panels.panes) {
      const j = lower.axis;
      if (upper.axis !== j || cmp(lower.b[j][0], upper.b[j][0]) >= 0) continue;
      const transverse = axes.filter((k) => k !== j);
      if (
        transverse.some(
          (k) => cmp(lower.b[k][1], upper.b[k][0]) <= 0 || cmp(upper.b[k][1], lower.b[k][0]) <= 0,
        )
      )
        continue;
      // An edited cap can have a different exact footprint. Use each native
      // side plane in turn and charge every uncovered part of either cap.
      for (const base of [lower, upper]) {
        const box = base.b.map((r, i) => (i === j ? [lower.b[j][0], upper.b[j][0]] : r));
        if (transverse.some((k) => !box[k].some((c) => planes.has(faceKey(k, c))))) continue;
        const key = box
          .flat()
          .map((v) => v.n + '/' + v.d)
          .join(',');
        if (keys.has(key)) continue;
        keys.add(key);
        const openings = [];
        const sides = new Set();
        for (const k of axes)
          for (const [edge, c] of box[k].entries()) {
            const f = faceGap(box, k, c);
            if (k !== j && f.covered) sides.add(k);
            if (f.gap) openings.push({ j: k, s: edge === 0 ? 1 : -1, gap: f.gap });
          }
        if (sides.size === 2 && openings.length) compartments.push({ box, openings });
      }
    }
  // Each source aperture gets its own side of each cut. Another aperture
  // can genuinely light the far side without weakening this certificate.
  function forGate(gate) {
    const g = bounds(sheetChart(gate)),
      eligible = inside(g, whole)
        ? cuts.flatMap((cut) => {
            const s = cmp(g[cut.j][1], cut.c) < 0 ? 1 : cmp(g[cut.j][0], cut.c) > 0 ? -1 : 0;
            return s ? [{ ...cut, s }] : [];
          })
        : [];
    // This tagged light stops at the first material. An internal solid or
    // independent emitter does not open a route for the outside entrance.
    const outside = sealed.filter((box) =>
      axes.some((j) => cmp(g[j][1], box[j][0]) < 0 || cmp(g[j][0], box[j][1]) > 0),
    );
    const cavities = compartments.filter(({ box }) =>
      axes.some((j) => cmp(g[j][1], box[j][0]) < 0 || cmp(g[j][0], box[j][1]) > 0),
    );
    const outer = outside.map((box) => box.map(([lo, hi]) => [I(lo)[0], I(hi)[1]]));
    const closedCuts = eligible.filter((c) => !c.gap);
    function separates(c, b, d, pointwise) {
      const a = cmp(b[c.j][0], c.c),
        z = cmp(b[c.j][1], c.c);
      return c.s > 0
        ? a >= 0 && ((pointwise ? a : z) > 0 || d[c.j] > 0)
        : z <= 0 && ((pointwise ? z : a) < 0 || d[c.j] < 0);
    }
    function dark(b, d, pointwise = false) {
      if (outside.some((box) => inBox(b, d, box, pointwise))) return true;
      return inside(b, whole) && closedCuts.some((c) => separates(c, b, d, pointwise));
    }
    return {
      darkRay(p, d) {
        if (
          !closedCuts.length &&
          !outer.some((box) => axes.every((j) => p[j][0] >= box[j][0] && p[j][1] <= box[j][1]))
        )
          return false;
        if (!p.every((r) => r.every(Number.isFinite))) return false;
        return dark(
          p.map((r) => r.map(Q)),
          d.map((r) => (r[0] > 0 ? 1 : r[1] < 0 ? -1 : 0)),
          true,
        );
      },
      sheet(sheet, side, flux) {
        const chart = sheetChart(sheet),
          b = bounds(chart);
        const d = crossQ(chart.axisU, chart.axisV).map((v) => side * cmp(v, zero));
        if (!d.some(Boolean)) return;
        if (dark(b, d)) return { dark: true, power: [0, 0, 0], gap: 0 };
        const crossed = inside(b, whole) ? eligible.filter((c) => separates(c, b, d)) : [];
        const groups = crossed
          .map((c) => [c])
          .concat(cavities.filter((x) => inBox(b, d, x.box)).map((x) => x.openings));
        if (!groups.length) return;
        const power = [Infinity, Infinity, Infinity];
        let gap = Infinity;
        for (const group of groups) {
          const sum = [0, 0, 0];
          let measure = I(0);
          for (const c of group) {
            const density = flux(c.j, c.s);
            measure = add(measure, I(c.gap));
            for (const [i, L] of density.entries()) {
              const term = !Number.isFinite(L) || L < 0 ? Infinity : L === 0 ? 0 : mul(I(L), I(c.gap))[1];
              sum[i] =
                !Number.isFinite(term) || !Number.isFinite(sum[i])
                  ? Infinity
                  : term
                    ? add(I(sum[i]), I(term))[1]
                    : sum[i];
            }
          }
          gap = Math.min(gap, measure[1]);
          for (const i of axes) power[i] = Math.min(power[i], sum[i]);
        }
        return { dark: false, power, gap, cuts: groups.length };
      },
    };
  }
  const operation = {
    forGate,
    closedBoxes: sealed.length,
    planes: cuts.length,
    openCompartments: compartments.length,
    openingBoxes: () => compartments.map(({ box }) => box),
  };
  if (cache) {
    cache.key = geometryKey;
    cache.operation = operation;
    sharedCuts.set(med, { key: geometryKey, operation });
  }
  return operation;
}

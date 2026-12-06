// Exact coordinate ordering lets the existing six-face coverage proof
// distinguish an authored seam from an arbitrarily narrow physical opening.
import { closedBoxes } from './glazed-enclosures.js';
import { sheetChart } from '../sheet-geometry.js';
import { exact, absQ, addQ, subQ, mulQ, roundedNumber } from '../authored-scalar.js';
import { interval as I } from '../elementary-interval.js';
const axes = [0, 1, 2],
  compare = (a, b) => {
    const s = a.n * b.d - b.n * a.d;
    return s < 0n ? -1 : s > 0n ? 1 : 0;
  };
const key = (q) => q.n + '/' + q.d;
const max = (a, b) => (compare(a, b) > 0 ? a : b),
  min = (a, b) => (compare(a, b) < 0 ? a : b);
function sorted(qs) {
  return [...new Map(qs.map((q) => [key(q), q])).values()].sort(compare);
}
function edge(q) {
  const v = roundedNumber(q);
  return { q, band: compare(q, exact(v)) === 0 ? [v, v] : I(q) };
}
function inside(v, bound, sign) {
  const [l, h] = bound.band;
  if (sign > 0) {
    if (v > h) return true;
    if (v <= l) return false;
  } else {
    if (v < l) return true;
    if (v >= h) return false;
  }
  return sign * compare(exact(v), bound.q) > 0;
}
export function occupiedArea(rectangles) {
  let area = exact(0);
  const cuts = sorted(rectangles.flatMap((r) => r[0]));
  for (let i = 1; i < cuts.length; i++) {
    const [l, h] = [cuts[i - 1], cuts[i]];
    const intervals = rectangles
      .filter((r) => compare(r[0][0], l) <= 0 && compare(r[0][1], h) >= 0)
      .map((r) => r[1])
      .sort((a, b) => compare(a[0], b[0]));
    let span = exact(0),
      end;
    for (const [a, b] of intervals) {
      const start = end ? max(a, end) : a;
      if (compare(b, start) > 0) {
        span = addQ(span, subQ(b, start));
        end = b;
      }
    }
    area = addQ(area, mulQ(subQ(h, l), span));
  }
  return area;
}
export function compartmentColor(r) {
  const m = r.material;
  const color = !m || m.kind === 'diffuse' ? (m ? m.color : r.color) : m.kind === 'glossy' ? m.reflectance : undefined;
  if (!r.emission && color?.every((v) => v >= 0 && v < 1)) return color;
}
export function compartmentPanels(room) {
  const panes = room.rectangles.flatMap((r, i) => {
    const color = compartmentColor(r);
    if (!color) return [];
    const c = sheetChart(r);
    const dims = [c.axisU, c.axisV].map((v) =>
      v.filter((q) => q.n).length === 1 ? v.findIndex((q) => q.n) : -1,
    );
    if (dims.some((j) => j < 0) || dims[0] === dims[1]) return [];
    const b = axes.map((j) => {
      const w = addQ(absQ(c.axisU[j]), absQ(c.axisV[j]));
      return [subQ(c.center[j], w), addQ(c.center[j], w)];
    });
    return [{ i, axis: 3 - dims[0] - dims[1], b, kind: r.material?.kind ?? 'diffuse', color }];
  });
  const positions = axes.map((j) => sorted(panes.flatMap((p) => p.b[j])));
  const rank = positions.map((row) => new Map(row.map((q, i) => [key(q), i])));
  const ranked = panes.map((p) => ({
    axis: p.axis,
    lo: p.b.map((r, j) => rank[j].get(key(r[0]))),
    hi: p.b.map((r, j) => rank[j].get(key(r[1]))),
  }));
  return { panes, positions, ranked };
}
export function sealedMatteBoxes(room, obstacles) {
  if (
    !obstacles ||
    room.lampRGB?.some(Boolean) ||
    room.media?.some((m) => m.emission) ||
    [...(room.solids ?? []), ...(room.roundedBoxes ?? [])].some((b) => b.emission)
  )
    return [];
  const { positions, ranked } = compartmentPanels(room);
  const candidates = closedBoxes(ranked, false);
  // A source, an unmodelled solid, or a competing transmitting interface
  // touching the proposed enclosure prevents the darkness certificate.
  const hazards = obstacles.filter((o) => {
    if (o.receiver === undefined) return true;
    const r = room.rectangles[o.receiver];
    return r.emission || ['thinGlass', 'dielectric', 'subsurface'].includes(r.material?.kind);
  });
  return candidates.flatMap(({ lo, hi }) => {
    const b = axes.map((j) => [positions[j][lo[j]], positions[j][hi[j]]]);
    if (hazards.some((o) => b.every(([l, h], j) => o[j][1] >= I(l)[0] && o[j][0] <= I(h)[1]))) return [];
    return [b];
  });
}
export function sealedMatteRegions(room, obstacles) {
  const boxes = sealedMatteBoxes(room, obstacles);
  return (axis, sign, domain) => {
    if (axis === undefined || !boxes.length) return;
    const uv = axes.filter((j) => j !== axis),
      plane = domain[axis][0];
    const selected = boxes.flatMap((b) => {
      const a = compare(plane, b[axis][0]),
        z = compare(plane, b[axis][1]);
      if (a < 0 || z > 0 || (!a && sign < 0) || (!z && sign > 0)) return [];
      const rect = uv.map((j) => [max(b[j][0], domain[j][0]), min(b[j][1], domain[j][1])]);
      if (rect.some(([l, h]) => compare(l, h) > 0)) return [];
      return [{ rect, edges: uv.map((j) => b[j].map(edge)) }];
    });
    if (!selected.length) return;
    const total = uv.reduce((v, j) => mulQ(v, subQ(domain[j][1], domain[j][0])), exact(1));
    const remaining = subQ(total, occupiedArea(selected.map((s) => s.rect)));
    return {
      regions: selected.length,
      openArea: remaining.n ? I(remaining)[1] : 0,
      contains(cell) {
        return selected.some((s) =>
          uv.every((j, i) => inside(cell[j][0], s.edges[i][0], 1) && inside(cell[j][1], s.edges[i][1], -1)),
        );
      },
    };
  };
}

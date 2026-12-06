// Compile the existing ordered rectangle predicates. The index stores chart IDs only.
import { dot, sub } from "../../../src/cpu-geometry.js";

const bits = new DataView(new ArrayBuffer(8));
export function after(x) {
  if (x === 0) return Number.MIN_VALUE;
  bits.setFloat64(0, x);
  bits.setBigUint64(0, bits.getBigUint64(0) + (x > 0 ? 1n : -1n));
  return bits.getFloat64(0);
}
function interval(starts, x) {
  let lo = 0,
    hi = starts.length;
  while (lo < hi) {
    const mid = (lo + hi) >>> 1;
    if (starts[mid] <= x) lo = mid + 1;
    else hi = mid;
  }
  return lo - 1;
}
const clip = (v) => Math.max(-1, Math.min(1, v));
function cuts(rectangles, axis) {
  return [...new Set(rectangles.flatMap((r) => r.slice(axis, axis + 2)))].sort(
    (a, b) => a - b,
  );
}
function indexSide(charts, stats) {
  // A closed upper comparison is equivalent on binary64 to an open comparison
  // at its successor. Overlap retains the frozen packet's original priority.
  const rects = charts.map(({ bounds: [a, b, c, d] }, i) => [
    a - 1e-12,
    after(b + 1e-12),
    c - 1e-12,
    after(d + 1e-12),
    i,
  ]);
  const table=orderedRectangleTable(rects);
  stats.numeric_bytes+=12*(table.xs.length+table.rows.reduce((n,r)=>n+r.vs.length,0));
  stats.chart_references+=charts.length;
  stats.profiles+=table.rows.length;
  return bindOrderedRectangles(table,charts);
}

export function orderedRectangleTable(rects) {
  const us = cuts(rects, 0),
    rows = [],
    profiles = new Map();
  const starts = [],
    rowIds = [];
  for (const u of us) {
    const active = rects.filter((r) => r[0] <= u && u < r[1]);
    const key = active.map(r=>r.slice(2).join(",")).join("/");
    let id = profiles.get(key);
    if (id === undefined) {
      const vs = [],
        winners = [];
      for (const v of cuts(active, 2)) {
        const c = active.find((r) => r[2] <= v && v < r[3]);
        const winner = c?.[4] ?? -1;
        if (winner !== (winners.at(-1) ?? -1)) {
          vs.push(v);
          winners.push(winner);
        }
      }
      id = rows.length;
      profiles.set(key, id);
      rows.push({ vs, ids:winners });

    }
    if (id !== rowIds.at(-1)) {
      starts.push(u);
      rowIds.push(id);
    }
  }
  return {xs:starts,ids:rowIds,rows};
}

export function bindOrderedRectangles(table,charts) {
  const xs=Float64Array.from(table.xs),ids=Uint32Array.from(table.ids);
  const rows=table.rows.map(r=>({vs:Float64Array.from(r.vs),ids:Int32Array.from(r.ids)}));
  return (u, v) => {
    const col = interval(xs, u);
    if (col < 0) return undefined;
    const row = rows[ids[col]],
      j = interval(row.vs, v);
    return j < 0 ? undefined : charts[row.ids[j]];
  };
}

export function sheetChartIndex(w, packet, original) {
  const start = performance.now();
  const groups = w.faces.map(() => [[], []]);
  for (const c of packet.charts) {
    if (!c.axes && !c.buried) groups[c.owner][Number(c.sign < 0)].push(c);
  }
  const stats = {
    sides: 0,
    profiles: 0,
    numeric_bytes: 0,
    chart_references: 0,
  };
  const sides = groups.map((pair, i) =>
    pair.map((charts, side) => {
      if (
        charts.length <= 1 ||
        packet.occupiedVolumes?.[i]?.length ||
        packet.dark[i][side].length ||
        charts.some(
          (c) => c.polarSheet || c.uvQuad || !c.bounds?.every(Number.isFinite),
        )
      )
        return null;
      stats.sides++;
      return indexSide(charts, stats);
    }),
  );
  const locate = (id, p, n) => {
    const f = w.faces[id];
    if (f) {
      const index = sides[id][Number(!(dot(f.normal, n) > 0))];
      if (index) {
        const d = sub(p, f.center),
          u = dot(d, f.dualU),
          v = dot(d, f.dualV);
        const c = index(u, v);
        if (c) {
          if (c.dead) return null;
          const [a, b, d, e] = c.bounds;
          return [
            c,
            clip((2 * u - a - b) / (b - a)),
            clip((2 * v - d - e) / (e - d)),
          ];
        }
      }
    }
    return original(id, p, n);
  };
  return { locate, stats: { ...stats, compile_ms: performance.now() - start } };
}

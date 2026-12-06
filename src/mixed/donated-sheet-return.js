// The seed has exactly one preceding diffuse donation. On a clear pair of
// material ports the same positive drive survives every B -> A -> B return.
// Only the final B -> receiver flight depends on the observation.
import { interval as I, add, mul, div, sqrt, beerEnclosure } from '../elementary-interval.js';
import { clippedSheetPower, sheetAirLower } from './sheet-clipped-power.js';
import { sheetExchangeGeometry } from './sheet-donation.js';
import { clearParallelReturn } from './clear-parallel-return.js';
import { clearCornerReturn } from './clear-corner-return.js';
import { parallelSpatialReturn } from './parallel-spatial-return.js';
import { clearBoxFlight } from './convex-flight-clearance.js';
import { rectanglePupil, minimumPupil } from './sheet-pupil.js';

const axes = [0, 1, 2],
  zero = () => [0, 0, 0],
  sub = (a, b) => add(a, [-b[1], -b[0]]);
const lower = (a, b) => (a && b ? Math.max(0, mul(I(a), I(b))[0]) : 0);
// On a clear pair, restrict the direct source to its actual lit parts of B.
// Bound each disjoint illuminated footprint over the entire receiving face.
function clearFootprintSeed(op, face, box, work) {
  const out = zero();
  if (!op.operands) return out;
  const { foot, color, sigma } = op.operands,
    g = op.geometry;
  const h = g.height(face);
  if (h[0] <= 0) return out;
  for (const row of foot.lower) {
    work.sourceRectangles++;
    const clip = row.box.map((r, j) =>
      j === g.a ? r : [Math.max(r[0], box[j][0]), Math.min(r[1], box[j][1])],
    );
    if (g.uv.some((j) => clip[j][0] >= clip[j][1])) continue;
    work.sharedRectangles++;
    const F = minimumPupil(clip,g.a,g.b,g.sign,face,g.height,sigma);
    for (const c of axes) {
      const v = lower(lower(F[c], row.unit[c]),color[c]);
      if (v) out[c] = Math.max(0, add(I(out[c]), I(v))[0]);
    }
  }
  return out;
}
export function donatedSheetReturns(room, rows, obstacles, sigma, sheets, cache) {
  const start = performance.now();
  const ports = [],
    work = { pairs: 0, clear: 0, exposureReads: 0, sourceRectangles: 0, sharedRectangles: 0, positive: 0 };
  const sides = new Map(rows.map((t) => [t.s.id + ',' + t.s.side, t]));
  for (const a of rows) {
    if (!a.s.within || a.s.law) continue;
    for (const link of a.sheetDonors) {
      const b = sides.get(link.id + ',' + link.side);
      if (!b?.d || b.s.law) continue;
      work.pairs++;
      const port =
        a.d.axis === b.d.axis
          ? clearParallelReturn(room, a.d, b.d, a.d, obstacles, sigma)
          : clearCornerReturn(a.d, b.d, link.op.geometry.blocks, sigma);
      if (!port) continue;
      work.clear++;
      work.exposureReads++;
      const seed = a.firstDonation(port.face);
      const box = port.otherFace ?? port.face.map((r, j) => (j === b.d.axis ? b.d.box[j] : r));
      const shared = clearFootprintSeed(link.op, port.face, box, work);
      for (const c of axes) seed[c] = Math.max(seed[c], shared[c]);
      const field = seed.map((s, c) => {
        const v = lower(s, port.incoming[c]),
          den = sub(I(1), I(port.loop[c]));
        return v && den[0] > 0 ? Math.max(0, div(I(v), den)[0]) : 0;
      });
      const spatial = parallelSpatialReturn(link.op, port.face, box, b.d.color, port.loop);
      if (!field.some(Boolean) && !spatial) continue;
      ports.push({
        a: a.s.id,
        aSide: a.s.side,
        b: b.s.id,
        side: b.s.side,
        box,
        sourceFace: port.face,
        incoming: port.incoming,
        seed,
        field,
        spatial,
        loop: port.loop,
      });
      work.positive++;
    }
  }
  // Pool the physical returns on each last material before pricing their
  // common outgoing flight. Overlapping ports carry disjoint path classes.
  const groups = new Map();
  for (const port of ports) {
    const key = port.b + ',' + port.side;
    if (!groups.has(key)) groups.set(key, []);
    groups.get(key).push({ box: port.box, unit: port.field, spatial: port.spatial, port });
  }
  const measures = new WeakMap();
  work.collectionLaws = 0;
  work.additionalRelationships = 0;
  work.geometryTrials = 0;
  for (const t of rows) {
    if (!t.s.within || t.d?.axis === undefined || t.s.law) continue;
    const terms = [];
    // At B itself the last donor is A. These odd-length histories are
    // disjoint from appending another flight to a port below.
    for (const { port } of groups.get(t.s.id + ',' + t.s.side) ?? []) {
      const tangents = axes.filter((j) => j !== t.d.axis);
      terms.push({
        key: port.a + ',' + port.aSide,
        read: {
          lower(cell) {
            if (!tangents.every((j) => cell[j][0] >= port.box[j][0] && cell[j][1] <= port.box[j][1]))
              return zero();
            const image = port.spatial?.at(cell);
            return image ? port.field.map((v, c) => Math.max(v, image[c])) : port.field;
          },
        },
      });
    }
    for (const [key, lower] of groups) {
      const donor = sides.get(key);
      const prior = t.sheetDonors.find((d) => d.id === donor.s.id && d.side === donor.s.side)?.op.geometry;
      const address = [donor.s.id, donor.s.side, t.s.id, t.s.side].join(',');
      let g = prior ?? cache?.current.get(address);
      if (!g) {
        work.geometryTrials++;
        g = sheetExchangeGeometry(
          room,
          donor.d,
          t.d,
          obstacles,
          cache?.previous?.get(address),
          undefined,
          sheets,
        );
        if (g) {
          cache?.current.set(address, g);
          work.additionalRelationships++;
        }
      }
      if (!g) continue;

      const extent = axes.map((j) => [
        Math.min(...lower.map((r) => r.box[j][0])),
        Math.max(...lower.map((r) => r.box[j][1])),
      ]);
      const blocks = g.blocks.filter((b) => !clearBoxFlight(extent, g.targetBox, [b]));
      const shadows = (cell, h) => blocks.map((b) => g.shadow(b, cell, h, extent)).filter(Boolean);
      const field = clippedSheetPower(
        g,
        { lower },
        sheetAirLower(extent, g.targetBox, sigma),
        t.s.color,
        shadows,
        measures,
      );
      if (!field.entries) continue;
      // On its own certified port the entire last aperture is clear.
      const own = lower
        .filter((r) => r.port.a === t.s.id && r.port.aSide === t.s.side)
        .map((r) => {
          const f = r.port.sourceFace;
          const D = sqrt(
            f.reduce((s, q, j) => {
              const d = sub(q, r.box[j]),
                y = I(Math.max(-d[0], d[1]));
              return add(s, mul(y, y));
            }, I(0)),
          )[1];
          const throughput = sigma.map((s, c) =>
            Math.max(0, mul(I(t.s.color[c]), beerEnclosure(mul(I(D), s)[1]))[0]),
          );
          return { f, box: r.box, throughput, spatial: r.spatial, unit: r.unit };
        });
      const read = own.length
        ? {
            lower(cell) {
              const integral = field.lower(cell),
                clear = zero();
              for (const { f, box, throughput, spatial, unit } of own) {
                if (!cell.every((r, j) => j === g.b || (r[0] >= f[j][0] && r[1] <= f[j][1]))) continue;
                const h = g.height(cell),
                  F = rectanglePupil(box, g.a, g.b, g.sign, cell, h)[0];
                if (!F) continue;
                const image = spatial?.at(cell, true);
                for (const c of axes) {
                  const value = Math.max(unit[c], image?.[c] ?? 0);
                  clear[c] = Math.max(0, add(I(clear[c]), mul(mul(I(F), I(throughput[c])), I(value)))[0]);
                }
              }
              return integral.map((v, c) => Math.max(v, clear[c]));
            },
          }
        : field;
      terms.push({ key, read });
    }
    work.collectionLaws += terms.length;
    if (terms.length)
      t.donatedReturn = (cell, owners) =>
        terms.reduce((sum, { key, read }) => {
          if (owners && !owners.has(key)) return sum;
          const rgb = read.lower(cell);
          return sum.map((v, c) => (rgb[c] ? Math.max(0, add(I(v), I(rgb[c]))[0]) : v));
        }, zero());
  }
  work.ms = performance.now() - start;
  return { work, ports };
}

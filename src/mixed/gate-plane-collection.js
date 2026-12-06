// Pull a finite axial receiving plane into the original emitting aperture.
// Its longitudinal limits are affine in the conserved short intercept.
// Each competing material restricts this same incoming measure.
import { interval as I, add, mul, div, beerEnclosure } from '../elementary-interval.js';
import { currentEdges, sheetChart } from '../sheet-geometry.js';
import { exact, absQ, addQ, subQ } from '../authored-scalar.js';
import { compartmentPanels } from './sealed-matte-region.js';
import { closedBoxes } from './glazed-enclosures.js';
import { diffuseExitAperture } from './diffuse-exit-aperture.js';
import { windowMatteRadiance } from './window-matte-radiance.js';
import { prepareFirstDiffuse, firstDiffuseCollector } from './first-diffuse-collector.js';
import { closedFirstArrival } from './closed-first-arrival.js';
import { obstacleBoxes } from './clear-air-volume.js';

const neg = (q) => [-q[1], -q[0]],
  sub = (a, b) => add(a, neg(b));
const absmax = (q) => Math.max(-q[0], q[1]);
const intersect = (a, b) => [Math.max(a[0], b[0]), Math.min(a[1], b[1])];
const dims = [0, 1, 2],
  scalar = (q) => q[0] / 2 + q[1] / 2;
function sheetBox(s) {
  const c = sheetChart(s);
  const spans = [c.axisU, c.axisV].map((v) =>
    v.filter((q) => q.n).length === 1 ? v.findIndex((q) => q.n) : -1,
  );
  if (spans.includes(-1) || spans[0] === spans[1]) return;
  return dims.map((j) => {
    const h = addQ(absQ(c.axisU[j]), absQ(c.axisV[j]));
    return [subQ(c.center[j], h), addQ(c.center[j], h)];
  });
}
// Retain detached geometric bounds. Owner indices are assigned in the new
// scene order, and blocking eligibility is evaluated on the current material.
export function flightGeometryKey(inputs) {
  return JSON.stringify(inputs, (_key, v) => (typeof v === 'bigint' ? { integer: v.toString() } : v));
}
// Use the same native support functions for entrance, clearance and
// interior transport. Only the scene-local sheet owner changes on reorder.
export function flightDomains(room, cache) {
  if (cache?.domains) return cache.domains;
  const geometry = [],
    obstacles = [],
    rectangles = [],
    opaque = [];
  for (const kind of ['rectangles', 'solids', 'roundedBoxes']) {
    for (const body of room[kind] ?? []) {
      let inputs;
      if (kind === 'rectangles') inputs = [body.center, body.axisU, body.axisV, currentEdges(body)];
      else if (kind === 'solids') inputs = [body.vertices];
      else
        inputs = [
          body.center,
          body.axes,
          body.halfSize,
          body.radius,
          body.definition,
          body.material?.kind === 'dielectric',
        ];
      const key = flightGeometryKey([kind, ...inputs]);
      let row = cache?.planeRows.get(key);
      if (!row) {
        row = cache?.previousPlanes?.get(key);
        if (row) {
          cache.planeReuse++;
        } else {
          const single = { rectangles: [], solids: [], roundedBoxes: [], [kind]: [body] };
          const b = obstacleBoxes(single)?.[0];
          if (!b) return;
          row = {
            obstacle: b,
            bounds: b.map((r) => r.slice()),
            sheet: kind === 'rectangles' ? sheetBox(body) : undefined,
          };
          if (cache) cache.planeBuild++;
        }
        cache?.planeRows.set(key, row);
      }
      geometry.push(row.bounds);
      const box = row.obstacle;
      obstacles.push(
        kind === 'rectangles' ? Object.assign(box.slice(), box, { receiver: rectangles.length }) : box,
      );
      if (kind === 'rectangles') {
        rectangles.push(row.sheet);
        // Keep the eligibility law owned by compartmentPanels. This signature
        // may cause an extra rebuild on a color edit, never a stale proof.
        if (!body.emission) opaque.push([key, body.material, body.color]);
      }
    }
  }
  const domains = { geometry, rectangles, obstacles, opaque };
  if (cache) cache.domains = domains;
  return domains;
}
function preparePlaneGeometry(room, cache) {
  const domains = flightDomains(room, cache);
  if (!domains) return;
  const { geometry, rectangles, opaque } = domains;
  const signature = flightGeometryKey(opaque);
  let chambers;
  if (cache?.resident.chambers?.signature === signature) {
    chambers = cache.resident.chambers.boxes;
    cache.chamberReuse++;
  } else {
    const { positions, ranked } = compartmentPanels(room);
    chambers = closedBoxes(ranked, false).map(({ lo, hi }) =>
      dims.map((j) => [positions[j][lo[j]], positions[j][hi[j]]]),
    );
    if (cache) {
      cache.resident.chambers = { signature, boxes: chambers };
      cache.chamberBuild++;
    }
  }
  return { geometry, rectangles, chambers };
}
export function gatePlaneCollection(room, emitter, pane, beam, sigma, cache) {
  if (!beam) return;
  const { k, uv, gate, frame, cut, slopes, sign, norm, weight, sourceBox } = beam;
  const fixed = cache ? (cache.fixed ??= preparePlaneGeometry(room, cache)) : preparePlaneGeometry(room);
  if (!fixed) return;
  const { geometry, rectangles } = fixed,
    firstRounded = room.rectangles.length + (room.solids?.length ?? 0);
  const maxDepth = (d) => mul(I(sign), sub(d, gate));
  const sourceDepth = maxDepth(sourceBox[k]);
  const directions = dims.map((j) => (j === k ? I(sign) : mul(I(sign), slopes[uv.indexOf(j)])));
  const quotient = (a, b) => (b[0] > 0 ? div(a, b) : b[1] < 0 ? div(neg(a), neg(b)) : undefined);
  const project = (b) => uv.map((j, t) => sub(b[j], mul(slopes[t], sub(b[k], gate))));
  const chambers = fixed.chambers.filter((b) =>
    b.some(([l, h], j) => sourceBox[j][1] < I(l)[0] || sourceBox[j][0] > I(h)[1]),
  );
  function unreachable(q, axis) {
    return chambers.some((b) =>
      dims.every((j) => {
        const lo = subQ(q[j][0], b[j][0]).n,
          hi = subQ(b[j][1], q[j][1]).n;
        if (lo < 0n || hi < 0n) return false;
        if (j !== axis) return true;
        // Backtracking from this whole face enters the opaque enclosure.
        return (lo > 0n || directions[j][1] < 0) && (hi > 0n || directions[j][0] > 0);
      }),
    );
  }
  const masks = [];
  for (const [i, b] of geometry.entries()) {
    if (i === emitter || i === pane || (i >= firstRounded && beam.owns(i - firstRounded))) continue;
    const depth = maxDepth(b[k]);
    if (depth[1] < sourceDepth[0]) continue;
    const projection = project(b);
    if (projection.some((v, t) => v[0] > frame[t][1][1] || v[1] < frame[t][0][0])) continue;
    masks.push({ owner: i, box: b, projection, depth });
  }
  function evaluate(q, axis, owner, second = []) {
    if (unreachable(q, axis))
      return {
        area: I(0),
        unit: [
          [0, 0, 0],
          [0, 0, 0],
        ],
        active: 0,
        enclosed: true,
      };
    const edges = q.map((r) => r.map(I));
    const inner = edges.map(([l, h]) => [l[1], h[0]]),
      outer = edges.map(([l, h]) => [l[0], h[1]]);
    const horizon = edges[axis][0],
      last = maxDepth(outer[k]);
    if (last[1] <= 0 || !Number.isFinite(norm)) return;
    if (axis !== k) {
      if (sign > 0) {
        inner[k][0] = Math.max(inner[k][0], gate[1]);
        outer[k][0] = Math.max(outer[k][0], gate[0]);
      } else {
        inner[k][1] = Math.min(inner[k][1], gate[0]);
        outer[k][1] = Math.min(outer[k][1], gate[1]);
      }
    } else if (last[0] <= 0) return;
    const origin = scalar(horizon);
    const central = axis === k ? 0 : uv.indexOf(axis),
      other = 1 - central;
    const aperture = (inside) => {
      const target = inside ? inner : outer;
      if (axis !== k && target[k][1] < target[k][0]) return { read: () => I(0) };
      const a = uv.map((_, t) =>
        inside ? [frame[t][0][1], frame[t][1][0]] : [frame[t][0][0], frame[t][1][1]],
      );
      let band,
        slope = 0;
      if (axis === k) {
        const shift = slopes.map((s) => mul(s, sub(horizon, gate)));
        const bounds = uv.map((j, t) => {
          const [lo, hi] = target[j],
            delta = shift[t];
          return inside
            ? [sub(I(lo), I(delta[0]))[1], sub(I(hi), I(delta[1]))[0]]
            : [sub(I(lo), I(delta[1]))[0], sub(I(hi), I(delta[0]))[1]];
        });
        for (const t of [0, 1]) a[t] = intersect(a[t], bounds[t]);
        band = a[other];
      } else {
        const s = slopes[central],
          D = target[k].map((x) => sub(I(x), gate));
        if (s[0] <= 0 && s[1] >= 0) return;
        const row = D.map((d) => sub(horizon, mul(s, d)));
        if (s[0] > 0) row.reverse();
        a[central] = intersect(a[central], inside ? [row[0][1], row[1][0]] : [row[0][0], row[1][1]]);
        const m = s[0] > 0 ? div(slopes[other], s) : div(neg(slopes[other]), neg(s));
        slope = scalar(m);
        const error = add(
          mul(I(absmax(sub(m, I(slope)))), I(absmax(sub(a[central], horizon)))),
          mul(I(Math.abs(slope)), I(absmax(sub(horizon, I(origin))))),
        )[1];
        const range = target[uv[other]];
        band = inside
          ? [add(I(range[0]), I(error))[1], sub(I(range[1]), I(error))[0]]
          : [sub(I(range[0]), I(error))[0], add(I(range[1]), I(error))[1]];
      }
      function read(mask) {
        const box = mask ? a.map((v, j) => intersect(v, mask[j])) : a;
        if (box.some(([l, h]) => h <= l) || band[1] <= band[0]) return I(0);
        // Unsupported arithmetic cannot certify darkness. The entire
        // projected aperture remains a conservative bound for this cut.
        const uncertain = [0, mul(sub(frame[0][1], frame[0][0]), sub(frame[1][1], frame[1][0]))[1]];
        const clipped = slope === 0 ? box.map((v, j) => (j === other ? intersect(v, band) : v)) : box;
        if (clipped.some(([l, h]) => h <= l)) return I(0);
        const value = slope === 0 ? cut(clipped)?.area : cut.sheared(clipped, central, band, slope, origin);
        return value?.every(Number.isFinite) ? value : uncertain;
      }
      return { read };
    };
    const outside = aperture(false),
      inside = aperture(true);
    if (!outside || !inside) return;
    const upper = outside.read()[1];
    let lower = inside.read()[0],
      active = 0;
    // A competing point X must precede the receiver along the same
    // ray. Its coordinates satisfy Y_a=X_a+(H-X_j)d_a/d_j. Clip in
    // both directions before projecting its possible shadow onto the gate.
    const competing = second.slice();
    for (const m of masks) {
      if (!lower) break;
      if (m.owner === owner || m.depth[0] > last[1]) continue;
      const b = m.box.map((r, j) => [
        directions[j][1] < 0 ? Math.max(r[0], outer[j][0]) : r[0],
        directions[j][0] > 0 ? Math.min(r[1], outer[j][1]) : r[1],
      ]);
      for (const j of dims) {
        if (j === axis || b.some((r) => r[1] < r[0])) continue;
        const ratio = quotient(directions[axis], directions[j]);
        if (ratio) b[axis] = intersect(b[axis], add(horizon, mul(ratio, sub(b[j], outer[j]))));
      }
      if (b.some((r) => r[1] < r[0])) continue;
      for (const j of dims) {
        if (j === axis) continue;
        const ratio = quotient(directions[j], directions[axis]);
        if (ratio) b[j] = intersect(b[j], add(outer[j], mul(ratio, sub(b[axis], horizon))));
      }
      if (b.some((r) => r[1] < r[0])) continue;
      const shadow = project(b).map((q, t) => intersect(q, m.projection[t]));
      if (shadow.every(([a, b]) => b > a) && inside.read(shadow)[1] > 0) competing.push(shadow);
    }
    // Integrate the union of competing supports without charging a
    // finite shadow twice when multiple faces bound the same object.
    const change = [...new Set(competing.flatMap((b) => b[central]))].sort((a, b) => a - b);
    let removed = I(0);
    for (let i = 1; i < change.length; i++) {
      const lo = change[i - 1],
        hi = change[i];
      const intervals = competing
        .filter((q) => q[central][0] < hi && q[central][1] > lo)
        .map((q) => q[other])
        .sort((a, b) => a[0] - b[0]);
      const merged = [];
      for (const [a, b] of intervals) {
        const last = merged.at(-1);
        if (last && last[1] >= a) last[1] = Math.max(last[1], b);
        else merged.push([a, b]);
      }
      for (const r of merged) {
        const box = central === 0 ? [[lo, hi], r] : [r, [lo, hi]];
        removed = add(removed, I(inside.read(box)[1]));
        active++;
      }
    }
    lower = Math.max(0, sub(I(lower), removed)[0]);
    const air = room.media[0];
    const ext = maxDepth([
      sub(I(air.center[k]), I(air.half[k]))[0],
      add(I(air.center[k]), I(air.half[k]))[1],
    ]);
    // Before reaching the gate a small exterior portion of the medium
    // may already lie on the flight. Include it in the longest Beer chord.
    const distance = mul(I(norm), add(I(last[1]), I(Math.max(0, -ext[0]))))[1];
    const unit = [
      weight[0].map((v, c) =>
        v && lower
          ? Math.max(0, mul(mul(I(v), I(lower)), beerEnclosure(mul(sigma[c], I(distance))[1]))[0])
          : 0,
      ),
      weight[1].map((v) => (v && upper ? mul(I(v), I(upper))[1] : 0)),
    ];
    return { area: [lower, upper], unit, active };
  }
  const donors = prepareFirstDiffuse(room, fixed, beam);
  const possibleOwners=new Set(masks.filter(m=>m.depth[1]>=0).map(m=>m.owner));
  const siteLaw = windowMatteRadiance(room, fixed, beam, sigma, donors, masks);
  return {
    ...siteLaw,
    diffuseExit: (axis, cutoff) => diffuseExitAperture(beam, axis, cutoff),
    collectDiffuse: (observe, detector, owner, audit) =>
      firstDiffuseCollector(observe?.possibleOwners??possibleOwners, fixed, beam, sigma, observe, detector, owner, evaluate, donors, audit),
    inClosedRoom: (limits) => closedFirstArrival(room, rectangles[pane], limits, beam, masks, sigma),
    onSheet(id) {
      const box = rectangles[id];
      if (!box || id === pane || id === emitter) return;
      const axis = dims.find((j) => subQ(box[j][1], box[j][0]).n === 0n);
      return axis === undefined ? undefined : evaluate(box, axis, id);
    },
    across(box) {
      if (box?.length !== 3 || !box.every((q) => q.length === 2 && q.every(Number.isFinite) && q[0] <= q[1]))
        return;
      const axes = dims.filter((j) => box[j][0] === box[j][1]);
      return axes.length === 1
        ? evaluate(
            box.map((q) => q.map(exact)),
            axes[0],
            -1,
          )
        : undefined;
    },
    obstacles: masks.length,
    chambers: chambers.length,
  };
}

// Read first-flight light at a Lambertian surface or an isotropic air site.
// Full and empty source pencils have separate algebraic branches. Partial
// shutter coverage uses the source's four native edge inequalities and the
// same prepared gate measure used for finite surface and atmosphere reads.
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
import { exact, subQ, addQ, mulQ, crossQ, dotQ, roundedNumber } from '../authored-scalar.js';
import { exactBoxGeometry } from '../rounded-box.js';
import { clearBoxFlight } from './convex-flight-clearance.js';
const dims = [0, 1, 2],
  zero = I(0),
  one = I(1),
  rgb0 = () => [0, 0, 0],
  dark = () => ({ unit: [rgb0(), rgb0()], state: 'dark' });
const neg = (q) => [-q[1], -q[0]],
  sub = (a, b) => add(a, neg(b));
const ratio = (a, b) => (b[0] > 0 ? div(a, b) : b[1] < 0 ? div(neg(a), neg(b)) : undefined);
const magnitude = (q) => [Math.max(0, q[0], -q[1]), Math.max(-q[0], q[1])];
const length2 = (v) =>
  v.reduce((a, x) => {
    const h = magnitude(x);
    return add(a, mul(h, h));
  }, zero);
const dot = (a, b) => a.reduce((q, x, j) => add(q, mul(x, b[j])), zero);
const clip = (a, b) => [Math.max(a[0], b[0]), Math.min(a[1], b[1])],
  mid = (q) => q[0] / 2 + q[1] / 2;
const times = (a, b, e) => (a && b ? Math.max(0, mul(I(a), I(b))[e]) : 0);
function enclosedSource(projected, centre, outer) {
  if (!centre) return;
  const middle = centre.map(mid),
    half = outer.map((v) => Math.max(0, sub(I(v[1]), I(v[0]))[0] / 2));
  if (!half.every((v) => v > 0)) return;
  let scale = 1;
  for (let i = 0; i < 4; i++) {
    const a = projected[i],
      b = projected[(i + 1) % 4],
      u = sub(b[0], a[0]),
      v = sub(b[1], a[1]);
    const depth = (p) => sub(mul(u, sub(p[1], a[1])), mul(v, sub(p[0], a[0])));
    const orientation = depth(centre),
      margin = depth(middle.map(I));
    const d = orientation[0] > 0 ? margin[0] : orientation[1] < 0 ? -margin[1] : 0;
    const spread = add(mul(I(magnitude(v)[1]), I(half[0])), mul(I(magnitude(u)[1]), I(half[1])));
    if (d <= 0 || spread[1] <= 0) return;
    scale = Math.min(scale, Math.max(0, div(I(d), I(spread[1]))[0]));
  }
  return middle.map((p, j) => {
    const w = mul(I(scale), I(half[j]))[0];
    return [sub(I(p), I(w))[1], add(I(p), I(w))[0]];
  });
}
export function windowMatteRadiance(room, fixed, beam, sigma, rows, masks) {
  const { sourcePupil: source, k, uv, frame, slopes } = beam;
  const local = new Map();
  function distance2(p, d) {
    // The source's two tangent vectors share the same endpoint. This
    // avoids charging its entire width as an independent depth change.
    const a = source.origin.map((v, j) => sub(v, p[j])),
      mid = length2(a);
    const spread = mul(I(2), add(magnitude(dot(a, source.u)), magnitude(dot(a, source.v))));
    const joint = [sub(mid, spread)[0], add(add(mid, spread), source.radius2)[1]];
    return clip(joint, length2(d));
  }
  const med = room.media[0],
    air = med.center.map((v, j) => [sub(I(v), I(med.half[j]))[0], add(I(v), I(med.half[j]))[1]]);
  const diagonal = mul(I(2), sqrt(length2(med.half.map(I))))[1];
  const tight = (q) => {
    const v = roundedNumber(q);
    return subQ(q, exact(v)).n ? I(q) : I(v);
  };
  const bounds = med.center.map((x, j) => [
    tight(subQ(exact(x), exact(med.half[j]))),
    tight(addQ(exact(x), exact(med.half[j]))),
  ]);
  const emptyBox = (b) => b.some((q) => q[1] < q[0]);
  const incident = dims.map((j) => (j === k ? I(beam.sign) : mul(I(beam.sign), slopes[uv.indexOf(j)])));
  const obstacles = masks.map((m) => {
    const sh = fixed.rectangles[m.owner],
      axis = sh ? dims.find((j) => !subQ(sh[j][1], sh[j][0]).n) : undefined;
    const other = axis === undefined ? [] : uvFor(axis);
    const ratios = other.map((a) => ratio(incident[a], incident[axis]));
    return { ...m, sh, axis, other, ratios };
  });
  function visibility(owner, p, range, depth) {
    let clear = true;
    for (const o of obstacles) {
      if (
        o.owner === owner ||
        o.depth[0] > depth[1] ||
        emptyBox(o.projection.map((q, j) => clip(q, range[j])))
      )
        continue;
      if (o.axis !== undefined && o.ratios.every(Boolean)) {
        const h = sub(I(o.sh[o.axis][0]), p[o.axis]),
          t = ratio(neg(h), incident[o.axis]);
        if (t?.[1] < 0) continue;
        const on = o.other.map((a, i) => add(p[a], mul(h, o.ratios[i])));
        if (on.some(([l, h], i) => l > o.box[o.other[i]][1] || h < o.box[o.other[i]][0])) continue;
        if (
          t?.[0] > 0 &&
          o.depth[0] > beam.sourceDepthUpper &&
          on.every(([l, h], i) => l >= I(o.sh[o.other[i]][0])[1] && h <= I(o.sh[o.other[i]][1])[0])
        )
          return 'dark';
      }
      if (clearBoxFlight(p, source.box, [o.box])) continue;
      clear = false;
    }
    return clear ? 'clear' : 'possible';
  }
  function guaranteedSky(owner, p, box, height) {
    const span = sub(source.box[k], p[k]),
      end = ratio(span, height);
    if (!end || end[1] <= 0) return 0;
    const area = beam.perspectiveOpen(p, box);
    if (!area) return 0;
    const directions = uv.map((j, t) => sub(box[t], p[j]));
    let blocked = zero;
    for (const o of obstacles) {
      if (o.owner === owner) continue;
      const reach = ratio(sub(o.box[k], p[k]), height);
      if (!reach) continue;
      let t = clip([0, end[1]], reach);
      for (const [j, a] of uv.entries()) {
        const offset = sub(o.box[a], p[a]),
          dir = directions[j];
        for (const [speed, required] of [
          [dir[1], offset[0]],
          [-dir[0], -offset[1]],
        ]) {
          if (speed > 0 && required > 0) t[0] = Math.max(t[0], div(I(required), I(speed))[0]);
          else if (speed < 0 && required <= 0) t[1] = Math.min(t[1], div(I(-required), I(-speed))[1]);
          else if (speed <= 0 && required > 0) t = [1, 0];
        }
      }
      if (t[1] < t[0] || t[1] <= 0) continue;
      if (t[0] <= 0) return 0;
      const shade = uv.map((j, i) => clip(box[i], add(p[j], div(sub(o.box[j], p[j]), t))));
      if (shade.some(([l, h]) => h <= l)) continue;
      blocked = add(blocked, mul(...shade.map(([l, h]) => sub(I(h), I(l)))));
    }
    return Math.max(0, sub(I(area), blocked)[0]);
  }
  function clearLength(p, d, distance) {
    if (!exterior) return 0;
    let fraction = 1;
    for (const j of dims) {
      const low = bounds[j][0][1],
        high = bounds[j][1][0],
        x = p[j][0];
      if (x < low || x > high || (x === low && d[j][0] <= 0) || (x === high && d[j][1] >= 0)) return 0;
      if (d[j][1] > 0) fraction = Math.min(fraction, div(sub(I(high), p[j]), I(d[j][1]))[0]);
      if (d[j][0] < 0) fraction = Math.min(fraction, div(sub(p[j], I(low)), I(-d[j][0]))[0]);
    }
    return Math.max(0, mul(I(fraction), distance)[0]);
  }
  // An admitted first flight cannot cross any solid interface. A source
  // inside a displacement volume would invalidate the positive air depth.
  const exterior = fixed.geometry
    .slice(room.rectangles.length)
    .every((b) => b.some((r, j) => r[1] < source.box[j][0] || r[0] > source.box[j][1]));
  for (const [owner, row] of rows) {
    if (row.axis === undefined) continue;
    const d = source.box.map((v, j) => sub(v, row.b[j])),
      allSlopes = uv.map((j) => ratio(d[j], d[k]));
    if (!allSlopes.every(Boolean)) continue;
    const rr = distance2(row.b, d),
      dist = sqrt(rr),
      cos = ratio(magnitude(d[k]), dist);
    if (!cos || rr[0] <= 0) continue;
    const R = beam.plate.range([Math.max(0, Math.min(1, cos[0])), Math.max(0, Math.min(1, cos[1]))]);
    const height = dot(
      source.unit,
      row.b.map((v, j) => sub(v, source.origin[j])),
    );
    const den = mul(pi, mul(rr, rr));
    const sides = [-1, 1].map((sign) => {
      const h = mul(I(sign), d[row.axis]);
      return div(
        mul(
          source.areaRange,
          mul(
            h.map((v) => Math.max(0, v)),
            height.map((v) => Math.max(0, v)),
          ),
        ),
        den,
      );
    });
    local.set(owner, {
      allSlopes,
      d,
      dist,
      sides,
      gain: sub(one, R),
      lengthRatio: div(dist, magnitude(d[k])),
    });
  }
  // Air scattering is defined only in the host medium. A separating plane
  // certifies an exterior point even for a solid lacking convexity.
  const vecQ = (a, b) => a.map((v, j) => subQ(v, b[j]));
  const obstacles3 = [];
  const addBody = (b, outside) => {
    if (!b.some(([l, h], j) => l > air[j][1] || h < air[j][0])) obstacles3.push({ b, outside });
  };
  const solids = room.solids ?? [];
  for (const [i, body] of solids.entries()) {
    const vs = body.vertices.map((v) => v.map(exact)),
      planes = [];
    for (const face of body.faces) {
      const a = vs[face[0]],
        n = crossQ(vecQ(vs[face[1]], a), vecQ(vs[face[2]], a));
      if (!n.some((x) => x.n)) continue;
      const signs = vs.map((v) => dotQ(n, vecQ(v, a)).n);
      const side = signs.every((x) => x <= 0n) ? 1n : signs.every((x) => x >= 0n) ? -1n : 0n;
      if (side) planes.push({ n, a, side });
    }
    addBody(fixed.geometry[room.rectangles.length + i], (p) =>
      planes.some(({ n, a, side }) => side * dotQ(n, vecQ(p, a)).n > 0n),
    );
  }
  for (const [i, body] of (room.roundedBoxes ?? []).entries()) {
    const b = fixed.geometry[room.rectangles.length + solids.length + i];
    if (b.some(([l, h], j) => l > air[j][1] || h < air[j][0])) continue;
    const { center, radius } = exactBoxGeometry(body),
      rr = mulQ(radius, radius);
    const sphere = body.material?.kind === 'dielectric' && body.halfSize.every((h) => h === body.radius);
    addBody(b, (p) => {
      if (!sphere) return false;
      const d = vecQ(p, center);
      return subQ(dotQ(d, d), rr).n > 0n;
    });
  }
  const sealed = fixed.chambers
    .filter((b) => b.some(([l, h], j) => source.box[j][1] < I(l)[0] || source.box[j][0] > I(h)[1]))
    .map((b) => b.map(([l, h]) => [I(l)[1], I(h)[0]]));
  const alpha = med.scattering.map((v, c) => (v ? div(I(v), sigma[c]) : zero));
  const fourPi = mul(I(4), pi);
  function read(owner, position, outgoing) {
    if (!position || position.length !== 3 || !position.every(Number.isFinite)) return;
    const volume = owner === undefined,
      row = rows.get(owner);
    let axis, side;
    if (volume) {
      if (!dims.every((j) => position[j] > bounds[j][0][1] && position[j] < bounds[j][1][0])) return;
      if (
        obstacles3.some(
          ({ b, outside }) =>
            b.every(([l, h], j) => l <= position[j] && position[j] <= h) && !outside(position.map(exact)),
        )
      )
        return;
      if (sealed.some((b) => b.every(([l, h], j) => position[j] > l && position[j] < h))) return dark();
    } else {
      const sheet = fixed.rectangles[owner];
      if (!sheet || !Number.isInteger(owner) || outgoing?.length !== 3 || !outgoing.every(Number.isFinite))
        return;
      axis = dims.find((i) => !subQ(sheet[i][1], sheet[i][0]).n);
      if (
        axis === undefined ||
        !outgoing[axis] ||
        !dims.every((j) => position[j] >= I(sheet[j][0])[0] && position[j] <= I(sheet[j][1])[1])
      )
        return;
      const material = room.rectangles[owner].material ?? { kind: 'diffuse' };
      if (material.kind !== 'diffuse' || room.rectangles[owner].emission) return;
      if (!row || row.b.some(([l, h], j) => position[j] < l || position[j] > h)) return dark();
      side = Math.sign(outgoing[axis]);
    }
    const p = position.map(I),
      d = source.box.map((b, j) => sub(b, p[j]));
    const normal = volume ? one : mul(I(side), d[axis]),
      sourceHeight = dot(
        source.unit,
        p.map((v, j) => sub(v, source.origin[j])),
      );
    if (normal[1] <= 0 || sourceHeight[1] <= 0) return dark();
    const height = sub(beam.gate, p[k]),
      travel = mul(I(-beam.sign), height);
    if (travel[0] <= 0) return;
    const full = local.get(owner);
    if (full) {
      const wide = uv.map((j, t) => add(p[j], mul(height, full.allSlopes[t])));
      const restricted = wide.map((v, t) => clip(v, [frame[t][0][0], frame[t][1][1]]));
      if (restricted.some(([l, h]) => l >= h)) return dark();
      const admitted = beam.cut.status(restricted);
      if (admitted?.[1] === 0) return dark();
      if (admitted?.[0] === 1 && wide.every((v, t) => v[0] >= frame[t][0][1] && v[1] <= frame[t][1][0])) {
        const inside = visibility(owner, p, restricted, travel);
        if (inside === 'dark') return dark();
        if (inside === 'clear') {
          const reach = Math.max(0, magnitude(sub(p[k], I(air[k][beam.sign > 0 ? 0 : 1])))[1]);
          const long = Math.min(diagonal, mul(I(reach), full.lengthRatio)[1]),
            short = clearLength(p, d, full.dist);
          const mass = full.sides[side > 0 ? 1 : 0];
          const unit = [0, 1].map((e) =>
            row.color.map((r, c) => {
              const length = e ? Math.max(0, mul(sigma[c], I(short))[0]) : mul(sigma[c], I(long))[1];
              const extinction = beerEnclosure(length)[e];
              const value = times(
                times(r, beam.tint[c], e),
                times(times(Math.max(0, full.gain[e]), mass[e], e), extinction, e),
                e,
              );
              return e ? Math.min(value, row.bright[c]) : value;
            }),
          );
          return { unit, state: 'clear' };
        }
      }
    }
    function project(e, h = height, axis = k, transverse = uv) {
      const t = ratio(h, sub(e[axis], p[axis]));
      return t && transverse.map((j) => add(p[j], mul(t, sub(e[j], p[j]))));
    }
    const corners = source.corners.map((e) => project(e));
    if (!corners.every(Boolean)) return;
    const range = uv.map((_, i) => [
      Math.min(...corners.map((a) => a[i][0])),
      Math.max(...corners.map((a) => a[i][1])),
    ]);
    const box = range.map((q, i) => clip(q, [frame[i][0][0], frame[i][1][1]]));
    if (box.some(([l, h]) => l >= h)) return dark();
    const status = beam.cut.status(box);
    if (status?.[1] === 0) return dark();
    const seen = visibility(owner, p, box, travel);
    if (seen === 'dark') return dark();
    const clear = seen === 'clear';
    const rr = distance2(p, d),
      distance = sqrt(rr),
      cos = ratio(magnitude(d[k]), distance);
    if (!cos || rr[0] <= 0) return;
    const reflected = beam.plate.range([Math.max(0, Math.min(1, cos[0])), Math.max(0, Math.min(1, cos[1]))]);
    const paneGain = sub(one, reflected);
    const axial = magnitude(d[k]);
    const edge = air[k][beam.sign > 0 ? 0 : 1];
    const axialDepth = Math.max(0, magnitude(sub(p[k], I(edge)))[1]);
    const longest =
      axial[0] > 0 ? Math.min(diagonal, mul(I(axialDepth), div(distance, I(axial[0])))[1]) : diagonal;
    const shortest = clearLength(p, d, distance);
    const gain = [0, 1].map((e) =>
      (volume ? alpha.map((q) => q[e]) : row.color).map((r, c) =>
        r
          ? times(
              times(r, beam.tint[c], e),
              times(
                Math.max(0, paneGain[e]),
                beerEnclosure(e ? Math.max(0, mul(sigma[c], I(shortest))[0]) : mul(sigma[c], I(longest))[1])[
                  e
                ],
                e,
              ),
              e,
            )
          : 0,
      ),
    );
    const den = volume ? mul(fourPi, mul(rr, distance)) : mul(pi, mul(rr, rr));
    const whole = div(
      mul(
        source.areaRange,
        mul([Math.max(0, normal[0]), normal[1]], [Math.max(0, sourceHeight[0]), sourceHeight[1]]),
      ),
      den,
    );
    const entire =
      clear && status?.[0] === 1 && range.every((r, i) => r[0] >= frame[i][0][1] && r[1] <= frame[i][1][0]);
    let lower = entire ? Math.max(0, whole[0]) : 0,
      upper = Math.min(1, whole[1]);
    if (!entire) {
      const g = position.map((_, j) => (j === k ? beam.gate : box[uv.indexOf(j)])),
        delta = g.map((v, j) => sub(v, p[j]));
      const r2 = length2(delta),
        h = volume ? one : mul(I(side), delta[axis]),
        projected = beam.cut(box);
      if (r2[0] > 0 && projected) {
        const kernelDen = volume ? mul(fourPi, mul(r2, sqrt(r2))) : mul(pi, mul(r2, r2));
        const factor = div(mul(travel, [Math.max(0, h[0]), Math.max(0, h[1])]), kernelDen);
        upper = Math.min(upper, times(projected.area[1], factor[1], 1));
        const inner = enclosedSource(corners, project(source.origin), range)?.map((q, i) =>
          clip(q, [frame[i][0][1], frame[i][1][0]]),
        );
        if (inner?.every(([l, h]) => h > l)) {
          const ordinary = clear ? (beam.cut(inner)?.area[0] ?? 0) : 0;
          const conditioned = beam.wideSource ? guaranteedSky(owner, p, inner, height) : 0;
          lower = times(Math.max(ordinary, conditioned), factor[0], 0);
        }
      }
    }
    const unit = [
      gain[0].map((v) => times(lower, v, 0)),
      gain[1].map((v, c) => Math.min(volume ? alpha[c][1] : row.bright[c], times(upper, v, 1))),
    ];
    return { unit, state: entire ? 'clear' : clear ? 'partial aperture' : 'competing material' };
  }
  return {
    radiance: (owner, p, d) => (Number.isInteger(owner) ? read(owner, p, d) : undefined),
    airSource: (p) => read(undefined, p),
  };
}
const uvFor = (j) => dims.filter((a) => a !== j);

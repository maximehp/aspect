// Bounds on the optical opening in the physical pane coordinates. Each
// bounds every receiving position in a material domain simultaneously.
import { interval as I, add, mul, div } from '../elementary-interval.js';
import { exact, subQ, divQ, roundedNumber } from '../authored-scalar.js';
import { emitterPlaneOpening } from './emitter-plane-opening.js';
import { perpendicularSkyOpening } from './perpendicular-sky-opening.js';
import { weightedAngularOpening } from './weighted-aperture-moments.js';
const sub = (a, b) => add(a, [-b[1], -b[0]]),
  sq = (a) => mul(a, a),
  times = (n, a) => mul(I(n), a);
const squareRange = (a) => sq([Math.max(0, a[0], -a[1]), Math.max(a[1], -a[0])]);
const clip = (a, b) => a.map(([l, h], i) => [Math.max(l, b[i][0]), Math.min(h, b[i][1])]);
const exists = (r) => r && r.every(([l, h]) => l < h);
const axes = [0, 1, 2];
function axisIntegrals(l, h, origin, linear) {
  const span = sub(I(h), I(l)),
    s = times(0.5, span),
    x = sub(times(0.5, add(I(h), I(l))), I(origin)),
    v = div(sq(s), I(3));
  const x2 = sq(x),
    second = add(x2, v);
  const m = [
    span,
    mul(span, x),
    mul(span, second),
    mul(span, mul(x, add(x2, times(3, v)))),
    mul(span, add(sq(x2), add(times(6, mul(x2, v)), div(sq(sq(s)), I(5))))),
  ];
  if (!linear) return m;
  const fifth = mul(span, mul(x, add(sq(x2), add(times(10, mul(x2, v)), sq(sq(s))))));
  const next = [...m.slice(1), fifth];
  return m.map((value, i) => mul(I(linear.sign), add(next[i], mul(linear.offset, value))));
}
const blank = () => Array.from({ length: 9 }, () => I(0));
function moments2D(X, Y) {
  const xy = (i, j) => mul(X[i], Y[j]);
  return [
    xy(0, 0),
    xy(1, 0),
    xy(0, 1),
    xy(2, 0),
    xy(0, 2),
    xy(1, 1),
    add(xy(3, 0), xy(1, 2)),
    add(xy(2, 1), xy(0, 3)),
    add(xy(4, 0), add(times(2, xy(2, 2)), xy(0, 4))),
  ];
}
// The primitive ends only where a physical projected mask begins or ends.
// Within each longitudinal band its derivative has constant U moments.
function windowPrimitive(window, masks, origin, linear) {
  if (!exists(window)) return;
  const holes = masks
    .filter(Boolean)
    .map((r) => clip(r, window))
    .filter(exists)
    .sort((a, b) => a[0][0] - b[0][0]);
  const [u, v] = window,
    knots = [...new Set([...v, ...holes.flatMap((r) => r[1])])].sort((a, b) => a - b);
  const rows = [];
  let total = blank(),
    hasArea = false;
  for (let n = 1; n < knots.length; n++) {
    const l = knots[n - 1],
      h = knots[n],
      X = Array.from({ length: 5 }, () => I(0));
    let cursor = u[0],
      open = false;
    const take = (a, b) => {
      if (b <= a) return;
      open = true;
      axisIntegrals(a, b, origin[0], linear[0]).forEach((m, i) => (X[i] = add(X[i], m)));
    };
    for (const [a, b] of holes)
      if (b[0] <= l && b[1] >= h && a[1] > cursor) {
        take(cursor, a[0]);
        cursor = a[1];
      }
    take(cursor, u[1]);
    rows.push({ l, h, X, open, prefix: total });
    if (open) {
      hasArea = true;
      total = moments2D(X, axisIntegrals(l, h, origin[1], linear[1])).map((m, i) => add(total[i], m));
    }
  }
  if (!hasArea) return;
  function prefix(q) {
    if (q <= v[0]) return blank();
    if (q >= v[1]) return total;
    let a = 0,
      b = rows.length - 1;
    while (a < b) {
      const k = (a + b) >> 1;
      if (q > rows[k].h) a = k + 1;
      else b = k;
    }
    const row = rows[a];
    if (!row.open || q <= row.l) return row.prefix;
    return moments2D(row.X, axisIntegrals(row.l, q, origin[1], linear[1])).map((m, i) =>
      add(row.prefix[i], m),
    );
  }
  return {
    total,
    bands: rows.length,
    outside(l, h) {
      if (l <= v[0] && h >= v[1]) return;
      if (l >= h || l >= v[1] || h <= v[0]) return total;
      const left = prefix(l),
        right = prefix(h);
      return total.map((m, i) => add(left[i], sub(m, right[i])));
    },
  };
}
// Upper support of affine lines on a nonnegative physical coordinate.
// Transitions are exact rationals of the directed line coefficients.
// At a rounded transition both adjacent candidates are safe to evaluate.
function upperEnvelope(lines) {
  const hull = [];
  for (const [a, b] of lines.sort((p, q) => p[0] - q[0] || q[1] - p[1])) {
    let cut;
    for (;;) {
      const last = hull.at(-1);
      if (!last || last.a === a) break;
      cut = divQ(subQ(exact(last.b), exact(b)), subQ(exact(a), exact(last.a)));
      if (!last.cut || subQ(cut, last.cut).n > 0n) break;
      hull.pop();
    }
    if (hull.at(-1)?.a !== a)
      hull.push({
        a,
        b,
        cut: hull.length ? cut : undefined,
        at: hull.length ? roundedNumber(cut) : -Infinity,
      });
  }
  return {
    size: hull.length,
    read(x) {
      if (!hull.length) return -Infinity;
      let l = 0,
        h = hull.length - 1;
      while (l < h) {
        const k = (l + h + 1) >> 1,
          row = hull[k];
        if (x > row.at || (x === row.at && subQ(exact(x), row.cut).n >= 0n)) l = k;
        else h = k - 1;
      }
      return add(I(hull[l].b), mul(I(hull[l].a), I(x)))[1];
    },
  };
}
function clearEnds(obstacles, H, patch, z) {
  if (!obstacles.length) return;
  const base = patch[z][0],
    lines = [[], []];
  let below = -Infinity,
    above = Infinity;
  for (const { box, D } of obstacles) {
    if (D[0] <= 0) {
      below = Math.max(below, box[z][1]);
      above = Math.min(above, box[z][0]);
    }
    for (const depth of D.filter((v) => v > 0)) {
      const t = div(H, I(depth)),
        slope = sub(I(1), t);
      for (const e of [0, 1]) {
        const intercept = add(I(base), mul(t, sub(I(box[z][e]), I(base))));
        lines[e].push(e ? [slope[1], intercept[1]] : [-slope[0], -intercept[0]]);
      }
    }
  }
  const [bottom, top] = lines.map(upperEnvelope);
  return {
    pieces: bottom.size + top.size,
    read(z) {
      const x = sub(I(z), I(base));
      const evalMax = (law) => Math.max(law.read(Math.max(0, x[0])), law.read(Math.max(0, x[1])));
      return [z > above ? -Infinity : -evalMax(bottom), z < below ? Infinity : evalMax(top)];
    },
  };
}
export function preparedWindowMoments({
  receiverPlane,
  receiverExtent,
  matched,
  gate,
  emitter,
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
}) {
  const tangent = normal.findIndex((w) => w !== 0);
  const zFace = jset[tangent];
  const pane = gate;
  const entryDepth = (box) => mul(I(sign), sub(box[k], pane.centre[k]));
  if (mul(I(sign), sub(pane.centre[k], emitter.box[k]))[0] <= 0 || normal[2] < 0) return;
  // A flush opening has no positive minimum receiver-to-pane depth. If its
  // transverse rectangle contains both full endpoint domains, convexity
  // admits every joint ray. Move the integration measure onto the physical
  // finite emitter. The pane stays at its authored depth for extinction.
  const onEmitter =
    entryDepth(patch)[0] <= 0 &&
    emitter.axial &&
    emitter.normal === k &&
    jset.every((j) =>
      [receiverExtent[j], emitter.qbox[j]].every(
        ([l, h]) => subQ(l, pane.qbox[j][0]).n >= 0n && subQ(pane.qbox[j][1], h).n >= 0n,
      ),
    );
  if (onEmitter) gate = emitter;
  const distance = (box) => mul(I(sign), sub(box[k], gate.centre[k]));
  const E = mul(I(sign), sub(patch[k], emitter.box[k]));
  let H = distance(patch),
    minimum = 0;
  if (H[1] <= 0) return;
  if (H[0] <= 0) {
    if (tangent === 2) return;
    // A finite emitter cannot reach an opening elevated above a touching
    // receiver before e*H/(H+d) reaches the nearest opening height q.
    const q = mul(I(normal[tangent]), sub(gate.box[zFace], patch[zFace]));
    const e = mul(I(normal[tangent]), sub(emitter.box[zFace], patch[zFace]));
    const d = mul(I(sign), sub(gate.centre[k], emitter.box[k]));
    if (q[0] <= 0 || e[1] <= q[0]) return;
    minimum = div(mul(I(q[0]), I(d[0])), sub(I(e[1]), I(q[0])))[0];
    if (!(minimum > 0 && minimum < H[1])) return;
    const lower = add(gate.centre[k], times(sign, I(minimum)));
    patch = patch.map((r, j) =>
      j !== k ? r : sign > 0 ? [Math.max(r[0], lower[0]), r[1]] : [r[0], Math.min(r[1], lower[1])],
    );
    H = distance(patch);
    if (H[0] <= 0) return;
  }
  const origin = jset.map((j) => gate.centre[j][0]);
  const shear = [0, 0];
  if (shutters.length) {
    const o = shutters[Math.floor(shutters.length / 2)].box[k],
      dep = mul(I(sign), sub(patch[k], o));
    if (dep[0] > 0) {
      const lambda = div(H, dep);
      shear[0] = 1 - (lambda[0] + lambda[1]) / 2;
    }
  }
  const shifts = jset.map((j, i) => mul(I(shear[i]), sub(I(origin[i]), patch[j])));
  const gateWindow = [0, 1].map((e) =>
    jset.map((j, i) => [add(I(gate.qbox[j][0]), shifts[i])[1 - e], add(I(gate.qbox[j][1]), shifts[i])[e]]),
  );
  const extent = gateWindow[1];
  function project(box) {
    const D = mul(I(sign), sub(patch[k], box[k]));
    if (D[0] <= 0) return;
    // Express the projection about the object. The small distance from a
    // shutter to the pane multiplies the receiver translation directly.
    const t = div(mul(I(sign), sub(box[k], gate.centre[k])), D);
    // The same receiving depth occurs in numerator and denominator.
    // Linear-fractional extrema use each endpoint pair once.
    const ratios = patch[k].flatMap((r) =>
      box[k].map((o) => div(mul(I(sign), sub(I(r), gate.centre[k])), mul(I(sign), sub(I(r), I(o))))),
    );
    const lambda = [Math.min(...ratios.map((v) => v[0])), Math.max(...ratios.map((v) => v[1]))];
    return jset.map((j, i) => {
      const local = add(shifts[i], add(box[j], mul(t, sub(box[j], patch[j]))));
      // The homogeneous projection is affine in lambda at fixed endpoints.
      // Far occluders retain their small angular size in this form.
      const ends = lambda.map((v) =>
        add(
          I(origin[i]),
          add(
            mul(sub(sub(I(1), I(v)), I(shear[i])), sub(patch[j], I(origin[i]))),
            mul(I(v), sub(box[j], I(origin[i]))),
          ),
        ),
      );
      return [
        Math.max(local[0], Math.min(ends[0][0], ends[1][0])),
        Math.min(local[1], Math.max(ends[0][1], ends[1][1])),
      ];
    });
  }
  function parallel(sheet) {
    const ends = [0, 1].map((e) => project(axes.map((j) => I(sheet.qbox[j][e]))));
    if (!ends.every(Boolean)) return;
    return [0, 1].map((e) => jset.map((_, i) => [ends[0][i][1 - e], ends[1][i][e]]));
  }
  function oblique() {
    const points = emitter.points.map(project);
    if (!points.every(Boolean)) return;
    const outer = jset.map((_, i) => [
      Math.min(...points.map((p) => p[i][0])),
      Math.max(...points.map((p) => p[i][1])),
    ]);
    const centre = outer.map(([l, h]) => l + (h - l) / 2),
      half = outer.map(([l, h]) => (h - l) / 2);
    let radius = 1;
    for (const a of [-1, 1])
      for (const b of [-1, 1]) {
        const reach = points.map((p) =>
          Math.min(
            ...[a, b].map((s, i) =>
              half[i] > 0 ? div(mul(I(s), sub(p[i], I(centre[i]))), I(half[i]))[0] : 0,
            ),
          ),
        );
        radius = Math.min(radius, Math.max(...reach));
      }
    const inner = centre.map((c, i) => [
      sub(I(c), mul(I(radius), I(half[i])))[1],
      add(I(c), mul(I(radius), I(half[i])))[0],
    ]);
    return [inner, outer];
  }
  const source = onEmitter
    ? gateWindow
    : emitter.normal === k && emitter.axial
      ? parallel(emitter)
      : oblique();
  if (!source) return;
  const windows = source.map((r, e) => clip(r, gateWindow[e])),
    linear = [
      [undefined, undefined],
      [undefined, undefined],
    ];
  if (tangent !== 2) {
    const offset = mul(sub(I(1), I(shear[tangent])), sub(I(origin[tangent]), patch[zFace]));
    const threshold = sub(I(origin[tangent]), offset);
    windows.forEach((r, e) => {
      const zero = normal[tangent] > 0 ? threshold[1 - e] : threshold[e];
      if (normal[tangent] > 0) r[tangent][0] = Math.max(r[tangent][0], zero);
      else r[tangent][1] = Math.min(r[tangent][1], zero);
      linear[e][tangent] = { offset: sub(I(origin[tangent]), I(zero)), sign: normal[tangent] };
    });
  }
  const possible = [],
    certain = [],
    blindPossible = [],
    obstructions = [];
  for (const body of [...shutters, ...blockers]) {
    const D = mul(I(sign), sub(patch[k], body.box[k]));
    if (D[1] <= 0 || D[0] >= E[1]) continue;
    const wide = project(body.box) ?? extent;
    if (!exists(clip(wide, windows[1]))) continue;
    possible.push(wide);
    if (body.profile) blindPossible.push(wide);
    else obstructions.push({ box: body.box, D });
    if (D[0] <= 0 || D[1] >= E[0]) continue;
    if (body.sh?.normal === k && body.sh.axial) {
      const core = parallel(body.sh)?.[0];
      if (exists(core)) certain.push(core);
    } else if (body.profile) {
      const rows = body.profile.coreRows().map((row) => row.map(project));
      if (rows.some((row) => !row.every(Boolean))) continue;
      const core = [
        [Math.min(...rows.map((r) => r[0][0][1])), Math.max(...rows.map((r) => r[0][0][0]))],
        [Math.max(...rows.map((r) => r[0][1][1])), Math.min(...rows.map((r) => r[1][1][0]))],
      ];
      if (exists(core)) certain.push(core);
    }
  }
  const sourceField =
    onEmitter &&
    emitterPlaneOpening(
      jset,
      k,
      sign,
      normal,
      emitter,
      [...shutters, ...blockers].filter(({ sh }) => {
        const a = sh?.normal;
        if (a === undefined) return true;
        const plane = sh.qbox[a][0];
        // A common supporting plane met only on the rim of the emitter has
        // zero source measure. No open segment can intersect that sheet.
        return ![-1, 1].some((v) => {
          const i = v > 0 ? 0 : 1,
            sign = BigInt(v);
          const source = sign * subQ(emitter.qbox[a][i], plane).n;
          return (
            sign * subQ(receiverExtent[a][i], plane).n >= 0n &&
            (source > 0n || (source === 0n && emitter.normal !== a))
          );
        });
      }),
      coating,
      sigma,
      plate,
      matched,
    );
  const masses = windows.map(
    (window, e) => windowPrimitive(window, e ? certain : possible, origin, linear[e])?.total,
  );
  const ends = clearEnds(obstructions, H, patch, jset[1]);
  const blind = ends && windowPrimitive(windows[0], blindPossible, origin, linear[0]);
  function depthAt(h, entry = h) {
    const inverse = div(I(1), h),
      inv = sq(inverse),
      mass = tangent === 2 ? inv : mul(inv, inverse);
    return {
      inv,
      mass,
      first: mul(mass, inv),
      second: mul(mass, sq(inv)),
      length: [Math.max(0, add(entry, I(spill))[1]), Math.max(0, mul(I(entryAir), entry)[0])],
    };
  }
  const fixed = tangent === 2 && depthAt(H, onEmitter ? entryDepth(patch) : H);
  const slits =
    !onEmitter &&
    tangent === 0 &&
    perpendicularSkyOpening({
      receiverPlane,
      gate,
      emitter,
      patch,
      k,
      sign,
      jset,
      normal,
      shutters,
      blockers,
      spill,
      entryAir,
      sigma,
      coating,
      plate,
    });
  function read(p) {
    const h = distance(p);
    if (h[1] < minimum)
      return [
        [0, 0, 0],
        [0, 0, 0],
      ];
    if (minimum && h[0] < minimum)
      return [
        [0, 0, 0],
        [Infinity, Infinity, Infinity],
      ];
    const distanceRange = [Math.max(h[0], minimum), h[1]];
    const entry = onEmitter ? entryDepth(p) : distanceRange;
    const depth = fixed || depthAt(distanceRange, entry);
    const [x, y] = jset.map((j, i) => mul(sub(I(1), I(shear[i])), sub(I(origin[i]), p[j]))),
      xx = sq(x),
      yy = sq(y),
      xy = mul(x, y),
      D = add(xx, yy);
    function integrate(m, e) {
      if (!m) return [0, 0, 0];
      const radial = add(m[3], m[4]),
        linear = add(mul(x, m[1]), mul(y, m[2]));
      const first = add(radial, add(times(2, linear), mul(D, m[0])));
      const cov = add(mul(xx, m[3]), add(times(2, mul(xy, m[5])), mul(yy, m[4])));
      const mixed = add(mul(x, m[6]), mul(y, m[7]));
      const second = add(
        m[8],
        add(
          times(4, add(mixed, cov)),
          add(times(2, mul(D, add(radial, times(2, linear)))), mul(sq(D), m[0])),
        ),
      );
      const range = mul(
        depth.inv,
        [x, y].map((d, i) => squareRange(add(sub(windows[e][i], I(origin[i])), d))).reduce(add, I(0)),
      );
      return weightedAngularOpening(
        {
          mass: mul(m[0], depth.mass),
          first: mul(first, depth.first),
          second: mul(second, depth.second),
          range: [Math.max(0, range[0]), range[1]],
        },
        e,
        depth.length[e],
        sigma,
        coating,
        plate,
      );
    }
    const result = masses.map(integrate);
    if (blind) {
      const extent = p[jset[1]],
        left = ends.read(extent[0]),
        right = extent[1] === extent[0] ? left : ends.read(extent[1]),
        l = Math.min(left[0], right[0]),
        h = Math.max(left[1], right[1]),
        extra = blind.outside(l, h);
      if (extra) {
        const lower = integrate(extra, 0);
        result[0] = result[0].map((v, i) => Math.max(v, lower[i]));
      }
    }
    const slit = slits && slits.read(p);
    if (slit)
      for (let i = 0; i < 3; i++) {
        result[0][i] = Math.max(result[0][i], slit[0][i]);
        result[1][i] = Math.min(result[1][i], slit[1][i]);
      }
    // At a shared rim the authored boundary ownership can change the value.
    if (sourceField) {
      const band = sourceField.read(p, h, depth.length, entry[0] > 0);
      for (const c of axes) {
        result[0][c] = entry[0] > 0 ? Math.max(result[0][c], band[0][c]) : 0;
        result[1][c] = Math.min(result[1][c], band[1][c]);
      }
    }
    return result;
  }
  return {
    read,
    integrationPlane: onEmitter ? 'emitter' : 'pane',
    sourceGaps: sourceField?.gaps,
    slits: slits
      ? { programs: slits.programs, clearance: slits.clearance, exteriorCap: slits.exteriorCap }
      : undefined,
    skyDonor: slits?.donor,
    minimumDepth: minimum,
    measureUnit: tangent === 2 ? 'm²' : 'm³',
    coefficients: 9 * masses.filter(Boolean).length,
    longitudinalBands: blind?.bands ?? 0,
    supportLines: blind ? ends.pieces : 0,
    areas: masses.map((m) => m?.[0] ?? I(0)),
  };
}

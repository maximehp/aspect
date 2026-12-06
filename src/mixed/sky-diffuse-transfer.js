// Integrate the floor's prepared vertical sky opening before a wall read.
// Both flights use the same material coordinate and the same illuminated,
// visible area, including the finite extent of the sky behind the pane.
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
import { clearBoxFlight } from './convex-flight-clearance.js';
import { openIntervals } from './illuminated-diffuse-transfer.js';
const sub = (a, b) => add(a, [-b[1], -b[0]]),
  sq = (a) => mul(a, a),
  scale = (n, b) => mul(I(n), b);
const zero = () => [0, 0, 0],
  clip = (x, ...rs) => [Math.max(x[0], ...rs.map((r) => r[0])), Math.min(x[1], ...rs.map((r) => r[1]))];
export function skyDiffuseTransfer(source, target, obstacles, depthIntegral) {
  const sky = source.skyDonor;
  if (
    !sky ||
    !source.gateGeometry ||
    sky.x !== target.axis ||
    sky.y !== source.axis ||
    sky.exteriorCap === Infinity
  )
    return;
  const { x, y, z, G, E, sign, sy, coating, sigma, plate } = sky;
  const floor = source.innerBox,
    wall = scale(sign, I(target.qbox[x][0])),
    orient = target.sign * sign;
  const xa = sign > 0 ? floor[x] : [-floor[x][1], -floor[x][0]];
  const zOrigin = I((target.box[z][0] + target.box[z][1]) / 2);
  const capZ = [sky.gateZ[0][1], sky.gateZ[1][0]],
    sourceZ = [sky.emitterZ[0][1], sky.emitterZ[1][0]];
  const d = sub(G, E),
    height = (b) => scale(sy, sub(b, source.box[y]));
  const parts = new Map();
  function region(slab, interval) {
    const I0 = clip(interval, capZ, floor[z]),
      [l, h] = I0;
    if (l >= h) return;
    const width = sub(I(h), I(l)),
      centre = sub(scale(0.5, add(I(h), I(l))), zOrigin);
    const margin = Math.min(sub(I(l), I(sourceZ[0]))[0], sub(I(sourceZ[1]), I(h))[0]);
    if (margin <= 0) return;
    // Every pair of longitudinal points in this interval sees the sky
    // when d*width/H stays within the nearest true finite source edge.
    const cutoff = add(G, div(mul(d, width), I(margin)))[1];
    const a = Math.max(slab.l, xa[0], cutoff, orient > 0 ? wall[1] : -Infinity),
      b = Math.min(slab.h, xa[1], orient < 0 ? wall[0] : Infinity);
    if (b <= a) return;
    const key = [a, b, l, h].join(',');
    if (parts.has(key)) return parts.get(key);
    const integral = (depthIntegral ?? sky.integral)(a, b, wall);
    if (!integral) return;
    const J = integral.total,
      M = scale(orient, J[1]);
    if (M[0] <= 0 || !J.every((v) => v.every(Number.isFinite))) return;
    const x1 = scale(orient, J[2]),
      x2 = scale(orient, J[3]),
      v = scale(orient, J[5]),
      xv = scale(orient, J[6]),
      x2v = scale(orient, J[7]);
    const g = sub(wall, G),
      H = add(x1, mul(g, M)),
      H2 = add(x2, add(scale(2, mul(g, x1)), mul(sq(g), M)));
    const H2v = add(x2v, add(scale(2, mul(g, xv)), mul(sq(g), v)));
    const low = sub(I(a), G)[0],
      high = sub(I(b), G)[1];
    if (low <= 0) return;
    const mean = div(H, M),
      mu = Math.min(1, Math.max(0, div(sub(I(high), mean), sub(I(high), I(low)))[1]));
    const inv = add(div(I(mu), sq(I(low))), div(sub(I(1), I(mu)), sq(I(high))));
    const w2 = sq(width),
      du = div(w2, I(6)),
      Z2 = add(sq(centre), div(w2, I(12)));
    const metric = add(M, add(v, mul(mul(du, inv), M))),
      path2 = add(H2, add(H2v, mul(du, M)));
    const model = [M, H, metric, path2, x2, mul(centre, M), mul(Z2, M)].map((t) => mul(w2, t));
    const floorMass = mul(width, mul(sub(I(b), I(a)), scale(orient, sub(scale(0.5, add(I(a), I(b))), wall))));
    const part = {
      model,
      floorMass,
      terms: integral.terms,
      nearest: Math.max(0, scale(orient, sub([a, b], wall))[0]),
    };
    parts.set(key, part);
    return part;
  }
  function prepare(l, r) {
    const rows = [];
    for (const slab of sky.slabs)
      for (const clear of slab.clear) {
        const p = region(slab, clip(clear, [l, r]));
        if (p) rows.push(p);
      }
    if (!rows.length) return;
    const sums = rows.reduce(
      (a, row) => a.map((v, i) => add(v, row.model[i])),
      Array.from({ length: 7 }, () => I(0)),
    );
    const m = sums[0];
    if (m[0] <= 0) return;
    const [H, t, path2, x2, z1, z2] = sums.slice(1).map((v) => div(v, m));
    if (
      H[0] <= 0 ||
      t[1] < 1 ||
      path2[1] <= 0 ||
      ![H, t, path2, x2, z1, z2].every((v) => v.every(Number.isFinite))
    )
      return;
    const maxT = I(t[1]),
      directLength = add(sqrt(I(path2[1])), scale(sky.spill, sqrt(maxT)));
    const optical = div(mul(m, plate(sqrt(maxT))), mul(I(H[1]), sq(maxT)));
    const constant = target.color.map((rho, i) => div(mul(scale(rho, coating[i]), optical), pi));
    const floorMass = rows.reduce((a, p) => add(a, p.floorMass), I(0)),
      nearest = Math.min(...rows.map((p) => p.nearest));
    return (coordinate, h) => {
      const Z = sub(coordinate, zOrigin),
        d2 = add(sq(h), add(x2, add(z2, sub(sq(Z), scale(2, mul(Z, z1))))));
      if (d2[1] <= 0) return zero();
      const r2 = I(d2[1]),
        length = add(directLength, sqrt(r2));
      const near = add(sq(I(nearest)), sq(h))[0];
      const gain = near > 0 ? Math.min(0.5, div(mul(h, floorMass), mul(pi, sq(I(near))))[1]) : 0.5;
      return constant.map((v, c) => {
        const beer = I(beerEnclosure(Math.max(0, mul(sigma[c], length)[1]))[0]);
        const light = div(mul(v, mul(h, beer)), sq(r2)),
          lost = mul(coating[c], mul(I(sky.exteriorCap), scale(target.color[c], I(gain))));
        return Math.max(0, sub(light, lost)[0]);
      });
    };
  }
  const maxHeight = height(target.box[y])[1];
  const screens = obstacles.flatMap((b) => {
    const H = height(b[y]);
    if (H[1] <= 0 || H[0] > maxHeight || clearBoxFlight(source.box, target.box, [b])) return [];
    return [{ at: Math.max(0, H[0]), span: b[z] }];
  });
  const knots = [...new Set([0, ...screens.map((s) => s.at)])].sort((a, b) => a - b);
  const extent = [Math.min(target.box[z][0], floor[z][0]), Math.max(target.box[z][1], floor[z][1])],
    cache = new Map();
  const layers = knots.map((H) =>
    openIntervals(
      ...extent,
      screens.filter((b) => b.at <= H).map((b) => b.span),
    ).flatMap(([l, r]) => {
      const key = l + ',' + r;
      if (!cache.has(key)) cache.set(key, prepare(l, r));
      const read = cache.get(key);
      return read ? [{ l, r, read }] : [];
    }),
  );
  const moments = [...cache.values()].filter(Boolean).length;
  if (!moments) return;
  function lower(cell) {
    // The highest receiver height includes every potentially active screen
    // throughout the cell. Require its full lateral span to clear them.
    const H = height(cell[y]);
    if (H[0] <= 0) return zero();
    let a = 0,
      b = knots.length - 1;
    while (a < b) {
      const i = (a + b + 1) >> 1;
      if (H[1] >= knots[i]) a = i;
      else b = i - 1;
    }
    const row = layers[a],
      v = cell[z];
    a = 0;
    b = row.length;
    while (a < b) {
      const i = (a + b) >> 1;
      if (row[i].r <= v[0]) a = i + 1;
      else b = i;
    }
    return a < row.length && row[a].l < v[0] && row[a].r > v[1] ? row[a].read(v, H) : zero();
  }
  return {
    strips: parts.size,
    heights: knots.length,
    moments,
    depthTerms: [...parts.values()].reduce((s, v) => s + v.terms, 0),
    lower,
    read: (p) => lower(p.map(I)),
  };
}

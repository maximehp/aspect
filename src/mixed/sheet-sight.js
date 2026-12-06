import { exact, addQ, subQ, mulQ, divQ, absQ, crossQ, dotQ } from '../authored-scalar.js';
import { point, dot, abs } from '../projective-geometry.js';
import { sheetChart } from '../sheet-geometry.js';
import { exactBoxGeometry } from '../rounded-box.js';
import { interval as I, add, mul, div, sqrt } from '../elementary-interval.js';

const zero = exact(0),
  one = exact(1);
const neg = (x) => ({ n: -x.n, d: x.d });
const cmp = (x, y) => Math.sign(Number(x.n * y.d - y.n * x.d));
const diff = (a, b) => a.map((x, j) => subQ(x, b[j]));
const at = (p, d, t) => p.map((x, j) => addQ(x, mulQ(t, d[j])));
const square = (x) => mulQ(x, x);

// Retain times for which offset + speed*t <= 0. Closed endpoints
// keep grazing and coincident contacts out of the clear class.
function clip(range, offset, speed) {
  if (!speed.n) return offset.n <= 0n;
  const t = divQ(neg(offset), speed);
  if (speed.n > 0n) {
    if (!range[1] || cmp(t, range[1]) < 0) range[1] = t;
  } else if (cmp(t, range[0]) > 0) range[0] = t;
  return !range[1] || cmp(...range) <= 0;
}
function slab(range, p, d, h) {
  return clip(range, subQ(p, h), d) && clip(range, subQ(neg(p), h), neg(d));
}

// For x=P/p + t D/d, the same oriented line parameter u=t p/d
// serves every owner. An affine form F/w has numerator F.P + u F.D
// and positive denominator wp. Only an admitted contact needs division.
function line(start, direction) {
  const P = point(start),
    D = point(direction);
  const p = P[3],
    d = D[3];
  D[3] = 0n;
  return { P, D, p, d };
}
function form(row, origin) {
  const values = point([...row, neg(dotQ(row, origin))]);
  return { w: values.pop(), coefficients: values };
}
function crossing(h, v) {
  return v > 0n ? { n: -h, d: v } : { n: h, d: -v };
}
function physicalTime(u, ray) {
  return exact({ n: u.n * ray.d, d: u.d * ray.p });
}
function coordinate({ coefficients, w }, ray, u) {
  return {
    n: dot(coefficients, ray.P) * u.d + dot(coefficients, ray.D) * u.n,
    d: w * ray.p * u.d,
  };
}
// A clipped interval also represents tangencies and contacts exactly
// at the current stop. The fillet law still decides the curved surface.
function withinSlabs(forms, half, ray, limit) {
  let lo = zero,
    hi = limit;
  for (const [j, { coefficients, w }] of forms.entries()) {
    const h = dot(coefficients, ray.P) * half[j].d,
      v = dot(coefficients, ray.D) * half[j].d,
      width = w * ray.p * half[j].n;
    if (!v) {
      if (abs(h) > width) return false;
      continue;
    }
    const near = crossing(h + (v > 0n ? width : -width), v),
      far = crossing(h - (v > 0n ? width : -width), v);
    if (cmp(near, lo) > 0) lo = near;
    if (!hi || cmp(far, hi) < 0) hi = far;
    if (cmp(lo, hi) > 0) return false;
  }
  return true;
}

// Between core planes the squared distance is convex quadratic.
// Decide admission exactly before enclosing the first contact and
// transforming its local gradient back by the transpose.
function roundedObstacle(shape) {
  const { center, axes, halfSize, radius } = exactBoxGeometry(shape);
  const core = halfSize.map((h) => subQ(h, radius)),
    r2 = square(radius);
  const local = (v) => axes.map((a) => dotQ(a, v));
  const forms = axes.map((row) => form(row, center));
  return (start, delta, limit, ray, stop) => {
    if (!withinSlabs(forms, halfSize, ray, stop)) return false;
    const p = local(diff(start, center)),
      d = local(delta),
      range = [zero, limit];
    if (!p.every((x, j) => slab(range, x, d[j], halfSize[j]))) return false;
    if (!range[1]) return { ambiguous: true };
    const gap = (x, j) => (cmp(absQ(x), core[j]) > 0 ? subQ(x, x.n < 0n ? neg(core[j]) : core[j]) : zero);
    const distance = (t) =>
      at(p, d, t)
        .map(gap)
        .reduce((s, x) => addQ(s, square(x)), zero);
    function contact(t) {
      if (!(t[0] > 0 && Number.isFinite(t[1]))) return { ambiguous: true };
      // The signed excess outside [-core,core] is monotone, even at
      // the seam between a flat face and a cylindrical fillet.
      const localNormal = p.map((x, j) => {
        const a = add(I(x), mul(t, I(d[j])));
        return a.map((v, e) => I(gap(exact(v), j))[e]);
      });
      const gradient = axes.map((_, j) =>
        axes.reduce((s, row, k) => add(s, mul(I(row[j]), localNormal[k])), I(0)),
      );
      const length = sqrt(gradient.reduce((s, x) => add(s, mul(x, x)), I(0)));
      if (!(length[0] > 0)) return { ambiguous: true };
      const incidence = gradient.reduce((s, x, j) => add(s, mul(x, I(delta[j]))), I(0));
      if (incidence[1] >= 0) return { ambiguous: true };
      return {
        lower: exact(t[0]),
        t: exact(t[1]),
        normal: gradient.map((x) => div(x, length)),
        end: start.map((x, j) => add(I(x), mul(I(delta[j]), t))),
      };
    }
    const cuts = [...range];
    for (const [j, h] of core.entries())
      if (d[j].n)
        for (const edge of [neg(h), h]) {
          const t = divQ(subQ(edge, p[j]), d[j]);
          if (cmp(t, range[0]) > 0 && cmp(t, range[1]) < 0) cuts.push(t);
        }
    cuts.sort(cmp);
    const initial = cmp(distance(cuts[0]), r2);
    if (initial <= 0) return initial < 0 ? { ambiguous: true } : contact(I(cuts[0]));
    for (const [i, t] of cuts.entries()) {
      if (!i || !cmp(cuts[i - 1], t)) continue;
      const mid = divQ(addQ(cuts[i - 1], t), exact(2));
      let a = zero,
        b = zero;
      for (const [j, x] of at(p, d, mid).entries()) {
        if (cmp(absQ(x), core[j]) <= 0) continue;
        a = addQ(a, square(d[j]));
        b = addQ(b, mulQ(d[j], subQ(p[j], x.n < 0n ? neg(core[j]) : core[j])));
      }
      if (!a.n) continue;
      const s = divQ(neg(b), a);
      if (cmp(s, cuts[i - 1]) <= 0) continue;
      const m = cmp(s, t) < 0 ? s : t;
      const value = cmp(distance(m), r2);
      if (value > 0) continue;
      if (!value) return contact(I(m));
      // Extend this piece's quadratic to its stationary point.
      const residual = at(p, d, mid).reduce((sum, x, j) => {
        if (cmp(absQ(x), core[j]) <= 0) return sum;
        const z = addQ(subQ(p[j], x.n < 0n ? neg(core[j]) : core[j]), mulQ(d[j], s));
        return subQ(sum, square(z));
      }, r2);
      const width = sqrt(I(divQ(residual, a)));
      return contact(add(I(s), [-width[1], -width[0]]));
    }
    return false;
  };
}

// Reuse the validated supporting planes when a convex body is present.
// An empty body family has no contact, even though every() is vacuously true.
export function sheetSight(room, faces) {
  const bodyCount = room.solids?.length;
  if (bodyCount !== 0 && (bodyCount !== 1 || !faces?.length)) return;
  const sheets = room.rectangles.map((s, id) => {
    const { center, axisU, axisV } = sheetChart(s),
      normal = crossQ(axisU, axisV),
      area2 = dotQ(normal, normal);
    if (!area2.n) return;
    const dual = [crossQ(axisV, normal), crossQ(normal, axisU)].map((row) => row.map((x) => divQ(x, area2)));
    return {
      id,
      center,
      normal,
      dual,
      plane: form(normal, center).coefficients,
      chart: dual.map((row) => form(row, center)),
    };
  });
  if (sheets.some((s) => !s)) return;
  const rounded = room.roundedBoxes.map(roundedObstacle);
  const ball = room.roundedBoxes.findIndex(
    (b) => b.material?.kind === 'dielectric' && b.halfSize.every((x) => x === b.radius),
  );
  const sphere = ball >= 0 && exactBoxGeometry(room.roundedBoxes[ball]);
  return function firstContact(start, d) {
    let nearest,
      ambiguous = false;
    const parallel = [],
      ray = line(start, d);
    let stop;
    for (const sheet of sheets) {
      const speed = dot(sheet.plane, ray.D),
        height = dot(sheet.plane, ray.P);
      if (!speed) {
        if (!height) parallel.push({ dual: sheet.dual, offset: diff(start, sheet.center) });
        continue;
      }
      const t = crossing(height, speed);
      if (t.n <= 0n || (stop && cmp(t, stop) > 0)) continue;
      const u = coordinate(sheet.chart[0], ray, t);
      if (abs(u.n) > u.d) continue;
      const v = coordinate(sheet.chart[1], ray, t);
      if (abs(v.n) > v.d) continue;
      ambiguous = abs(u.n) === u.d || abs(v.n) === v.d || (!!stop && cmp(t, stop) === 0);
      stop = t;
      nearest = { id: sheet.id, side: speed < 0n ? 1 : -1, u, v, normal: sheet.normal };
    }
    if (nearest) {
      nearest.t = physicalTime(stop, ray);
      nearest.u = exact(nearest.u);
      nearest.v = exact(nearest.v);
    }
    const span = [zero, nearest?.t];
    if (
      bodyCount &&
      faces.every(({ origin, raw }) => clip(span, dotQ(raw, diff(start, origin)), dotQ(raw, d)))
    ) {
      if (!span[0].n) return;
      const point = at(start, d, span[0]);
      const touching = faces.flatMap(({ origin, raw }, i) => (dotQ(raw, diff(point, origin)).n ? [] : [i]));
      ambiguous = touching.length !== 1 || (!!nearest && !cmp(span[0], nearest.t));
      nearest = { solid: 0, face: touching[0], t: span[0] };
    }
    if (sphere) {
      const offset = diff(start, sphere.center),
        a = dotQ(d, d),
        b = dotQ(offset, d);
      const c = subQ(dotQ(offset, offset), square(sphere.radius));
      if (c.n <= 0n) return;
      const disc = subQ(square(b), mulQ(a, c));
      if (b.n < 0n && disc.n >= 0n) {
        const mid = divQ(neg(b), a);
        const gap = sqrt(I(divQ(disc, square(a))));
        const t = add(I(mid), [-gap[1], -gap[0]]);
        if (!t.every(Number.isFinite) || t[0] <= 0) return;
        if (!nearest || cmp(exact(t[0]), nearest.t) <= 0) {
          if (!disc.n || (nearest && cmp(exact(t[1]), nearest.t) >= 0)) return;
          nearest = {
            sphere: ball,
            offset,
            lower: exact(t[0]),
            t: exact(t[1]),
            end: start.map((x, j) => add(I(x), mul(I(d[j]), t))),
          };
          ambiguous = false;
        }
      }
    }
    for (const [id, contact] of rounded.entries()) {
      if (id === ball) continue;
      // The nearest sheet remains a valid outer stop after a nearer
      // convex or rounded hit. The exact contact uses the tighter limit.
      const candidate = contact(start, d, nearest?.t, ray, stop);
      if (!candidate) continue;
      if (candidate.ambiguous) return;
      if (nearest && cmp(candidate.t, nearest.lower ?? nearest.t) >= 0) return;
      nearest = { rounded: id, ...candidate };
      ambiguous = false;
    }
    if (ambiguous) return;
    for (const { dual, offset } of parallel) {
      const range = [zero, nearest?.t];
      if (dual.every((row) => slab(range, dotQ(row, offset), dotQ(row, d), one)) && range[1].n > 0n) return;
    }
    if (!nearest) return { escape: true };
    return nearest.end ? nearest : { ...nearest, end: at(start, d, nearest.t) };
  };
}

// Angular flux of a translating finite black-backed sheet. Use the
// swept physical edges directly, including a change in plane depth.
import { exact, addQ, subQ, mulQ, divQ, dotQ, crossQ, roundedNumber } from '../authored-scalar.js';
import { interval as I, add, mul, div } from '../elementary-interval.js';
const axes = [0, 1, 2],
  zero = exact(0),
  one = exact(1);
const neg = (x) => [-x[1], -x[0]],
  sub = (x, y) => add(x, neg(y));
const dot = (a, b) => a.map((x, j) => mul(x, b[j])).reduce(add);
const difference = (a, b) => a.map((x, j) => subQ(x, b[j]));
const product = (a, b) => (a && b ? mul(I(a), I(b))[1] : 0);
const plus = (a, b) => (a && b ? add(I(a), I(b))[1] : a || b);

// For fixed p,d the intersection depth and the two material
// coordinates are affine in motion time. All active times form one
// closed interval. Zero depth is impossible inside the swept sheet
// because the entire sweep is disjoint from the control box.
export function sweepRay(sheet, shift, background, point, direction, restrict) {
  const p = point.map(exact),
    d = direction.map(exact),
    dn = dotQ(sheet.N, d);
  let lo = zero,
    hi = one;
  function positive(a, b) {
    if (!b.n) return a.n >= 0n;
    const root = divQ(subQ(zero, a), b);
    if (b.n > 0n) {
      if (subQ(root, lo).n > 0n) lo = root;
    } else if (subQ(root, hi).n < 0n) hi = root;
    return subQ(hi, lo).n >= 0n;
  }
  function crosses() {
    if (!dn.n) return false;
    const delta = difference(sheet.center, p);
    const depth = divQ(dotQ(sheet.N, delta), dn),
      speed = divQ(dotQ(sheet.N, shift), dn);
    if (!positive(depth, speed)) return false;
    if (background && !positive(subQ(background.t, depth), subQ(zero, speed))) return false;
    for (const row of sheet.rows) {
      const slope = dotQ(row, d);
      const a = subQ(mulQ(depth, slope), dotQ(row, delta)),
        b = subQ(mulQ(speed, slope), dotQ(row, shift));
      if (!positive(addQ(one, a), b) || !positive(subQ(one, a), subQ(zero, b))) return false;
    }
    return true;
  }
  const active = crosses(),
    front = dn.n < 0n ? sheet.rgb : [0, 0, 0],
    back = background?.rgb ?? [0, 0, 0];
  const width = active ? subQ(hi, lo) : zero;
  if (restrict) return restrict(active ? [lo, hi] : undefined, front, back, p, d);
  const [lower, upper] = active ? [I(lo), I(hi)] : [undefined, undefined];
  return {
    interval: active ? [lower.slice(), upper.slice()] : undefined,
    mean: back.map((x, c) => roundedNumber(addQ(exact(x), mulQ(width, subQ(exact(front[c]), exact(x)))))),
    at(t) {
      if (!Number.isFinite(t) || t < 0 || t > 1) return;
      if (!active || t < lower[0] || t > upper[1]) return [...back];
      if (t >= lower[1] && t <= upper[0]) return [...front];
      const q = exact(t);
      return [...(active && subQ(q, lo).n >= 0n && subQ(hi, q).n >= 0n ? front : back)];
    },
  };
}

// An edge y(t,u) has angular Jacobian |(velocity cross tangent)·(y-p)|/r³.
// Its numerator is independent of t,u. A second cosine projects onto
// the control face. Convexity bounds the mean positive numerator by
// averaging its four corner values. This pays per unit motion time.
export function sweepPower(sheet, shift, faces, contrast, background) {
  // Use the identical arithmetic order for a reversed physical sweep.
  if (shift.find((x) => x.n)?.n < 0n) {
    const end = { ...sheet, center: sheet.center.map((x, j) => addQ(x, shift[j])) };
    const reverse = sweepPower(
      end,
      shift.map((x) => subQ(zero, x)),
      faces,
      contrast,
      background,
    );
    return reverse && { ...reverse, gained: reverse.lost, lost: reverse.gained };
  }
  const gained = [0, 0, 0],
    lost = [0, 0, 0];
  const basis = [sheet.axisU, sheet.axisV];
  let edges = 0,
    terms = 0;
  for (let j = 0; j < 2; j++) {
    const tangent = basis[1 - j];
    const cross = crossQ(shift, tangent);
    if (!cross.some((x) => x.n)) continue;
    for (const sign of [-1, 1]) {
      edges++;
      const offset = sheet.center.map((x, k) => addQ(x, mulQ(exact(sign), basis[j][k])));
      // The determinant is constant along the sweep. The same midpoint
      // gives identical outward rounding when reversing motion.
      const middle = offset.map((x, k) => I(addQ(x, mulQ(exact(0.5), shift[k]))));
      const normal = cross.map((x) => mul(I(sign * (j ? -1 : 1)), I(x)));
      const box = offset.map((x, k) => {
        const a = I(x),
          b = I(addQ(x, shift[k])),
          e = I(tangent[k]);
        const h = Math.max(-e[0], e[1]);
        return add([Math.min(a[0], b[0]), Math.max(a[1], b[1])], [-h, h]);
      });
      for (const face of faces) {
        const delta = box.map((v, k) => sub(v, face.box[k]));
        const reach = mul(I(face.sign), delta[face.axis])[1];
        if (reach <= 0) continue;
        const squared = delta
          .map(([l, h]) => {
            const d = I(Math.max(0, l, -h));
            return mul(d, d);
          })
          .reduce(add);
        if (!(squared[0] > 0)) return;
        const depth = dot(sheet.normal, delta);
        const free = axes.filter((k) => k !== face.axis);
        const flux = Array.from({ length: 4 }, (_, i) =>
          dot(
            normal,
            middle.map((x, k) => {
              const j = free.indexOf(k);
              return sub(x, I(face.box[k][j < 0 ? 0 : (i >> j) & 1]));
            }),
          ),
        );
        terms++;
        const price = div(mul(mul(I(0.5), I(face.area)), I(reach)), mul(squared, squared))[1];
        for (const side of [-1, 1]) {
          if (!contrast && mul(I(side), depth)[1] <= 0) continue;
          if (contrast && side > 0) continue;
          for (const entering of [true, false]) {
            const orientation = I(side * (entering ? 1 : -1));
            const amount = flux.reduce((s, v) => plus(s, Math.max(0, mul(orientation, v)[1])), 0);
            if (!amount) continue;
            const weight = product(price, amount);
            for (const c of axes) {
              const lit = side < 0 ? sheet.rgb[c] : 0;
              const high = contrast ? contrast[c] : lit,
                low = contrast ? contrast[c] : -background[c];
              const up = entering ? gained : lost,
                down = entering ? lost : gained;
              up[c] = plus(up[c], product(weight, Math.max(0, high)));
              down[c] = plus(down[c], product(weight, Math.max(0, -low)));
            }
          }
        }
      }
    }
  }
  if (![...gained, ...lost].every(Number.isFinite)) return;
  return { gained, lost, edges, terms };
}

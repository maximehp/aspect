// Pull the front-reflection integral back to the illuminated carrier.
// The minimum of |b-x|+|q-x| on the closed sphere is unique when the
// segment bq misses the ball. Its tangent Hessian gives the flux Jacobian.
import { dot, sub, scale, add, at, unit } from './geometry.js';
import { pencilEnvelope } from './pencil-envelope.js';
const mag = (v) => Math.hypot(...v),
  mid = (b) => b.map(([l, h]) => (l + h) / 2);
const radius = (b) => Math.hypot(...b.map(([l, h]) => (h - l) / 2));
const vertices = (b) => Array.from({ length: 8 }, (_, i) => b.map((v, k) => v[(i >> k) & 1]));
function separated(shape, points, planes) {
  if (shape.vertices && points.every((p) => dot(shape.n, sub(p, shape.center)) > 2e-9)) return true;
  if (shape.vertices && points.every((p) => dot(shape.n, sub(p, shape.center)) < -2e-9)) return true;
  return planes.some(([a, b, c, h]) => {
    const n = [a, b, c];
    const lo = shape.vertices
      ? Math.min(...shape.vertices.map((p) => dot(n, p)))
      : dot(n, shape.center) -
        (shape.axes
          ? shape.fillet +
            shape.axes.reduce((s, v, j) => s + Math.abs(dot(v, n)) * (shape.halfSize[j] - shape.fillet), 0)
          : shape.radius);
    return lo > h + 2e-9;
  });
}
export function reflectionMeasure(g, ball, floor, receiver, side, box) {
  const start = performance.now(),
    b = mid(box),
    q = mid(floor.box),
    rb = radius(box),
    rq = radius(floor.box),
    r = ball.radius,
    C = ball.center;
  const link = sub(q, b),
    closest = at(b, link, Math.max(0, Math.min(1, dot(sub(C, b), link) / dot(link, link))));
  if (mag(sub(closest, C)) - Math.max(rb, rq) <= r + 1e-9) return;
  let n = unit(add(unit(sub(b, C)), unit(sub(q, C)))),
    x,
    u,
    v,
    sum,
    res,
    iterations = 0;
  do {
    x = at(C, n, r);
    u = unit(sub(b, x));
    v = unit(sub(q, x));
    sum = add(u, v);
    res = mag(sub(sum, scale(n, mag(sum))));
    if (res < 1e-11) break;
    n = unit(add(n, unit(sum)));
    iterations++;
  } while (iterations < 96);
  if (!(res < 1e-11)) return;
  const db = mag(sub(b, x)),
    dq = mag(sub(q, x));
  if (db <= rb || dq <= rq) return;
  const perturb = res + rb / Math.sqrt(db * (db - rb)) + rq / Math.sqrt(dq * (dq - rq)) + 2e-11;
  // Monotonicity of the gradient of this convex length functional yields
  // (lambda+lambda0)*|n-n0|/2 <= perturb for every endpoint pair.
  const dn = (2 * perturb) / mag(sum),
    dx = r * dn,
    eb = rb + dx,
    eq = rq + dx;
  if (db <= eb || dq <= eq) return;
  const eu = eb / Math.sqrt(db * (db - eb)),
    ev = eq / Math.sqrt(dq * (dq - eq));
  const cos = dot(n, u),
    cl = Math.max(0, cos - dn - eu - 2e-10),
    ch = Math.min(1, cos + dn + eu + 2e-10);
  if (!(cl > 0)) return;
  const nB = scale(receiver.n, side ? -1 : 1),
    bc = -dot(nB, u),
    fc = -dot(floor.normal, v);
  if (bc - eu <= 0 || fc - ev <= 0) return;
  const points = vertices(x.map((v) => [v - dx, v + dx]));
  let clear = true,
    tests = 0;
  for (const [sheet, domain] of [
    [floor.floor, floor.box],
    [receiver, box],
  ]) {
    const p = [...points, ...vertices(domain)],
      h = pencilEnvelope(p);
    for (const s of g.shapes)
      if (s !== ball && s !== sheet) {
        tests++;
        if (!separated(s, p, h)) clear = false;
      }
  }
  const eta = ball.m.ior,
    ct = [cl, ch].map((c) => Math.sqrt(1 - (1 - c * c) / eta ** 2));
  function polarized(a, b) {
    const l = (a[0] - b[1]) / (a[0] + b[1]),
      h = (a[1] - b[0]) / (a[1] + b[0]);
    return [l * h <= 0 ? 0 : Math.min(l * l, h * h), Math.max(l * l, h * h)];
  }
  const s = polarized(
      [cl, ch],
      ct.map((c) => c * eta),
    ),
    p = polarized([cl * eta, ch * eta], ct);
  const K = [0, 1].map((j) => {
    const sign = j ? 1 : -1,
      D = db - sign * eb,
      H = dq - sign * eq,
      c = j ? ch : cl;
    const eig = j ? (2 * cl) / r : (2 * ch) / r + 1 / (db - eb) + 1 / (dq - eq);
    const w =
      j || clear
        ? (Math.min(1, bc + sign * (eu + 2e-10)) *
            Math.min(1, fc + sign * (ev + 2e-10)) *
            c *
            c *
            (s[j] + p[j]) *
            0.5) /
          (Math.PI * (D * H * eig) ** 2)
        : 0;
    return floor.sigma.map((k, i) =>
      Math.max(0, w * receiver.m.color[i] * Math.exp(-k * (D + H)) * (1 + sign * 1e-8)),
    );
  });
  return { K, clear, iterations, tests, dn, cosine: [cl, ch], ms: performance.now() - start };
}

import { transferIntegral } from './light-work.js';
// Boundary of a planar aperture after subtraction of a projected convex fillet.
// Coordinates are native sheet UV. Every curve is a homogeneous quadratic in
// z in [-1,1]; angular integration needs no tessellation of its ellipse arcs.
import { apertureMoments, jointTransfer } from './joint-aperture.js';
import {
  roots,
  crossingRoots,
  multiply,
  integral,
  chebyshev,
  reciprocalAndLog,
  inverseRoot,
} from './contour-polynomial.js';
import { dot, cross, sub, unit } from './cpu-geometry.js';
import { filletFootprint } from './fillet-footprint.js';
import { boundsOf, split } from '../research/lighting/aperture-partition.js';
import { emittedMeasure } from './angular-moments.js';
import { cosineMeasure } from './angular-aperture.js';
const clamp = (x) => Math.max(-1, Math.min(1, x));
const value = (c, t) => (c[2] * t + c[1]) * t + c[0];
const line = (a, b) => ({
  x: [(a[0] + b[0]) / 2, (b[0] - a[0]) / 2, 0],
  y: [(a[1] + b[1]) / 2, (b[1] - a[1]) / 2, 0],
  w: [1, 0, 0],
});
const point = (arc, t) => [value(arc.x, t) / value(arc.w, t), value(arc.y, t) / value(arc.w, t)];
function restrict(arc, a, b) {
  const m = (a + b) / 2,
    s = (b - a) / 2;
  const poly = (c) => [value(c, m), s * (c[1] + 2 * m * c[2]), s * s * c[2]];
  return { x: poly(arc.x), y: poly(arc.y), w: poly(arc.w), eye: arc.eye };
}
export function projectedFillet(face, box, eye) {
  const ax = unit(face.axisU),
    v = unit(face.axisV),
    n = unit(cross(ax, v));
  const tape = filletFootprint({ c: face.center, n, ax, v }, box, eye);
  if (!tape) return null;
  const count = tape[0],
    uScale = Math.hypot(...face.axisU),
    vScale = Math.hypot(...face.axisV);
  const bands = [],
    fns = [];
  for (let i = 1; i <= 4 * count; i += 4)
    bands.push([tape[i] / vScale, tape[i + 1] / vScale, tape[i + 2], tape[i + 3]]);
  for (let i = 1 + 4 * count; i < tape.length; i += 5)
    fns.push([
      tape[i] / uScale,
      tape[i + 1] / vScale,
      (tape[i + 2] * vScale) / uScale,
      tape[i + 3] / uScale,
      tape[i + 4] / vScale,
    ]);
  const xpos = ([x, y0, m, a, b], y) =>
    x + m * (y - y0) + a * Math.sqrt(Math.max(0, 1 - ((y - y0) / b) ** 2));
  function contains(x, y) {
    const band = bands.find(([lo, hi]) => y >= lo && y <= hi);
    return band && x >= xpos(fns[band[2]], y) && x <= xpos(fns[band[3]], y);
  }
  const arcs = [],
    forms = [];
  for (const side of [2, 3]) {
    const segments = [];
    for (const band of bands) {
      const previous = segments.at(-1);
      if (previous && previous[2] === band[side]) previous[1] = band[1];
      else segments.push([band[0], band[1], band[side]]);
    }
    for (let [lo, hi, id] of segments) {
      if (side === 2) [lo, hi] = [hi, lo];
      const f = fns[id],
        [x, y, m, a, b] = f;
      if (!a) {
        arcs.push(line([xpos(f, lo), lo], [xpos(f, hi), hi]));
        forms.push({ line: [1, -m, m * y - x] });
        continue;
      }
      forms.push({ ellipse: f });
      const start = Math.asin(clamp((lo - y) / b)),
        end = Math.asin(clamp((hi - y) / b)),
        mid = (start + end) / 2,
        t = Math.tan((end - start) / 4);
      const s = Math.sin(mid),
        c = Math.cos(mid);
      const poly = (center, r, tangent) => [center + r, 2 * t * tangent, t * t * (center - r)];
      arcs.push({
        x: poly(x, a * c + m * b * s, -a * s + m * b * c),
        y: poly(y, b * s, b * c),
        w: [1, 0, t * t],
      });
    }
  }
  for (const [band, k] of [
    [bands[0], 0],
    [bands.at(-1), 1],
  ]) {
    const y = band[k],
      a = [xpos(fns[band[2]], y), y],
      b = [xpos(fns[band[3]], y), y];
    if (a[0] !== b[0]) {
      arcs.push(k === 0 ? line(a, b) : line(b, a));
      forms.push({ line: [0, 1, -y] });
    }
  }
  // Bernstein control points enclose positive-weight rational quadratic arcs.
  const hull = arcs.flatMap((arc, i) => {
    const w = arc.w[0] - arc.w[2],
      control = [(arc.x[0] - arc.x[2]) / w, (arc.y[0] - arc.y[2]) / w];
    const points = [point(arc, -1), point(arc, 1), control];
    forms[i].bounds = arc.bounds = w > 0 ? boundsOf(points) : [-Infinity, Infinity, -Infinity, Infinity];
    arc.crossings = new WeakMap();
    arc.eye = eye;
    return points;
  });
  const bounds = arcs.every((a) => a.bounds.every(Number.isFinite))
    ? boundsOf(hull)
    : [-Infinity, Infinity, -Infinity, Infinity];
  return { arcs, contains, bounds, forms, eye, signature: tape.join(',') };
}
function overlaps(a, b) {
  return a[0] < b[1] && a[1] > b[0] && a[2] < b[3] && a[3] > b[2];
}
// Isolate all crossing events of a line or conic on an arc. Even-order
// tangencies leave the open interval on the same side. No field is sampled.
function touches(a, b) {
  return a[0] <= b[1] && a[1] >= b[0] && a[2] <= b[3] && a[3] >= b[2];
}
function onCurve(arc, form) {
  if (form.line) {
    const [a, b, c] = form.line;
    return arc.x.map((x, k) => a * x + b * arc.y[k] + c * arc.w[k]);
  }
  const [x, y, m, a, b] = form.ellipse,
    dy = arc.y.map((v, k) => v - y * arc.w[k]),
    dx = arc.x.map((v, k) => v - x * arc.w[k] - m * dy[k]);
  const xx = product(dx, dx),
    yy = product(dy, dy),
    ww = product(arc.w, arc.w);
  return xx.map((v, k) => b * b * v + a * a * yy[k] - a * a * b * b * ww[k]);
}
// Clip the entire union before integration. Each polygon edge participates
// once. A shared nontrivial conic is reported as an ambiguous contact.
export function intersectionBoundary(poly, masks) {
  const sides = poly.map(([x, y], i) => {
    const [u, v] = poly[(i + 1) % poly.length];
    return { a: y - v, b: u - x, c: x * v - y * u, knots: [-1, 1] };
  });
  const boundary = [];
  for (const mask of masks) {
    const others = masks.filter((other) => other !== mask && overlaps(other.bounds, mask.bounds));
    for (const arc of mask.arcs) {
      const knots = [-1, 1];
      for (const other of others) {
        if (!touches(arc.bounds, other.bounds)) continue;
        let hits = arc.crossings.get(other);
        if (hits === undefined) {
          hits = [];
          for (const form of other.forms) {
            if (!touches(arc.bounds, form.bounds)) continue;
            const equation = onCurve(arc, form);
            if (equation.every((v) => v === 0)) {
              hits = null;
              break;
            }
            hits.push(...crossingRoots(equation));
          }
          arc.crossings.set(other, hits);
        }
        if (hits === null) return null;
        knots.push(...hits);
      }
      for (const [i, e] of sides.entries()) {
        const coef = onCurve(arc, { line: [e.a, e.b, e.c] }),
          hits = [];
        roots(hits, coef[2], coef[1], coef[0]);
        for (const t of [-1, 1])
          if (
            Math.abs(value(coef, t)) <=
            8 * Number.EPSILON * (Math.abs(coef[0]) + Math.abs(coef[1]) + Math.abs(coef[2]))
          )
            hits.push(t);
        for (const t of hits) {
          knots.push(t);
          const p = point(arc, t),
            v = poly[i],
            w = poly[(i + 1) % poly.length];
          const k = Math.abs(w[0] - v[0]) > Math.abs(w[1] - v[1]) ? 0 : 1;
          if (w[k] !== v[k]) {
            const s = (2 * (p[k] - v[k])) / (w[k] - v[k]) - 1;
            if (s > -1 && s < 1) e.knots.push(s);
          }
        }
      }
      knots.sort((a, b) => a - b);
      for (let k = 1; k < knots.length; k++) {
        const a = knots[k - 1],
          b = knots[k];
        if (b <= a) continue;
        const [x, y] = point(arc, (a + b) / 2);
        if (sides.every((e) => e.a * x + e.b * y + e.c > 0) && others.every((m) => !m.contains(x, y)))
          boundary.push(restrict(arc, a, b));
      }
    }
  }
  for (const [i, e] of sides.entries()) {
    e.knots.sort((a, b) => a - b);
    const arc = line(poly[i], poly[(i + 1) % poly.length]);
    for (let k = 1; k < e.knots.length; k++) {
      const a = e.knots[k - 1],
        b = e.knots[k];
      if (b <= a) continue;
      const q = point(arc, (a + b) / 2);
      if (masks.some((m) => m.contains(...q))) boundary.push(restrict(arc, a, b));
    }
  }
  return boundary;
}
const product = (a, b) => {
  const c = Array(a.length + b.length - 1).fill(0);
  for (let i = 0; i < a.length; i++) for (let j = 0; j < b.length; j++) c[i + j] += a[i] * b[j];
  return c;
};
// Wronskian of two quadratics in ascending powers.
const wr = (a, b) => [a[0] * b[1] - a[1] * b[0], 2 * (a[0] * b[2] - a[2] * b[0]), a[1] * b[2] - a[2] * b[1]];
function cheb4(d) {
  return [d[0] + d[2] / 2 + (3 * d[4]) / 8, d[1] + (3 * d[3]) / 4, d[2] / 2 + d[4] / 2, d[3] / 4, d[4] / 8];
}
function reciprocalIntegral(num, den, floor) {
  // Exact primitive for a straight edge (constant numerator).
  if (!den[4] && !den[3] && !num[1] && !num[2]) {
    const [c, b, a] = den;
    if (!a) return b ? (num[0] * Math.log1p((2 * b) / (c - b))) / b : (2 * num[0]) / c;
    const d = Math.sqrt(Math.max(0, 4 * a * c - b * b));
    if (d > 0) return (2 * num[0] * Math.atan2(2 * a * d, 2 * a * (c - a))) / d;
  }
  const coeff = cheb4(den),
    radius = coeff.slice(1).reduce((a, v) => a + Math.abs(v), 0);
  if (radius === 0) return (2 * num[0] + (2 * num[2]) / 3) / coeff[0];
  const hi = coeff[0] + radius,
    lo = Math.max(floor, coeff[0] - radius);
  if (!(lo > 0 && hi >= lo)) return NaN;
  const center = (hi + lo) / 2,
    half = (hi - lo) / 2,
    q = (Math.sqrt(hi) - Math.sqrt(lo)) / (Math.sqrt(hi) + Math.sqrt(lo));
  const numNorm = num.reduce((a, x) => a + Math.abs(x), 0);
  const scale = 1 / Math.sqrt(lo * hi);
  if (!numNorm) return 0;
  const order = Math.max(1, Math.ceil(Math.log((2e-14 * (1 - q)) / (4 * numNorm * scale)) / Math.log(q)));
  // A poorly conditioned curve cannot establish a floating-point enclosure.
  if (!Number.isFinite(order) || order > 160) return NaN;
  const z = coeff.map((v, i) => (v - (i ? 0 : center)) / half);
  const integrate = (c) => {
    let s = 0;
    for (let i = 0; i < c.length; i += 2) s += (2 * c[i]) / (1 - i * i);
    return s;
  };
  let last = [],
    current = [num[0] + num[2] / 2, num[1], num[2] / 2],
    answer = integrate(current),
    weight = 1;
  for (let n = 1; n <= order; n++) {
    const next = new Float64Array(current.length + 4);
    for (let i = 0; i < current.length; i++)
      for (let k = 0; k < 5; k++) {
        const v = current[i] * z[k] * (n === 1 ? 0.5 : 1);
        next[i + k] += v;
        next[Math.abs(i - k)] += v;
      }
    for (let i = 0; i < last.length; i++) next[i] -= last[i];
    weight *= -q;
    answer += 2 * weight * integrate(next);
    last = current;
    current = next;
  }
  return answer * scale;
}
function contourMeasure(p, n, face, arcs) {
  const U = unit(face.axisU),
    N = unit(cross(face.axisU, face.axisV)),
    V = cross(N, U),
    d = sub(face.center, p);
  const h = dot(N, d),
    a = dot(U, n),
    b = dot(V, n),
    c = h * dot(N, n);
  if (!h) return 0;
  let total = 0;
  for (const arc of arcs) {
    const project = (u) =>
      arc.w.map((w, i) => dot(d, u) * w + dot(face.axisU, u) * arc.x[i] + dot(face.axisV, u) * arc.y[i]);
    const X = project(U),
      Y = project(V),
      W = arc.w;
    const xy = wr(X, Y),
      wy = wr(W, Y),
      wx = wr(W, X);
    const num = xy.map((v, i) => (Math.abs(h) / (2 * Math.PI)) * ((c / (h * h)) * v - a * wy[i] + b * wx[i]));
    const xx = product(X, X),
      yy = product(Y, Y),
      ww = product(W, W);
    const den = xx.map((v, k) => v + yy[k] + h * h * ww[k]);
    const wMin = Math.min(
      value(W, -1),
      value(W, 1),
      W[2] > 0 && Math.abs(W[1]) < 2 * W[2] ? W[0] - W[1] ** 2 / (4 * W[2]) : Infinity,
    );
    total += reciprocalIntegral(num, den, h * h * wMin * wMin);
  }
  return total;
}
// Solid angle of a finite lamp-lit aperture, seen by the lamp itself. The
// lift of its corner-ball silhouette lies on a small circle. Along such an
// arc the length of the homogeneous direction is a quadratic: the supporting
// cone gives |D|=(C·D)/sqrt(|C|²-r²). Recover its coefficients from |D|².
function sourceMeasure(eye, face, arcs) {
  const N = unit(cross(face.axisU, face.axisV)),
    d = sub(face.center, eye),
    h = dot(N, d),
    axis = N.map((x) => x * Math.sign(h));
  const areaScale = Math.hypot(...cross(face.axisU, face.axisV));
  let angle = 0,
    area = 0;
  for (const arc of arcs) {
    const W = arc.w,
      direction = d.map((v, k) =>
        W.map((w, i) => v * w + face.axisU[k] * arc.x[i] + face.axisV[k] * arc.y[i]),
      );
    const xy = wr(arc.x, arc.y),
      ww = product(W, W),
      wMin = Math.max(0, Math.min(W[0] - Math.abs(W[1]), value(W, 1), value(W, -1)));
    area += (areaScale / 2) * reciprocalIntegral(xy, ww, wMin * wMin);
    if (!arc.x[2] && !arc.y[2] && !W[2]) {
      const A = unit(direction.map((c) => value(c, -1))),
        B = unit(direction.map((c) => value(c, 1)));
      angle += 2 * Math.atan2(dot(axis, cross(A, B)), 1 + dot(axis, A) + dot(axis, B) + dot(A, B));
    } else {
      const square = direction.map((c) => product(c, c)).reduce((a, b) => a.map((v, i) => v + b[i]));
      const l = Math.sqrt(square[0]),
        m = square[1] / (2 * l),
        L = [l, m, (square[2] - m * m) / (2 * l)];
      const den = product(
        L,
        L.map((v, i) => v + Math.abs(h) * W[i]),
      );
      // axis·(D × D') includes the shift from the eye to the sheet origin.
      const sum = [0, 0, 0];
      for (let k = 0; k < 3; k++) {
        const ab = wr(direction[(k + 1) % 3], direction[(k + 2) % 3]);
        for (let i = 0; i < 3; i++) sum[i] += axis[k] * ab[i];
      }
      if (arc.eye === eye) {
        angle += reciprocalIntegral(sum, den, 2 * h * h * wMin * wMin);
      } else {
        // A contour cast from a different point generally lifts to a
        // nonspherical conic. Rationalize the monopole solid-angle form.
        const radial = square.map((v, i) => v - h * h * ww[i]),
          inverse = reciprocalAndLog(radial);
        const root = inverseRoot(square, h * h * wMin * wMin);
        if (!inverse || !root) {
          angle = NaN;
          continue;
        }
        const numerator = multiply(chebyshev(W), root).map((v) => -Math.abs(h) * v);
        numerator[0] += 1;
        angle += integral(multiply(multiply(chebyshev(sum), inverse.inverse), numerator));
      }
    }
  }
  return { solidAngle: angle * Math.sign(h), area };
}
function polygonSource(eye, face, poly) {
  const N = unit(cross(face.axisU, face.axisV)),
    h = dot(N, sub(face.center, eye)),
    axis = N.map((x) => x * Math.sign(h));
  const directions = poly.map(([u, v]) =>
    unit(face.center.map((x, k) => x - eye[k] + u * face.axisU[k] + v * face.axisV[k])),
  );
  let angle = 0,
    twiceArea = 0;
  for (let i = 0; i < poly.length; i++) {
    const j = (i + 1) % poly.length,
      A = directions[i],
      B = directions[j];
    angle += 2 * Math.atan2(dot(axis, cross(A, B)), 1 + dot(axis, A) + dot(axis, B) + dot(A, B));
    twiceArea += poly[i][0] * poly[j][1] - poly[i][1] * poly[j][0];
  }
  return {
    solidAngle: Math.sign(h) * angle,
    area: (twiceArea * Math.hypot(...cross(face.axisU, face.axisV))) / 2,
  };
}
// Reuse only geometry and lamp solid angle on an identical physical domain.
const boundaryCache = new WeakMap();
function apertureBoundary(poly, masks, bounds) {
  let cache = boundaryCache.get(masks);
  if (!cache) {
    cache = new WeakMap();
    boundaryCache.set(masks, cache);
  }
  let entry = cache.get(poly);
  if (!entry) {
    const active = [
      ...new Map(masks.filter((m) => overlaps(bounds, m.bounds)).map((m) => [m.signature, m])).values(),
    ];
    const dark = active.some((m) => poly.every(([u, v]) => m.contains(u, v)));
    entry = {
      active,
      dark,
      arcs: active.length && !dark ? intersectionBoundary(poly, active) : null,
      sourceByEye: new WeakMap(),
    };
    cache.set(poly, entry);
  }
  return entry;
}
// These are offline numeric comparisons. A collapsed pair is not a certificate
// for a truncated contour or for the rounded clipping endpoints.
export function apertureMeasures(p,n,face,polygon,masks,eye) {
  const value=compareMeasures(p,n,face,polygon,masks,eye);
  return {...value,certified:false};
}
function compareMeasures(p, n, face, polygon, masks, eye) {
  transferIntegral();
  const c = dot(n, sub(face.center, p)),
    a = dot(n, face.axisU),
    b = dot(n, face.axisV);
  const poly = polygon.some(([u, v]) => a * u + b * v + c < 0)
    ? split(polygon, a, b, c, 0, false)[0]
    : polygon;
  if (poly.length < 3) return { cosine: [0, 0], solidAngle: 0, area: 0 };
  const total = cosineMeasure(p, n, face, poly),
    bounds = boundsOf(poly);
  if (!masks.length) return { cosine: [total, total], ...(eye ? polygonSource(eye, face, poly) : null) };
  const entry = apertureBoundary(poly, masks, bounds);
  const { active, arcs, dark } = entry;
  if (dark) return { cosine: [0, 0], solidAngle: 0, area: 0 };
  const src = eye ? (entry.sourceByEye.get(eye) ?? polygonSource(eye, face, poly)) : null;
  if (!active.length) {
    if (eye) entry.sourceByEye.set(eye, src);
    return { cosine: [total, total], ...src };
  }
  if (arcs) {
    const shadow = contourMeasure(p, n, face, arcs);
    if (Number.isFinite(shadow)) {
      const visible = Math.max(0, Math.min(total, total - shadow));
      if (src) {
        if (entry.sourceByEye.has(eye)) return { cosine: [visible, visible], ...src };
        const removed = sourceMeasure(eye, face, arcs);
        if (Number.isFinite(removed.solidAngle) && Number.isFinite(removed.area)) {
          const source = {
            solidAngle: Math.max(0, src.solidAngle - removed.solidAngle),
            area: Math.max(0, src.area - removed.area),
          };
          entry.sourceByEye.set(eye, source);
          return { cosine: [visible, visible], ...source };
        }
      }
      return { cosine: [visible, visible] };
    }
  }
  if (active.length === 1) return { cosine: [0, total] };
  // Coincident supporting conics or insufficient arithmetic conditioning.
  // Bound their union with individually integrated, positive component areas.
  const parts = active.map((m) => {
    const arc = intersectionBoundary(poly, [m]),
      v = contourMeasure(p, n, face, arc);
    return Number.isFinite(v)
      ? [Math.min(total, Math.max(0, v)), Math.min(total, Math.max(0, v))]
      : [0, total];
  });
  return {
    cosine: [
      Math.max(0, total - parts.reduce((a, r) => a + r[1], 0)),
      total - Math.max(...parts.map((r) => r[0])),
    ],
  };
}

export function curvedMeasure(p, n, face, polygon, masks) {
  transferIntegral();
  return apertureMeasures(p, n, face, polygon, masks).cosine;
}

// Integrate the authored polynomial on the exposed domain for transfer. When
// an arc lacks a sufficiently conditioned analytic disk, bound its omitted
// emission using the exact visible cosine measure and the source range.
export function weightedAperture(p, n, face, polygon, masks, range) {
  transferIntegral();
  const c = dot(n, sub(face.center, p)),
    a = dot(n, face.axisU),
    b = dot(n, face.axisV);
  const poly = polygon.some(([u, v]) => a * u + b * v + c < 0)
    ? split(polygon, a, b, c, 0, false)[0]
    : polygon;
  const none = [0, 0, 0];
  if (poly.length < 3) return [none, none];
  const full = emittedMeasure(p, n, face, poly);
  if (!masks.length) return [full, full];
  const { active, dark, arcs } = apertureBoundary(poly, masks, boundsOf(poly));
  if (dark) return [none, none];
  if (!active.length || arcs?.length === 0) return [full, full];
  const shadow = arcs && emittedMeasure(p, n, face, poly, arcs);
  if (shadow && shadow.every(Number.isFinite)) {
    const v = full.map((x, k) => x - shadow[k]);
    return [v, v];
  }
  const total = cosineMeasure(p, n, face, poly),
    [lo, hi] = curvedMeasure(p, n, face, poly, masks),
    missing = [Math.max(0, total - hi), Math.max(0, total - lo)];
  const removed = [0, 1, 2].map((k) => range.flatMap((rgb) => missing.map((m) => m * rgb[k])));
  return [
    full.map((x, k) => Math.max(range[0][k] >= 0 ? 0 : -Infinity, x - Math.max(...removed[k]))),
    full.map((x, k) => x - Math.min(...removed[k])),
  ];
}

// The two positions remain independent arguments. Cache only geometric area
// moments on identical native contours. No previous radiance evaluation enters.
export function jointLampAperture(p, n, face, polygon, masks, eye, relative) {
  transferIntegral();
  const c = dot(n, sub(face.center, p)),
    a = dot(n, face.axisU),
    b = dot(n, face.axisV);
  const poly = polygon.some(([x, y]) => a * x + b * y + c < 0)
    ? split(polygon, a, b, c, 0, false)[0]
    : polygon;
  if (poly.length < 3) return { lower: 0, upper: 0 };
  const bounds = boundsOf(poly),
    entry = apertureBoundary(poly, masks, bounds);
  if (entry.dark) return { lower: 0, upper: 0 };
  if (entry.active.length && !entry.arcs) return null;
  if (entry.moments === undefined) {
    const lines = poly.map((q, i) => line(q, poly[(i + 1) % poly.length]));
    entry.moments = apertureMoments(poly, bounds, lines, entry.arcs ?? []);
  }
  return entry.moments
    ? jointTransfer(eye, p, n, face, unit(cross(face.axisU, face.axisV)), entry.moments, relative)
    : null;
}

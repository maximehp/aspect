// Whole receiving traces. A segment into a planar hemisphere cannot cross
// its supporting plane a second time. Closing openings in that plane only
// for the connectivity proof can therefore certify additional exact zeros.
import { opticalTopology } from '../../src/optical-topology.js';
import { dot, plane, cross, point, primitive } from '../../src/projective-geometry.js';
import { planeExtrema } from '../../src/shape-support.js';
import { cut } from './lamp-solid-angle.js';

const neg = (l) => l.map((x) => -x);
const delta = (p, q) => p.slice(0, 3).map((v, k) => v * q[3] - q[k] * p[3]);
function clear(target, source, blockers) {
  const all = [...target, ...source];
  const pending = new Set(blockers);
  function separate(l) {
    const ht = target.map((p) => dot(l, p)),
      hs = source.map((p) => dot(l, p));
    // Every receiver, including its edges, and almost every source point.
    if (
      ht.some((x) => x < 0n) ||
      hs.some((x) => x < 0n) ||
      !(ht.every((x) => x > 0n) || hs.some((x) => x > 0n))
    )
      return;
    for (const b of pending) {
      if (b.sheet ? b.vertices.every((p) => dot(l, p) <= 0n) : planeExtrema(b.support, l)[1] <= 0)
        pending.delete(b);
    }
  }
  for (const b of blockers)
    if (b.sheet) {
      for (const l of [b.sheet.support, ...b.sheet.sides]) {
        separate(l);
        separate(neg(l));
      }
    }
  for (let j = 2; j < all.length && pending.size; j++)
    for (let i = 1; i < j; i++)
      for (let k = 0; k < i; k++) {
        const n = cross(delta(all[i], all[k]), delta(all[j], all[k]));
        if (!n.some(Boolean)) continue;
        const l = plane(n, all[k]);
        separate(l);
        separate(neg(l));
      }
  return !pending.size;
}
export function horizonProducts(pose, g, owner) {
  const rec = g[owner],
    shape = pose.shapes[owner];
  if (!rec.sheet) return null;
  const planeNormal = rec.sheet.support.slice(0, 3);
  // A finite cap suffices. Failure to enclose an escape can only leave more
  // components connected. The cap never enters a lamp or a transfer expression.
  const span =
    Math.ceil(
      1 +
        Math.max(
          ...pose.shapes.flatMap((s) =>
            s.center.map(
              (x, k) =>
                Math.abs(x) +
                (s.axes
                  ? s.halfSize.reduce((a, b) => a + b, 0)
                  : Math.abs(s.axisU[k]) + Math.abs(s.axisV[k])),
            ),
          ),
          ...shape.center.map(Math.abs),
        ),
    ) * 4;
  const k = planeNormal.findIndex((x) => x !== 0n);
  const e = (k) => [0, 1, 2].map((i) => (i === k ? span : 0));
  const axial = planeNormal.filter(Boolean).length === 1;
  const enlarge = (v) => {
    const factor = 2 ** Math.ceil(Math.log2(span / Math.max(...v.map(Math.abs))));
    return v.map((x) => x * factor);
  };
  const cap = {
    center: shape.center,
    axisU: axial ? e((k + 1) % 3) : enlarge(shape.axisU),
    axisV: axial ? e((k + 2) % 3) : enlarge(shape.axisV),
  };
  if (
    dot(rec.sheet.support, point(cap.center)) ||
    [cap.axisU, cap.axisV].some((v) => dot(planeNormal, point(v).slice(0, 3)))
  )
    return [];
  const graph = opticalTopology([...pose.shapes, cap], pose.lightPosition);
  return [1, -1].map((sign) => {
    const H = sign > 0 ? rec.sheet.support : neg(rec.sheet.support);
    const components = new Set(graph.traces[owner].map((r) => (sign > 0 ? r.front : r.back)));
    const normal = primitive(H.slice(0, 3)).map((x) => {
      const n = Number(x);
      return Number.isSafeInteger(n) ? n : x.toString();
    });
    const rows = g.map((s, i) => {
      const id = pose.shapes[i].id;
      const zero = (reason) => ({ source: id, status: 'zero', reason });
      if (i === owner) return zero('self');
      if (!s.sheet) {
        if (planeExtrema(s.support, H)[1] <= 0) return zero('oriented half-space');
        if (graph.solidDomains(i).every((c) => !components.has(c)))
          return zero('disconnected in the receiving half-space');
        return { source: id, status: 'curved source' };
      }
      const heights = s.vertices.map((q) => dot(H, q));
      if (heights.every((x) => x <= 0n)) return zero('oriented half-space');
      const side = rec.vertices.map((q) => dot(s.sheet.support, q));
      if (side.every((x) => !x)) return zero('coplanar');
      const fronts = side.some((x) => x > 0n),
        backs = side.some((x) => x < 0n);
      const live = graph.traces[i].some(
        (r) => (fronts && components.has(r.front)) || (backs && components.has(r.back)),
      );
      if (!live) return zero('disconnected in the receiving half-space');
      const poly = heights.every((x) => x >= 0n) ? s.vertices : cut(s.vertices, heights)[0];
      if ((fronts && backs) || side.some((x) => !x))
        return { source: id, status: 'source-plane contact or crossing' };
      if (
        !clear(
          rec.vertices,
          poly,
          g.filter((x) => x !== s && x !== rec),
        )
      )
        return { source: id, status: 'mutual aperture unresolved' };
      return { source: id, status: 'fixed physical aperture', side: fronts ? 1 : -1, vertices: poly };
    });
    const eye = point(pose.lightPosition);
    const illuminated = pose.lampRGB.some(Boolean) && dot(H, eye) > 0n;
    return {
      receiver: shape.id,
      side: sign,
      color: shape.color,
      center: shape.center,
      emission: shape.emission ?? [],
      lamp: !illuminated
        ? 'zero'
        : clear(
              [eye],
              rec.vertices,
              g.filter((s) => s !== rec),
            )
          ? 'clear'
          : 'unclassified',
      normal,
      vertices: rec.vertices,
      reachesExterior: components.has(graph.exterior),
      rows,
    };
  });
}

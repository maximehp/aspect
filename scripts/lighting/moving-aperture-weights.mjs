// Transpose the stationary receiver quadrature into the moving source's
// translation coordinate. Each interval carries the original RGB weight
// and material argument. Penumbrae retain the complete finite-area law.
import { dot, cross, sub } from '../../src/mixed/geometry.js';
import { enclosedPoint } from '../../src/mixed/glazed-enclosures.js';
import { localDrive } from '../../src/mixed/transport.js';

function panel(body) {
  if (body.le || !['diffuse', 'glossy'].includes(body.m.kind)) return;
  if (body.vertices && body.sides) return { body, center: body.center, n: body.n, v: body.vertices };
  if (!body.fillet) return;
  const { axes, halfSize, fillet, center } = body;
  if (!axes.every((a, i) => axes.every((b, j) => Math.abs(dot(a, b) - Number(i === j)) < 1e-13))) return;
  // A rectangle strictly inside the middle section of the rounded solid.
  // At its corner the distance from the core is sqrt(2) * 0.69 radius.
  const k = halfSize.indexOf(Math.min(...halfSize)),
    a = (k + 1) % 3,
    b = (k + 2) % 3;
  const v = [
    [-1, -1],
    [1, -1],
    [1, 1],
    [-1, 1],
  ].map(([u, w]) =>
    center.map(
      (c, j) =>
        c + u * axes[a][j] * (halfSize[a] - 0.31 * fillet) + w * axes[b][j] * (halfSize[b] - 0.31 * fillet),
    ),
  );
  return { body, center, n: axes[k], v };
}

// q(t) = q0 + t e. For a gate, each cone face must admit some
// source corner. For an occluder every face must admit every corner.
function pencil(p, shape, source, axis, reach, inside, work) {
  const { v, center, n } = shape,
    h = dot(n, sub(center, p));
  if (Math.abs(h) < 1e-8) return inside ? null : [-reach, reach];
  const tol = 1e-9 * (1 + reach + source.scale + Math.max(...p.map(Math.abs)));
  let lo = -reach,
    hi = reach;
  const constrain = (a, origin) => {
    const length = Math.hypot(...a);
    if (!(length > 1e-13)) return !inside;
    const offset = dot(a, sub(source.center, origin)),
      spread = Math.abs(dot(a, source.u)) + Math.abs(dot(a, source.v));
    const b = offset + (inside ? -1 : 1) * (spread + tol * length),
      slope = a[axis];
    work.planeTests++;
    if (slope === 0) return b >= 0;
    const cut = -b / slope;
    if (slope > 0) lo = Math.max(lo, cut);
    else hi = Math.min(hi, cut);
    return lo <= hi;
  };
  if (
    !constrain(
      n.map((x) => Math.sign(h) * x),
      center,
    )
  )
    return null;
  for (let j = 0; j < v.length; j++) {
    let a = cross(sub(v[j], p), sub(v[(j + 1) % v.length], p));
    const facing = dot(a, sub(center, p));
    if (Math.abs(facing) < 1e-12 * Math.hypot(...a)) return inside ? null : [-reach, reach];
    if (facing < 0) a = a.map((x) => -x);
    if (!constrain(a, p)) return null;
  }
  return [lo, hi];
}
function intervalTree(entries) {
  const centers = [],
    links = [],
    thresholds = [],
    indices = [];
  function build(items) {
    if (!items.length) return -1;
    items.sort((a, b) => a[0] - b[0]);
    const center = items[items.length >> 1][0],
      left = [],
      right = [],
      across = [];
    for (const item of items) (item[1] < center ? left : item[0] > center ? right : across).push(item);
    const node = centers.length;
    centers.push(center);
    links.push(-1, -1, indices.length, across.length);
    for (const item of across) {
      thresholds.push(item[0]);
      indices.push(item[2]);
    }
    across.sort((a, b) => b[1] - a[1]);
    for (const item of across) {
      thresholds.push(item[1]);
      indices.push(item[2]);
    }
    links[4 * node] = build(left);
    links[4 * node + 1] = build(right);
    return node;
  }
  build(entries);
  return {
    centers: Float64Array.from(centers),
    links: Int32Array.from(links),
    thresholds: Float64Array.from(thresholds),
    indices: Uint32Array.from(indices),
  };
}
function collect(tree, t, out, work) {
  let node = tree.centers.length ? 0 : -1;
  while (node !== -1) {
    work.indexNodes++;
    const left = t <= tree.centers[node],
      base = 4 * node,
      size = tree.links[base + 3];
    const start = tree.links[base + 2] + (left ? 0 : size);
    for (let j = start; j < start + size; j++) {
      work.intervalTests++;
      if (left ? t < tree.thresholds[j] : t > tree.thresholds[j]) break;
      out.add(tree.indices[j]);
    }
    node = tree.links[base + Number(!left)];
  }
}
export function translationFamily(nom, field) {
  const id = field.certificate.moved;
  if (
    id === undefined ||
    field.certificate.colors.length ||
    !field.certificate.ids.includes(id) ||
    field.basis !== nom.basis
  )
    return;
  const light = nom.g.shapes[id],
    changed = field.g.shapes[id];
  const offset = sub(changed.center, light.center),
    axis = offset.findIndex((x) => x !== 0);
  if (axis < 0 || offset.some((x, k) => k !== axis && x !== 0)) return;
  // A side length of the room sets the covered interval. Longer translations
  // can use the general material operation. All operations still need the
  // exterior certificate on the actual old and new geometry.
  const box = field.certificate.box,
    reach = Math.hypot(...sub(box.high, box.low));
  if (!(Math.abs(offset[axis]) <= reach)) return;
  // A translation can carry the lamp past a side wall without ever
  // crossing the glazed shell. Remove the pose-specific boundary bit
  // on this axis; an interior-facing carrier still qualifies on its face.
  const enclosures = (p) =>
    p.enclosures?.map((b) => ({ ...b, low: b.low & ~(1 << axis), high: b.high & ~(1 << axis) }));
  const signatures = (f) =>
    f.paths.map((p) => [
      p.owner,
      p.pane?.index,
      p.mirror?.index,
      enclosures(p),
      !!p.sealedReflection && p.sealedReflection === p.back,
    ]);
  if (JSON.stringify(signatures(nom)) !== JSON.stringify(signatures(field))) return;
  const key = id + '/' + axis;
  function create() {
    const bare = nom.paths.filter((p) => !p.mirror && !p.pane),
      through = nom.paths.filter((p) => p.pane && !p.mirror);
    if (
      !through.length ||
      !bare.length ||
      bare.some((p) => !p.enclosures?.length || p.enclosureBlockers !== p.blockers) ||
      nom.paths.some((p) => p.mirror && (!p.sealedReflection || p.sealedReflection !== p.back))
    )
      return;
    const boxes = bare.map(enclosures);
    const gates = nom.g.panes.map((g) => ({ v: g.vertices, center: g.center, n: g.n }));
    const blocks = nom.g.shapes
      .filter((s) => through.every((path) => path.blockers.includes(s)))
      .map(panel)
      .filter(Boolean);
    const source = {
      center: light.center,
      u: sub(light.vertices[1], light.vertices[0]).map((x) => x / 2),
      v: sub(light.vertices[3], light.vertices[0]).map((x) => x / 2),
      scale: Math.max(...light.vertices.flat().map(Math.abs)),
    };
    const groups = new WeakMap();
    function compile(record, id, start, count, stride, work) {
      const header = performance.now(),
        body = nom.g.shapes[id >> 1],
        n = body.n.map((v) => (id % 2 ? -v : v));
      const entries = [],
        active = [],
        baseline = new Float64Array(3 * count);
      for (let j = 0; j < count; j++) {
        const at = start + j * stride,
          p = record.surface.subarray(at, at + 3);
        let pieces = [];
        if (!boxes.every((options) => options.some((b) => enclosedPoint(b, p, n, body))))
          pieces = [[-reach, reach]];
        else {
          pieces = gates.map((g) => pencil(p, g, source, axis, reach, false, work)).filter(Boolean);
          for (const block of blocks) {
            if (!pieces.length) break;
            if (block.body.index === body.index) continue;
            const cut = pencil(p, block, source, axis, reach, true, work);
            if (!cut) continue;
            pieces = pieces.flatMap(([lo, hi]) =>
              cut[1] <= lo || cut[0] >= hi
                ? [[lo, hi]]
                : [...(lo <= cut[0] ? [[lo, cut[0]]] : []), ...(cut[1] <= hi ? [[cut[1], hi]] : [])],
            );
          }
        }
        if (!pieces.length) continue;
        if (pieces.some(([a, b]) => a <= 0 && 0 <= b)) active.push(j);
        for (const [a, b] of pieces) entries.push([a, b, j]);
        baseline.set(
          localDrive(
            nom.g,
            nom.paths,
            body,
            p,
            id % 2,
            body.profile ? record.surface.subarray(at + 3, at + 6) : undefined,
          ),
          3 * j,
        );
        work.nominalReads++;
      }
      const tree = intervalTree(entries),
        activeIds = Uint32Array.from(active);
      work.groups++;
      work.positions += count;
      work.intervals += entries.length;
      work.numericBytes +=
        baseline.byteLength +
        activeIds.byteLength +
        Object.values(tree).reduce((n, a) => n + a.byteLength, 0);
      work.setupMs += performance.now() - header;
      return { tree, active: activeIds, baseline };
    }
    return (record, id, start, count, stride, t, field, stats, scatter) => {
      let byGroup = groups.get(record);
      if (!byGroup) {
        groups.set(record, (byGroup = new Map()));
      }
      if (!byGroup.has(start)) byGroup.set(start, compile(record, id, start, count, stride, stats));
      const { tree, active, baseline } = byGroup.get(start),
        indices = new Set(active);
      collect(tree, t, indices, stats);
      const value = [0, 0, 0],
        body = field.g.shapes[id >> 1];
      for (const j of indices) {
        const at = start + j * stride,
          p = record.surface.subarray(at, at + 3);
        const v = localDrive(
          field.g,
          field.paths,
          body,
          p,
          id % 2,
          body.profile ? record.surface.subarray(at + 3, at + 6) : undefined,
        );
        for (let c = 0; c < 3; c++) {
          const delta = v[c] - baseline[3 * j + c],
            term = record.surface[at + stride - 3 + c] * delta;
          if (scatter) scatter(j, c, term, delta);
          else value[c] += term;
        }
      }
      stats.activeReads += indices.size;
      stats.skipped += count - indices.size;
      return value;
    };
  }
  return { key, t: offset[axis], create };
}
export const translationWork = () => ({
  groups: 0,
  positions: 0,
  intervals: 0,
  numericBytes: 0,
  planeTests: 0,
  nominalReads: 0,
  setupMs: 0,
  indexNodes: 0,
  intervalTests: 0,
  activeReads: 0,
  skipped: 0,
});

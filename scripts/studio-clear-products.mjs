// Whole surface products on which both legs of a fixed-lamp transfer are clear.
// An unsuccessful separator leaves that product open. It implies no occlusion.
import { buildRoom } from '../src/room.js';
import { sceneGeometry } from '../src/cpu-geometry.js';
import { compileIncidence } from '../src/optical-incidence.js';
import { supportForm, planeExtrema } from '../src/shape-support.js';
import { point, dot, plane, cross } from '../src/projective-geometry.js';
import { referenceGeometry } from './reference-geometry.mjs';
import { studioStudies, sceneHash } from './studio-response-file.mjs';
const diff = (a, b) => a.slice(0, 3).map((v, k) => v * b[3] - b[k] * a[3]);
function clear(points, blockers) {
  const pending = new Set(blockers);
  for (let j = 2; j < points.length; j++)
    for (let i = 1; i < j; i++)
      for (let k = 0; k < i; k++) {
        const p = points[k],
          n = cross(diff(points[i], p), diff(points[j], p));
        if (n.every((x) => !x)) continue;
        let l = plane(n, p);
        const signs = points.map((v) => dot(l, v)),
          pos = signs.some((x) => x > 0n),
          neg = signs.some((x) => x < 0n);
        if (pos === neg) continue;
        if (neg) l = l.map((x) => -x);
        for (const g of pending) if (planeExtrema(g.form, l)[1] <= 0) pending.delete(g);
        if (!pending.size) return true;
      }
  return false;
}
const rows = studioStudies.map(([study, edits]) => {
  const room = buildRoom(edits),
    pose = sceneGeometry(room),
    eye = point(pose.lightPosition);
  const geometry = compileIncidence(pose.shapes).map((g, i) => ({ ...g, form: supportForm(pose.shapes[i]) }));
  const patches = pose.shapes.map((s, i) => ({ id: s.id, vertices: geometry[i].vertices, albedo: s.color }));
  const products = [];
  const ref = referenceGeometry(room);
  let seed = 0x97be31;
  function random() {
    seed ^= seed << 13;
    seed ^= seed >>> 17;
    seed ^= seed << 5;
    return ((seed >>> 0) + 0.5) / 4294967296;
  }
  function draw(owner) {
    const shape = pose.shapes[owner],
      u = 2 * random() - 1,
      v = 2 * random() - 1;
    return shape.center.map((x, k) => x + u * shape.axisU[k] + v * shape.axisV[k]);
  }
  for (const a of geometry) {
    if (
      !a.sheet ||
      !dot(a.sheet.support, eye) ||
      !clear(
        [eye, ...a.vertices],
        geometry.filter((g) => g !== a),
      )
    )
      continue;
    const an = a.sheet.support,
      height = dot(an, eye),
      axis = an.slice(0, 3).findIndex((v) => v !== 0n);
    if (an.slice(0, 3).some((x, k) => x && k !== axis)) continue;
    for (const b of geometry) {
      if (!b.sheet || b === a || !b.vertices.every((p) => dot(an, p) * height > 0n)) continue;
      const bn = b.sheet.support,
        side = a.vertices.map((p) => dot(bn, p));
      if (!side.every((x) => x > 0n) && !side.every((x) => x < 0n)) continue;
      if (
        !clear(
          [...a.vertices, ...b.vertices],
          geometry.filter((g) => g !== a && g !== b),
        )
      )
        continue;
      const norm = bn.slice(0, 3),
        orient = side[0] > 0n ? 1 : -1;
      if (norm.filter((x) => x).length !== 1) continue;
      const checks = 2048,
        ia = pose.authoredToSurface.indexOf(a.owner);
      for (let i = 0; i < checks; i++) {
        const source = draw(a.owner),
          receiver = draw(b.owner);
        for (const dest of [pose.lightPosition, receiver])
          if (
            ref.trace(
              source,
              dest.map((x, k) => x - source[k]),
              ia,
              true,
            )
          )
            throw Error('Blocked certified product');
      }
      products.push({
        source: a.owner,
        receiver: b.owner,
        independentSegmentPairs: checks,
        axis,
        normal: norm.map((x) => (x > 0n ? 1 : x < 0n ? -1 : 0) * orient),
      });
    }
  }
  // Independent unrestricted directions, with physical cosine scattering at
  // both hits. Count each verified owner sequence in the full authored scene.
  if (products.length && room.lampRGB.some(Boolean)) {
    const N = 262144;
    for (const product of products) product.pathCounts = { launched: N, arrived: 0, returned: 0 };
    const cosine = (axis, sign) => {
      const u = random(),
        angle = 2 * Math.PI * random(),
        r = Math.sqrt(u),
        d = [0, 0, 0];
      d[axis] = sign * Math.sqrt(1 - u);
      d[(axis + 1) % 3] = r * Math.cos(angle);
      d[(axis + 2) % 3] = r * Math.sin(angle);
      return d;
    };
    const advance = (p, v, t) => p.map((x, k) => x + t * v[k]);
    for (let i = 0; i < N; i++) {
      const z = 2 * random() - 1,
        theta = 2 * Math.PI * random(),
        r = Math.sqrt(1 - z * z);
      const d = [r * Math.cos(theta), r * Math.sin(theta), z];
      const [source, t] = ref.trace(room.lightPosition, d, -1);
      const selected = products.filter((p) => p.source === pose.authoredToSurface[source]);
      if (!selected.length) continue;
      const pos = advance(room.lightPosition, d, t),
        axis = selected[0].axis;
      const out = cosine(axis, -Math.sign(d[axis]));
      const [hit, length] = ref.trace(pos, out, source);
      for (const p of selected) {
        if (p.receiver !== pose.authoredToSurface[hit]) continue;
        p.pathCounts.arrived++;
        const k = p.normal.findIndex((x) => x);
        if (ref.trace(advance(pos, out, length), cosine(k, p.normal[k]), hit)[0] === source)
          p.pathCounts.returned++;
      }
    }
  }
  return {
    study,
    sceneHash: sceneHash(room),
    lamp: pose.lightPosition,
    intensity: pose.lampRGB,
    patches,
    products,
  };
});
console.log(JSON.stringify(rows, (_, v) => (typeof v === 'bigint' ? v.toString() : v)));

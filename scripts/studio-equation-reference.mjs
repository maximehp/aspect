// Independent physical terms at each remaining side and at the eliminated-product probes.
import { exact, addQ, subQ, mulQ, divQ } from '../src/authored-scalar.js';
import { exactBoxGeometry } from '../src/rounded-box.js';
import { supportForm } from '../src/shape-support.js';
import { readFileSync } from 'node:fs';
import { algebraicBlocker } from './reference-algebraic-segment.mjs';
import { compileIncidence } from '../src/optical-incidence.js';
import { sceneGeometry } from '../src/cpu-geometry.js';
import { buildRoom } from '../src/room.js';
import { studioStudies, sceneHash } from './studio-response-file.mjs';
import { referenceGeometry, dot, cross, unit } from './reference-geometry.mjs';
const job = JSON.parse(readFileSync(0)),
  scene = buildRoom(studioStudies.find(([s]) => s === job.name)[1]);
if (sceneHash(scene) !== job.sceneHash) throw Error('Stale scene');
const shapes = [...scene.rectangles, ...scene.roundedBoxes],
  g = referenceGeometry(scene);
if (job.native) {
  const probes = [];
  for (const s of scene.roundedBoxes) {
    const g = exactBoxGeometry(s),
      dual = supportForm(s).dual;
    for (const signs of [
      [0, 0, -1],
      [0, 0, 1],
      [1, 1, 0],
      [-1, -1, 1],
    ]) {
      const h = signs.filter(Boolean).length,
        core = g.halfSize.map((x) => subQ(x, g.radius));
      const normal = [0, 1, 2].map((k) =>
        signs.reduce((v, z, j) => addQ(v, mulQ(exact(z), g.axes[j][k])), exact(0)),
      );
      const p = [0, 1, 2].map((k) => {
        const a = signs.reduce((v, z, j) => addQ(v, mulQ(exact(z), mulQ(dual[j][k], core[j]))), g.center[k]);
        const b = divQ(
          signs.reduce((v, z, j) => addQ(v, mulQ(exact(z), mulQ(dual[j][k], g.radius))), exact(0)),
          exact(h),
        );
        return h === 1 ? addQ(a, b) : { a, b };
      });
      probes.push({ owner: [s.id, 1], normal, p, radical: h === 1 ? null : h });
    }
  }
  console.log(
    JSON.stringify(probes, (_, v) => (v?.n !== undefined && v?.d !== undefined ? v.n + '/' + v.d : v)),
  );
} else {
  const points = job.points.map(({ owner: [name, side], p, normal }) => {
    const i = shapes.findIndex((s) => s.id === name),
      shape = shapes[i];
    const n = shape.axes ? unit(normal) : unit(cross(shape.axisU, shape.axisV)).map((v) => v * side);
    const b = scene.lightPosition.map((z, k) => z - p[k]);
    const d = Math.hypot(...b);
    const direct = dot(b, n) > 0 && !g.trace(p, b, i, true) ? dot(b, n) / d ** 3 : 0;
    const rgb = shape.color.map(
      (c, k) =>
        c * scene.lampRGB[k] * direct +
        (shape.emission ?? []).reduce(
          (u, t) => u + t.rgb[k] * t.powers.reduce((s, e, l) => s * (p[l] - shape.center[l]) ** e, 1),
          0,
        ),
    );
    return { i, n, p, rgb, rho: shape.color };
  });
  const exactGeometry = job.exactPoints ? compileIncidence(sceneGeometry(scene).shapes) : null;
  const blockers = [];
  const kernel = job.pairs.map(([a, b]) => {
    const x = points[a],
      y = points[b],
      d = y.p.map((v, k) => v - x.p[k]),
      c = dot(x.n, d),
      e = -dot(y.n, d);
    const block = exactGeometry
      ? algebraicBlocker(exactGeometry, job.exactPoints[a], job.exactPoints[b], x.i, y.i)
      : null;
    if (exactGeometry) blockers.push(block < 0 ? null : shapes[block].id);
    const clear = exactGeometry ? block < 0 : !g.trace(x.p, d, x.i, true);
    const k = x.i !== y.i && c > 0 && e > 0 && clear ? (c * e) / (Math.PI * dot(d, d) ** 2) : 0;
    return x.rho.map((v) => v * k);
  });
  console.log(JSON.stringify({ supplied: points.map((p) => p.rgb), kernel, blockers }));
}

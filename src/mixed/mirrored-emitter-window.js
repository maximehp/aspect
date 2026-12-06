// Reflect the emitter and its pane across the finite mirror. Each physical
// aperture edge is one affine inequality on that SAME emitter rectangle.
import { exact, addQ, subQ, mulQ, divQ, crossQ, dotQ } from '../authored-scalar.js';
import { interval as I, add, mul, div, sqrt } from '../elementary-interval.js';
import { negativeFraction } from './halfspace-volume.js';
const axes = [0, 1, 2],
  sub = (a, b) => a.map((q, j) => subQ(q, b[j]));
const dot = (a, b) =>
  axes.reduce((s, j) => (a[j][0] === 0 && a[j][1] === 0 ? s : add(s, mul(a[j], b[j]))), I(0));
const minus = (a, b) => add(a, [-b[1], -b[0]]);
function vertices(c) {
  return [
    [-1, -1],
    [1, -1],
    [1, 1],
    [-1, 1],
  ].map(([u, v]) =>
    axes.map((j) => addQ(c.center[j], addQ(mulQ(exact(u), c.axisU[j]), mulQ(exact(v), c.axisV[j])))),
  );
}
export function mirroredEmitterWindow(mirror, source, gate) {
  const n = crossQ(mirror.axisU, mirror.axisV),
    den = dotQ(n, n);
  function reflect(x) {
    const f = divQ(mulQ(exact(2), dotQ(sub(x, mirror.center), n)), den);
    return x.map((v, j) => subQ(v, mulQ(n[j], f)));
  }
  const light = vertices(source).map(reflect),
    U = sub(light[1], light[0]),
    V = sub(light[3], light[0]);
  const reflectedGate = vertices(gate).map(reflect);
  const apertures = [vertices(mirror), reflectedGate].map((corners) => {
    const normal = crossQ(sub(corners[1], corners[0]), sub(corners[3], corners[0]));
    const sourceSides = light.map((p) => dotQ(sub(p, corners[0]), normal).n);
    const edges = corners.map((v, i) => {
      const edge = sub(corners[(i + 1) % 4], v);
      return { a: v.map(I), rows: [sub(light[0], v), U, V].map((d) => crossQ(edge, d).map(I)) };
    });
    return { normal: normal.map(I), plane: corners[0].map(I), sourceSides, edges };
  });
  const admittedArea = (cell) => {
    let admitted = 1;
    for (const { normal, plane, sourceSides, edges } of apertures) {
      const side = dot(
        normal,
        cell.map((v, j) => minus(v, plane[j])),
      );
      const sign = side[0] > 0 ? 1 : side[1] < 0 ? -1 : 0;
      if (!sign) continue;
      if (sourceSides.every((s) => BigInt(sign) * s > 0n)) return 0;
      for (const { a, rows } of edges) {
        const p = cell.map((v, j) => minus(v, a[j]));
        const [bias, u, v] = rows.map((row) => {
          const d = dot(row, p);
          return sign > 0 ? d : [-d[1], -d[0]];
        });
        // When the entire emitter is on the outer side this preserves an
        // exact empty set even in the presence of other uncertain edges.
        const lost = negativeFraction(bias, [u, v])[0];
        if (lost === 1) return 0;
        if (lost > 0) admitted = Math.min(admitted, minus(I(1), I(lost))[1]);
      }
    }
    return admitted;
  };
  function pupil(corners) {
    const n = crossQ(sub(corners[1], corners[0]), sub(corners[3], corners[0]));
    const area = sqrt(I(dotQ(n, n)));
    return {
      area: area[1],
      origin: corners[0].map(I),
      unit: n.map((q) => (q.n ? div(I(q), area) : I(0))),
      box: axes.map((j) => [
        Math.min(...corners.map((p) => I(p[j])[0])),
        Math.max(...corners.map((p) => I(p[j])[1])),
      ]),
    };
  }
  admittedArea.virtualSource = pupil(light);
  admittedArea.virtualGate = pupil(reflectedGate);
  admittedArea.virtualBox = admittedArea.virtualSource.box;
  return admittedArea;
}

// The independent higher-order response uses explicit ray/rectangle chords
// and a separate dense elimination. Its stored amplitudes have unit lamp power.
import { referenceGeometry } from './reference-geometry.mjs';
export function referencePanels(scene, snapshot) {
  const { trace } = referenceGeometry(scene),
    power = scene.lampRGB;
  const faces = scene.rectangles.map((s) => snapshot.faces.find((f) => f.name === s.id));
  return (i, p, n, exactDirect) => {
    const f = faces[i],
      rho = scene.rectangles[i].color;
    const delta = scene.lightPosition.map((v, k) => v - p[k]);
    const product = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    const h = product(n, delta),
      direct = h > 0 && !trace(p, delta, i, true) ? h / product(delta, delta) ** 1.5 : 0;
    const total = [0, 0, 0],
      inward = product(n, f.normal) < 0;
    for (const s of faces) {
      if (s.body === f.body) continue;
      const sourceAxis = s.normal.findIndex((x) => x !== 0),
        axis = n.findIndex((x) => x !== 0);
      const hs = s.normal[sourceAxis] * (p[sourceAxis] - s.sites[0][sourceAxis]);
      if (hs <= 0) continue;
      for (const v of s.sites) {
        const ht = n[axis] * (v[axis] - p[axis]);
        if (ht <= 0) continue;
        const x = v[0] - p[0],
          y = v[1] - p[1],
          z = v[2] - p[2];
        if (inward && trace(p, [x, y, z], i, true)) continue;
        const r2 = x * x + y * y + z * z,
          w = (ht * hs) / (Math.PI * r2 * r2);
        for (let k = 0; k < 3; k++) total[k] += w * v[3 + k];
      }
    }
    return total.map((v, k) => (exactDirect?.[k] ?? rho[k] * power[k] * direct) + rho[k] * power[k] * v);
  };
}

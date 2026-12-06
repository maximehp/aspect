// Independent verification of open-ray hits on exact authored sheets, with separated curved objects.
import { compileIncidence, sheetForms } from '../../../src/optical-incidence.js';
import { dot as product, point, primitive } from '../../../src/projective-geometry.js';
import { roundedNumber } from '../../../src/authored-scalar.js';
import { roundedBoxExtent } from '../../../src/rounded-box.js';
import { referenceGeometry, advance } from '../../../scripts/reference-geometry.mjs';
const word = new DataView(new ArrayBuffer(8));
export function adjacent(x, s) {
  if (!x) return s * Number.MIN_VALUE;
  word.setFloat64(0, x);
  word.setBigUint64(0, word.getBigUint64(0) + (Math.sign(x) === s ? 1n : -1n));
  return word.getFloat64(0);
}
// Bind each sheet height once. At t>0 check all four exact sides at the crossing,
// order the valid positive quotients by cross multiplication, and round only the winning point.
export function prepareStrictHits(room) {
  const reference = referenceGeometry(room),
    solid = referenceGeometry({ ...room, rectangles: [] });
  const forms = room.rectangles.map(sheetForms);
  const solids = compileIncidence(room.roundedBoxes).map((s) => s.solid),
    extents = room.roundedBoxes.map(roundedBoxExtent);
  // Prove exclusion from the full original fillet even when its outer axis-aligned box contains the eye.
  const abs = (n) => (n < 0n ? -n : n);
  function outside(s, E) {
    const scale = 1000000n,
      w = E[3] * scale;
    const residual = s.rows.map((row, k) => {
      const amount =
        scale * abs(product(row, E)) -
        s.core[k] * w -
        E[3] * row.slice(0, 3).reduce((a, x) => a + abs(x), 0n);
      return amount > 0n ? amount : 0n;
    });
    return product(residual, residual) > (s.radius * w) ** 2n;
  }
  return function strictHits(eye, skip, E = point(eye), planarOwner = false, exactHit = false) {
    const sheets = forms.flatMap(({ support, sides }, id) => {
      const h = product(support, E);
      if (id === skip || !h) return [];
      const sign = h > 0n ? 1n : -1n;
      return [
        {
          id,
          H: h * sign,
          dir: support.slice(0, 3).map((x) => -x * sign),
          sides: sides.map((a) => ({ s: product(a, E), a: a.slice(0, 3) })),
        },
      ];
    });
    for (const [j, b] of room.roundedBoxes.entries()) {
      if (skip === forms.length + j) continue;
      const e = extents[j];
      if (!b.center.some((v, k) => Math.abs(v - eye[k]) > e[k] + 1e-6) && !outside(solids[j], E))
        throw Error('Rounded reference cutoff may affect a contact ray');
    }
    return (dir) => {
      const D = point(dir),
        d = D.slice(0, 3);
      let top = null,
        den = 1n;
      for (const f of sheets) {
        const u = product(f.dir, d);
        if (u <= 0n || (top && f.H * den >= top.H * u)) continue;
        if (f.sides.some(({ s, a }) => s * u + f.H * product(a, d) < 0n)) continue;
        top = f;
        den = u;
      }
      const t = top ? roundedNumber({ n: top.H * D[3], d: den * E[3] }) : Infinity;
      const [j, v, b] = solid.trace(eye, dir, skip >= forms.length ? skip - forms.length : -1);
      if (j >= 0 && v < t) {
        const hit = [forms.length + j, advance(eye, dir, v), b.normal, v];
        if (planarOwner) hit.push(top?.id ?? -1);
        return hit;
      }
      if (!top) return [-1];
      const q = d.map((x, k) => roundedNumber({ n: E[k] * den + top.H * x, d: E[3] * den }));
      const hit = [top.id, q, reference.faces[top.id].normal, t];
      if (planarOwner) hit.push(top.id);
      if (exactHit) hit.push(primitive([...d.map((x, k) => E[k] * den + top.H * x), E[3] * den]));
      return hit;
    };
  };
}

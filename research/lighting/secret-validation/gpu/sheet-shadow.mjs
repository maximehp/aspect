// Compile Secret's open-segment sheet predicate for a fixed lamp. Each accepted
// receiver satisfies a conjunction of signed affine forms. Keep integer planes
// behind the fast float filter, including exact boundary ownership.
import { sheetForms, boundSheet } from '../../../../src/optical-incidence.js';
import { point, primitive } from '../../../../src/projective-geometry.js';
import { roundedNumber, exact } from '../../../../src/authored-scalar.js';
import { coordinateKey } from './coordinate-key.mjs';

export function encodeAffineSign(plane, mode, row) {
  const abs = plane.map((v) => (v < 0n ? -v : v));
  const n = Math.max(...abs.map((v) => v.toString(2).length));
  const scale = 1n << BigInt(n);
  const nz = [0, 1, 2].filter((k) => plane[k] !== 0n);
  const index = row(...plane.map((v) => roundedNumber({ n: v, d: scale })));
  if (nz.length === 1) {
    const k = nz[0],
      x = roundedNumber({ n: -plane[3], d: plane[k] }),
      { n, d } = exact(x);
    const z = plane[k] * n + plane[3] * d;
    row(mode, k + 1, plane[k] > 0n ? 1 : -1, z === 0n ? 0 : z < 0n ? -1 : 1);
    row(...coordinateKey(x));
  } else {
    const bytes = Math.ceil(n / 8);
    row(mode, 0, bytes);
    for (let j = 0; j < bytes; j++) {
      row(...abs.map((v, k) => Number((v >> BigInt(8 * j)) & 255n) * (plane[k] < 0n ? -1 : 1)));
    }
  }
  return index;
}

export function sheetShadow(shape, lamp, row) {
  const sheet = sheetForms(shape),
    bound = boundSheet(sheet, point(lamp));
  let tests;
  // mode 0 requires equality, 1 is strict positive, 2 is nonnegative.
  if (!bound.onPlane) tests = [[bound.behind, 1], ...bound.sides.map((s) => [s, 2])];
  else {
    tests = [[sheet.support, 0]];
    for (const [i, a] of bound.sides.entries()) {
      if (a > 0n) continue;
      tests.push([sheet.sides[i], a === 0n ? 2 : 1]);
      if (a < 0n)
        for (const [j, c] of bound.sides.entries()) {
          if (c > 0n) tests.push([primitive(sheet.sides[i].map((v, k) => c * v - a * sheet.sides[j][k])), 2]);
        }
    }
  }
  const heads = tests.map(([plane, mode]) => encodeAffineSign(plane, mode, row));
  const start = row(heads.length);
  for (let i = 0; i < heads.length; i += 4) row(...heads.slice(i, i + 4));
  return start;
}

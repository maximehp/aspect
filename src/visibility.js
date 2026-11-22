import { sheetForms, boundSheet } from './optical-incidence.js';
import { point, abs } from './projective-geometry.js';
import { approximate } from './authored-scalar.js';
// Floating support coordinates for offline aperture comparisons.
export function shadowVolume(rect, lamp) {
  const b = boundSheet(sheetForms(rect), point(lamp));
  if (b.onPlane) return null;
  return [b.behind, ...b.sides].map((row, k) => {
    const a = row.slice(0, 3);
    const d = a.reduce((m, x) => (abs(x) > m ? abs(x) : m), 0n);
    const normal = a.map((n) => approximate({ n, d }));
    const len = Math.hypot(...normal);
    return { normal: normal.map((x) => x / len), origin: k ? lamp : rect.center };
  });
}

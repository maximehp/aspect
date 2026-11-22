import { planeExtrema } from '../../src/shape-support.js';
export const sheetCones = (from, source, skip) =>
  from.groups.flatMap((g) => {
    if (!g.sheet || g.owner === skip) return [];
    const b = g.bound;
    if (b.onPlane) {
      const [lo, hi] = planeExtrema(source.support, g.sheet.support);
      return lo > 0 || hi < 0 ? [] : [{ plane: g.sheet.support, edges: g.sheet.sides, atEye: b.sides }];
    }
    if (
      planeExtrema(source.support, b.behind)[1] <= 0 ||
      b.sides.some((r) => planeExtrema(source.support, r)[1] < 0)
    )
      return [];
    return [{ behind: b.behind, edges: b.sides }];
  });

// A principal-axis chart can be authored by its absolute edge coordinates.
// These endpoints survive structured clones. Editing the numeric chart
// invalidates the saved chart just as editing a rounded-box dimension does.
import { exact, addQ, subQ, mulQ } from './authored-scalar.js';
const half = exact(0.5);
// Ray intersections generally have non-dyadic chart coordinates. Preserve
// their exact quotient until each physical operation forms its enclosure.
export function sheetScalar(x) {
  return Number.isFinite(x) || (typeof x?.n === 'bigint' && typeof x.d === 'bigint' && x.d > 0n);
}
export function sheetCoordinate(x) {
  if (Number.isFinite(x)) return Math.abs(x) <= 1;
  return sheetScalar(x) && x.n >= -x.d && x.n <= x.d;
}
export function authoredEdges(center, axisU, axisV) {
  const axes = [axisU, axisV];
  const dims = axes.map((axis) => axis.findIndex((v) => v !== 0));
  if (dims.some((d, i) => d < 0 || axes[i].some((v, k) => k !== d && v !== 0)) || dims[0] === dims[1])
    return null;
  return axes.map((axis, i) => {
    const d = dims[i];
    return [center[d] - axis[d], center[d] + axis[d]];
  });
}
export function sheetChart(s) {
  const center = s.center.map(exact),
    axisU = s.axisU.map(exact),
    axisV = s.axisV.map(exact);
  const edges = currentEdges(s);
  if (edges)
    for (const [i, axis] of [axisU, axisV].entries()) {
      const k = axis.findIndex((x) => x.n);
      const [a, b] = edges[i].map(exact);
      center[k] = mulQ(addQ(a, b), half);
      axis[k] = mulQ(subQ(b, a), half);
    }
  return { center, axisU, axisV };
}

// Remember the transform at which absolute coordinates were authored. An edit
// to the centre or axes immediately makes its ordinary chart authoritative.
export function withSheetEdges(shape, edges = authoredEdges(shape.center, shape.axisU, shape.axisV)) {
  if (!edges) return shape;
  return {
    ...shape,
    edgeCoordinates: edges,
    edgeTransform: [...shape.center, ...shape.axisU, ...shape.axisV],
  };
}
export function currentEdges(shape) {
  if (!shape.edgeCoordinates) return null;
  const frame = [...shape.center, ...shape.axisU, ...shape.axisV];
  return frame.every((x, k) => x === shape.edgeTransform?.[k]) ? shape.edgeCoordinates : null;
}

export function rectVertices({ center, axisU, axisV }) {
  return [[-1, -1], [1, -1], [1, 1], [-1, 1]].map(([u, v]) =>
    [0, 1, 2].map(k => center[k] + axisU[k] * u + axisV[k] * v));
}

// Export native contour coefficients to the independent endpoint-primitive
// verifier. Omitted projections are recorded; no missing arc gets zero mass.
import { buildRoom } from '../src/room.js';
import { projectedFillet, intersectionBoundary } from '../src/conic-aperture.js';
import { square } from '../research/lighting/aperture-partition.js';
import { studioStudies } from './studio-response-file.mjs';
const records = [];
for (const [name, edits] of studioStudies) {
  const room = buildRoom(edits),
    targets = [];
  for (const face of room.rectangles) {
    const masks = room.roundedBoxes.map((box) => projectedFillet(face, box, room.lightPosition));
    const arcs = intersectionBoundary(square, masks.filter(Boolean));
    targets.push({
      id: face.id,
      center: face.center,
      U: face.axisU,
      V: face.axisV,
      unavailable: masks.filter((x) => !x).length,
      arcs: arcs?.map(({ x, y, w }) => [x, y, w]) ?? null,
    });
  }
  records.push({ name, targets });
}
console.log(JSON.stringify(records));

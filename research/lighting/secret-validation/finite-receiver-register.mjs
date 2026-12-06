// Register the geometric dependency separately from the bound scene (which also hashes emitters and coatings).
import { createHash } from 'node:crypto';
export function geometrySignature(room) {
  const geometry = (s) =>
    Object.fromEntries(
      Object.entries(s)
        .filter(([k]) => !['color', 'emission'].includes(k))
        .sort(([a], [b]) => a.localeCompare(b)),
    );
  return createHash('sha256')
    .update(JSON.stringify([room.rectangles.map(geometry), room.roundedBoxes.map(geometry)]))
    .digest('hex');
}

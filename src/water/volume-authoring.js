import { fromRectangles } from './geometry.js';

function rectangleMesh(source) {
  if (source.parts !== undefined || source.regions !== undefined ||
      source.vertices !== undefined || source.faces !== undefined || source.roundedBoxes?.length)
    throw RangeError('Supply either one rectangle shell or another occupied geometry representation.');
  const { rectangles } = source;
  const vector = v => Array.isArray(v) && v.length === 3 && v.every(Number.isFinite);
  if (!Array.isArray(rectangles) || !rectangles.length || rectangles.some(
    r => !r || !vector(r.center) || !vector(r.axisU) || !vector(r.axisV)))
    throw RangeError('Each shell rectangle needs a finite center and two finite half-axes.');
  return fromRectangles(rectangles);
}

function normalizeParts(record) {
  if (record.rectangles !== undefined) {
    record.parts = [rectangleMesh(record)];
    delete record.rectangles;
    return;
  }
  for (const [index, part] of (record.parts ?? []).entries()) {
    if (part.rectangles !== undefined) record.parts[index] = rectangleMesh(part);
  }
}

// Work on the solver's private copy. Store only indexed local geometry so later
// motion, queries and snapshot restores all see the same occupied support.
export function normalizeVolumeGeometry(setup) {
  for (const water of setup.water ?? []) {
    normalizeParts(water);
    for (const region of water.regions ?? []) normalizeParts(region);
  }
  for (const solid of setup.solids ?? []) normalizeParts(solid);
}

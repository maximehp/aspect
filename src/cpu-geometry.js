import { joinSheets } from './join-sheets.js';
export const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
export const sub = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
export const cross = (a, b) => [
  a[1] * b[2] - a[2] * b[1],
  a[2] * b[0] - a[0] * b[2],
  a[0] * b[1] - a[1] * b[0],
];
export const unit = (a) => {
  const l = Math.sqrt(dot(a, a));
  return a.map((x) => x / l);
};
// Capture one pose at submission. Visibility, source integration and display
// all read the same ordered shape equations, including mutable author edits.
export function sceneGeometry(scene) {
  const { rectangles, roundedBoxes, lightPosition, lampRGB } = structuredClone({
    rectangles: scene.rectangles,
    roundedBoxes: scene.roundedBoxes,
    lightPosition: scene.lightPosition,
    lampRGB: scene.lampRGB,
  });
  const joined = joinSheets(rectangles),
    shapes = [...joined.map((x) => x.shape), ...roundedBoxes];
  const authoredToSurface = new Uint32Array(rectangles.length + roundedBoxes.length);
  joined.forEach((e, i) => {
    for (const id of e.ids) authoredToSurface[id] = i;
  });
  roundedBoxes.forEach((s, i) => (authoredToSurface[i + rectangles.length] = i + joined.length));
  return {
    shapes,
    lightPosition,
    lampRGB,
    authoredToSurface,
  };
}

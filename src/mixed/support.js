export function usesDirectionalTransport(room) {
  return (
    room.transport === 'mixed' ||
    Boolean(room.solids?.length || room.media?.length) ||
    room.rectangles.some((shape) => shape.material?.kind) ||
    room.roundedBoxes.some((shape) => shape.material?.kind)
  );
}

export function supportsRectangleField(scene) {
  return !usesDirectionalTransport(scene) && !scene.roundedBoxes.length &&
    scene.maxRadianceError === undefined && scene.lampRGB.every(x=>x===0) &&
    scene.rectangles.some(s=>s.emission?.length) &&
    scene.rectangles.filter(s=>s.color.some(v=>v>0)).length <= 1;
}


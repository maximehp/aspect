// Identify changes to uniform source powers and at most one terminal sheet position.
export function exteriorChange(previous, next, equal = (a, b) => JSON.stringify(a) === JSON.stringify(b)) {
  if (
    !previous ||
    !next ||
    !equal({ ...previous, rectangles: null }, { ...next, rectangles: null }) ||
    previous.rectangles.length !== next.rectangles.length
  )
    return;
  let moved;
  const colors = [];
  for (const [i, a] of previous.rectangles.entries()) {
    const b = next.rectangles[i];
    if (equal(a, b)) continue;
    const rgb = b.emission?.[0]?.rgb;
    if (
      a.emission?.length !== 1 ||
      b.emission?.length !== 1 ||
      rgb?.length !== 3 ||
      !rgb.every((x) => x >= 0 && Number.isFinite(x)) ||
      b.center?.length !== 3 ||
      !b.center.every(Number.isFinite) ||
      !equal({ ...a, center: b.center, emission: [{ ...a.emission[0], rgb }] }, b)
    )
      return;
    if (!equal(a.center, b.center)) {
      if (
        moved !== undefined ||
        (a.material?.kind ?? 'diffuse') !== 'diffuse' ||
        !(a.material?.color ?? a.color)?.every((x) => x === 0)
      )
        return;
      moved = i;
    }
    if (!equal(a.emission[0].rgb, rgb)) colors.push(i);
  }
  if (moved !== undefined || colors.length) return { moved, colors };
}

// Several physical relationships can share the same detached extent.
// Recheck every endpoint because an authored object may be edited in place.
const snapshots = new WeakMap();
export const sameRange = (a, b) => a[0] === b[0] && a[1] === b[1];
export const sameBox = (a, b) => a.every((r, j) => sameRange(r, b[j]));
export function snapshot(box) {
  const prior = snapshots.get(box);
  if (prior && sameBox(prior, box)) return prior;
  const copy = Object.freeze(box.map((r) => Object.freeze(r.slice())));
  snapshots.set(box, copy);
  return copy;
}

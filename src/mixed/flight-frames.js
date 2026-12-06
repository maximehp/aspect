// Keep a detached chart alongside world extents. Many older operations
// hash arrays by coordinates only. Never change their visibility inputs
// by attaching a mutable local property to a shared world snapshot.
const frames = new WeakMap();
const freeze = (a) => (Array.isArray(a) ? Object.freeze(a.map(freeze)) : a);
const same = (a, b) =>
  a === b ||
  (Array.isArray(a) && Array.isArray(b) && a.length === b.length && a.every((v, i) => same(v, b[i])));
export function retainFrames(blocks, originals) {
  if (!originals.some((o) => o.local)) return;
  frames.set(
    blocks,
    Object.freeze(
      originals.map((o, i) => {
        if (!o.local) return blocks[i];
        const { origin, rows, limits } = o.local;
        const box = blocks[i].slice();
        box.local = Object.freeze({ origin: freeze(origin), rows: freeze(rows), limits: freeze(limits) });
        return Object.freeze(box);
      }),
    ),
  );
}
export const flightFrames = (blocks) => frames.get(blocks) ?? blocks;
export function sameFrames(blocks, originals) {
  const saved = flightFrames(blocks);
  return (
    originals.length === saved.length &&
    originals.every((o, i) => {
      const a = o.local,
        b = saved[i].local;
      return (
        a === b || !!(a && b && same(a.origin, b.origin) && same(a.rows, b.rows) && same(a.limits, b.limits))
      );
    })
  );
}

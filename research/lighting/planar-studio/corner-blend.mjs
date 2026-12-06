// The extra corner value and the established sheet polynomial are positive.
// Their weights sum to one and meet the parent continuously at both cuts.
export function bindCornerBlends(charts) {
  const patches = new Map();
  for (const patch of charts) {
    if (patch.cornerParent === undefined) continue;
    const parent = charts[patch.cornerParent],
      b = parent.bounds;
    const width = [0, 1].map(
      (k) => (2 * (patch.bounds[2 * k + 1] - patch.bounds[2 * k])) / (b[2 * k + 1] - b[2 * k]),
    );
    const sign = [0, 1].map((k) => (patch.bounds[2 * k] === b[2 * k] ? -1 : 1));
    if (!patches.has(parent)) patches.set(parent, []);
    patches.get(parent).push({ off: patch.off, width, sign });
  }
  if (!patches.size) return null;
  return (c, u, v) => {
    const near = patches.get(c);
    if (!near) return null;
    for (const { off, width, sign } of near) {
      const s = (1 - sign[0] * u) / width[0],
        t = (1 - sign[1] * v) / width[1];
      if (s < 1 && t < 1) return [off, (1 - s * s) * (1 - t * t)];
    }
    return null;
  };
}

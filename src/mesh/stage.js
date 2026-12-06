// Keep source coordinates in the interchange object. Apply a single similarity
// transform to the whole hierarchy for the framing and walking scale of the exhibit.
export const exhibitCamera = { position: [2.02, 1.86, 3.95], yaw: Math.atan2(-2.02, 3.95), pitch: -0.105 };
export const exhibitBounds = { minX: -9, maxX: 9, minZ: -9, maxZ: 9 };
export function meshBounds(triangles) {
  if (!triangles.length) throw Error('The selected scene is empty.');
  const lo = [Infinity, Infinity, Infinity],
    hi = [-Infinity, -Infinity, -Infinity];
  for (const t of triangles)
    for (const p of [t.a, t.b, t.c])
      for (let k = 0; k < 3; k++) {
        if (!Number.isFinite(p[k])) throw Error('A mesh has a non-finite position.');
        lo[k] = Math.min(lo[k], p[k]);
        hi[k] = Math.max(hi[k], p[k]);
      }
  return { lo, hi };
}
export function stageMesh(asset) {
  const sourceBounds = meshBounds(asset.triangles);
  const hasSurface = asset.triangles.some(({ a, b, c }) => {
    const u = b.map((x, i) => x - a[i]),
      v = c.map((x, i) => x - a[i]);
    return u[0] * v[1] !== u[1] * v[0] || u[1] * v[2] !== u[2] * v[1] || u[2] * v[0] !== u[0] * v[2];
  });
  if (!hasSurface) throw Error('The selected model has no nondegenerate triangle surfaces.');
  const { lo, hi } = asset.restBounds ?? sourceBounds;
  const span = hi.map((v, k) => v - lo[k]),
    extent = Math.max(...span);
  if (!(extent > 0)) throw Error('The mesh has no spatial extent.');
  const scale = 3.05 / extent,
    origin = [(lo[0] + hi[0]) / 2, lo[1], (lo[2] + hi[2]) / 2];
  const fit = (p) => p.map((x, k) => (x - origin[k]) * scale + (k === 1 ? 0.18 : 0));
  const triangles = asset.triangles.map((t) => ({ ...t, a: fit(t.a), b: fit(t.b), c: fit(t.c) }));
  const materials = asset.materials.slice(),
    stone = materials.push({ rgb: [0.17, 0.23, 0.24] }) - 1,
    edge = materials.push({ rgb: [0.065, 0.105, 0.12] }) - 1;
  const floor = materials.push({ rgb: [0.26, 0.32, 0.33] }) - 1;
  const tri = (a, b, c, mat) => triangles.push({ a, b, c, mat });
  const radius = Math.max(1.17, Math.hypot(span[0], span[2]) * scale * 0.54);
  let previous;
  for (let i = 0; i <= 64; i++) {
    const angle = (i * 2 * Math.PI) / 64,
      at = (r, y) => [r * Math.cos(angle), y, r * Math.sin(angle)];
    const ring = [at(radius, 0), at(radius, 0.12), at(radius - 0.04, 0.18)];
    if (previous) {
      tri([0, 0.18, 0], ring[2], previous[2], stone);
      for (let j = 0; j < 2; j++) {
        const mat = j ? stone : edge;
        tri(previous[j], previous[j + 1], ring[j + 1], mat);
        tri(previous[j], ring[j + 1], ring[j], mat);
      }
    }
    previous = ring;
  }
  const grid = [-30, -6, -3, -1.5, 0, 1.5, 3, 6, 30];
  for (let i = 1; i < grid.length; i++)
    for (let j = 1; j < grid.length; j++) {
      const x = grid[i - 1],
        z = grid[j - 1],
        X = grid[i],
        Z = grid[j];
      const a = [x, -0.001, z],
        b = [x, -0.001, Z],
        c = [X, -0.001, Z],
        d = [X, -0.001, z];
      tri(a, b, c, floor);
      tri(a, c, d, floor);
    }
  return { ...asset, triangles, materials, sourceBounds, scale };
}

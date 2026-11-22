// A compact velocity field with independent memory below the surface.
// Curl of F(r) * (push × r + spin) carries a forward core, return flow and
// optional rotation. F has finite spatial support and vanishes on the walls.
// Coefficients share body-local sites when successive strokes overlap.
import { cross, dot, plus, scale, signedDistance, sub } from './geometry.js';

const zero = () => [0, 0, 0];
const key = (i, j, k) => i + ',' + j + ',' + k;
const local = (shape, p) => shape.axes.map(axis => dot(p, axis));
const world = (shape, p) => [0, 1, 2].map(i => p.reduce((s, x, j) => s + shape.axes[j][i] * x, 0));

export function addWake(body, time, point, radius, impulse, angularImpulse = zero()) {
  if (!body.amount || (!impulse.some(Boolean) && !angularImpulse.some(Boolean))) return;
  const spacing = 2 ** Math.floor(Math.log2(Math.max(body.shape.tolerance * 16, radius)));
  if (!(spacing > 0 && Number.isFinite(spacing))) return;
  let band = body.wakes.get(spacing);
  if (!band) { band = new Map(); body.wakes.set(spacing, band); }
  const p = local(body.shape, sub(point, body.shape.center)), ijk = p.map(x => Math.floor(x / spacing));
  const f = p.map((x, i) => x / spacing - ijk[i]);
  const support = 2 * spacing, mass = body.density * 4 / 3 * Math.PI * support ** 3;
  const J = local(body.shape, impulse), L = local(body.shape, angularImpulse);
  const decay = .18 + 1e-5 / (support * support);
  for (let bits = 0; bits < 8; bits++) {
    const index = ijk.map((x, i) => x + ((bits >> i) & 1));
    const weight = f.reduce((w, x, i) => w * ((bits >> i) & 1 ? x : 1 - x), 1);
    if (!weight) continue;
    const name = key(...index), center = scale(index, spacing);
    const old = band.get(name), retained = old ? Math.exp(-decay * (time - old.time)) : 0;
    const moment = plus(L, cross(sub(p, center), J));
    band.set(name, { center, decay, time,
      push: plus(old ? scale(old.push, retained) : zero(), J, weight / mass),
      spin: plus(old ? scale(old.spin, retained) : zero(), moment, weight / mass) });
  }
}

export function wakeAt(body, time, point) {
  let velocity = zero();
  if (!body.wakes.size) return velocity;
  const shape = body.shape, p = local(shape, sub(point, shape.center));
  for (const [spacing, band] of body.wakes) {
    const radius = 2 * spacing, inv = 1 / (radius * radius);
    // Multiplication by the wall envelope precedes taking the curl. The
    // product rule preserves a divergence-free field next to the boundary.
    let wall = 1, wallGradient = zero();
    for (const face of shape.hull) {
      const t = Math.max(0, -signedDistance(face, point) / radius);
      if (t >= 1) continue;
      const smooth = t * t * (3 - 2 * t), derivative = -6 * t * (1 - t) / radius;
      wallGradient = plus(scale(wallGradient, smooth), local(shape, face.normal), wall * derivative);
      wall *= smooth;
    }
    if (!wall && !wallGradient.some(Boolean)) continue;
    const low = p.map(x => Math.ceil(x / spacing - 2)), high = p.map(x => Math.floor(x / spacing + 2));
    for (let i = low[0]; i <= high[0]; i++) for (let j = low[1]; j <= high[1]; j++)
      for (let k = low[2]; k <= high[2]; k++) {
        const site = band.get(key(i, j, k));
        if (!site) continue;
        const r = sub(p, site.center), t = 1 - dot(r, r) * inv;
        if (t <= 0) continue;
        const f = t ** 3, gradient = plus(scale(wallGradient, f), r, -6 * inv * t * t * wall);
        const potential = plus(cross(site.push, r), site.spin);
        const curl = plus(cross(gradient, potential), site.push, 2 * f * wall);
        velocity = plus(velocity, curl, Math.exp(-site.decay * (time - site.time)));
      }
  }
  return world(shape, velocity);
}

// Rigid hosts specify dry principal moments about the authored origin. The
// carried water contributes its own centroid and tensor from the same fill.
import { cross, dot, insideFace, length, plus, scale, signedDistance, sub } from './geometry.js';

const zero = () => [0, 0, 0];
const multiply = (matrix, v) => matrix.map(row => dot(row, v));

export function massProperties(b) {
  const waterMass = b.amount * b.density, mass = b.mass + waterMass;
  const center = b.waterCenter ?? b.shape.center;
  const offset = scale(sub(center, b.shape.center), waterMass / mass);
  const tensor = [0, 1, 2].map(j => [0, 1, 2].map(k =>
    b.shape.axes.reduce((s, axis, i) => s + b.inertia[i] * axis[j] * axis[k], 0)));
  if (b.waterSecond && waterMass) {
    // Subtract the covariance of the liquid centroid from its raw moment
    // about the hull middle. Then translate dry and liquid to their shared COM.
    const d = sub(center, b.shape.middle), e = sub(center, b.shape.center);
    const shiftMass = waterMass * b.mass / mass;
    const S = b.waterSecond.map((v, i) => {
      const j = Math.floor(i / 3), k = i % 3;
      return b.density * v - waterMass * d[j] * d[k] + shiftMass * e[j] * e[k];
    });
    const trace = S[0] + S[4] + S[8];
    for (let j = 0; j < 3; j++) for (let k = 0; k < 3; k++)
      tensor[j][k] += (j === k ? trace : 0) - S[3*j+k];
  }
  const cofactors = [cross(tensor[1], tensor[2]), cross(tensor[2], tensor[0]), cross(tensor[0], tensor[1])];
  const determinant = dot(tensor[0], cofactors[0]);
  if (!(determinant > 0)) throw RangeError('Loaded rigid inertia is singular.');
  return { mass, offset, tensor, inverse: cofactors.map(row => scale(row, 1 / determinant)) };
}

export function kick(b, impulse, angularImpulse, dt = 0) {
  const p = massProperties(b), spin = b.angularVelocity;
  const torque = sub(angularImpulse, cross(p.offset, impulse));
  if (dt) {
    const gyro = cross(spin, multiply(p.tensor, spin));
    for (let i = 0; i < 3; i++) torque[i] -= dt * gyro[i];
  }
  const dw = multiply(p.inverse, torque);
  b.angularVelocity = plus(spin, dw);
  b.velocity = sub(plus(b.velocity, impulse, 1 / p.mass), cross(dw, p.offset));
}

function rotate(axes, angularVelocity, dt) {
  const speed = length(angularVelocity);
  if (!speed) return axes;
  const axis = scale(angularVelocity, 1 / speed), s = Math.sin(speed * dt), c = Math.cos(speed * dt);
  return axes.map(v => plus(plus(scale(v, c), cross(axis, v), s), axis, (1 - c) * dot(axis, v)));
}

export function moveRigid(b, dt, update) {
  if (!b.velocity.some(Boolean) && !b.angularVelocity.some(Boolean)) return;
  const axes = rotate(b.shape.axes, b.angularVelocity, dt);
  let center = plus(b.shape.center, b.velocity, dt);
  if (b.free && b.amount && b.angularVelocity.some(Boolean)) {
    const { offset } = massProperties(b), local = b.shape.axes.map(axis => dot(axis, offset));
    const newOffset = [0, 1, 2].map(j => axes.reduce((s, axis, i) => s + axis[j] * local[i], 0));
    center = sub(plus(plus(center, offset), cross(b.angularVelocity, offset), dt), newOffset);
  }
  update(b, center, axes);
}

function mobility(b, normal, point) {
  if (!b.free) return 0;
  const p = massProperties(b), arm = sub(sub(point, b.shape.center), p.offset);
  const r = cross(arm, normal);
  return 1 / p.mass + dot(r, multiply(p.inverse, r));
}

// Swept vertices against finite authored faces provide vessel floors, walls
// and rigid stops for released bodies. Water loads remain separately readable.
export function solidContacts(bodies, before, update) {
  for (const a of bodies) {
    if (!a.free) continue;
    const old = before.get(a);
    for (const b of bodies) {
      if (b === a) continue;
      const oldB = before.get(b), eps = Math.max(a.shape.tolerance, b.shape.tolerance);
      if (a.shape.min.some((v, k) => Math.min(v, old.min[k]) > Math.max(b.shape.max[k], oldB.max[k]) + eps ||
          Math.max(a.shape.max[k], old.max[k]) < Math.min(b.shape.min[k], oldB.min[k]) - eps)) continue;
      for (let i = 0; i < b.shape.walls.length; i++) {
        const face = b.shape.walls[i], prior = oldB.walls[i];
        const side = (b.shape.sheet || b.shape.pocket) && signedDistance(prior, old.middle) < 0 ? -1 : 1;
        const normal = scale(face.normal, side);
        let depth = 0, point = zero(), count = 0;
        a.shape.vertices.forEach((p, j) => {
          const da = side * signedDistance(prior, old.vertices[j]), db = side * signedDistance(face, p);
          if (da < -eps || db >= 0) return;
          const projected = plus(p, normal, -db);
          if (!insideFace(face, projected, eps)) return;
          if (-db > depth + eps) { point = zero(); count = 0; depth = -db; }
          if (-db >= depth - eps) { point = plus(point, projected); count++; }
        });
        if (!count) continue;
        point = scale(point, 1 / count);
        const speed = dot(sub(a.velocityAt(point), b.velocityAt(point)), normal);
        if (speed < 0) {
          const impulse = scale(normal, -speed / (mobility(a, normal, point) + mobility(b, normal, point)));
          kick(a, impulse, cross(sub(point, a.shape.center), impulse));
          if (b.free) {
            const reaction = scale(impulse, -1);
            kick(b, reaction, cross(sub(point, b.shape.center), reaction));
          }
        }
        const share = b.free ? (b.mass + b.amount * b.density) /
          (a.mass + a.amount * a.density + b.mass + b.amount * b.density) : 1;
        update(a, plus(a.shape.center, normal, depth * share), a.shape.axes);
        if (b.free) update(b, plus(b.shape.center, normal, -depth * (1 - share)), b.shape.axes);
      }
    }
  }
}

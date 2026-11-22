// A rectangular free surface can store its wall-reflecting motions directly.
// Each coefficient has both displacement and velocity at its last forcing
// time. Reading a point at a later time never changes this history.
import { dot, length, normalise, plus, riseAt, sub } from './geometry.js';

import { oscillator, sinc, surfaceField, verticalRatio } from './surface.js';
import { addWake, wakeAt } from './wake.js';

export function waveFrame(shape) {
  const rim = shape.mesh.rim.map(i => shape.vertices[i]), eps = shape.tolerance * 8;
  if (rim.length !== 4 || rim.some(p => Math.abs(p[1] - rim[0][1]) > eps)) return null;
  const a = sub(rim[1], rim[0]), b = sub(rim[3], rim[0]), width = length(a), depth = length(b);
  if (Math.abs(dot(a, b)) > eps * Math.max(width, depth) ||
      length(sub(plus(rim[1], b), rim[2])) > eps) return null;
  // Check both levels and the vertical generators. A tapered tub with a
  // rectangular rim has different boundary conditions.
  if (shape.vertices.length !== 8 || !rim.every(p => shape.vertices.some(q =>
    Math.abs(q[0] - p[0]) <= eps && Math.abs(q[2] - p[2]) <= eps && Math.abs(q[1] - shape.min[1]) <= eps))) return null;
  return { origin: rim[0], u: normalise(a), v: normalise(b), width, depth, bottom: shape.min[1] };
}

export function driveMode(body, time, m, n, height, speed, gravity) {
  const f = body.frame, h = body.level - body.shape.min[1];
  if (!f || h <= 0 || (height === 0 && speed === 0)) return;
  const kx = m * Math.PI / f.width, kz = n * Math.PI / f.depth, k = Math.hypot(kx, kz);
  const key = m + ',' + n, old = body.waves.get(key);
  const [q, qdot] = old ? oscillator(old, time) : [0, 0];
  const frequency = Math.sqrt((gravity + .000072 * k * k) * k * Math.tanh(k * h));
  body.field = null;
  body.waves.set(key, { m, n, kx, kz, k, frequency, height: q + height, speed: qdot + speed, time });
}

// Project a rectangular contact footprint onto the modes. Integrating along
// both axes distinguishes a broad face from an edge at the same location.
export function driveContact(body, time, point, halfU, halfV, displaced, impulse, gravity) {
  if (!displaced && !impulse.some(Boolean)) return;
  const radius = Math.max(.015, Math.sqrt(halfU * halfV), Math.cbrt(Math.abs(displaced)));
  addWake(body, time, point, radius, impulse);
  if (!body.frame) return;
  const f = body.frame, offset = sub(point, f.origin), u = dot(offset, f.u), v = dot(offset, f.v);
  const iu = dot(impulse, f.u), iv = dot(impulse, f.v), area = f.width * f.depth;
  for (let m = 0; m <= body.order; m++) for (let n = 0; n <= body.order; n++) {
    if (m + n === 0 || m + n > body.order) continue;
    const kx = m * Math.PI / f.width, kz = n * Math.PI / f.depth;
    const k = Math.hypot(kx, kz), depth = body.level - f.bottom;
    const cu = Math.cos(kx * u), su = Math.sin(kx * u), cv = Math.cos(kz * v), sv = Math.sin(kz * v);
    const weight = (m ? 2 : 1) * (n ? 2 : 1) * sinc(kx * halfU) * sinc(kz * halfV) / area;
    const falloff = verticalRatio(k, depth, point[1] - f.bottom, false);
    const horizontal = -kx * su * cv * iu - kz * cu * sv * iv;
    const vertical = k * Math.tanh(k * depth) * cu * cv * impulse[1];
    driveMode(body, time, m, n, displaced * weight * cu * cv,
      weight * falloff * (horizontal + vertical) / body.density, gravity);

  }
}

// Horizontal acceleration changes the compact free-plane motion also in a
// tilted or tapered vessel. Conserved volume fixes its vertical intercept.
export function tiltRate(body, deltaVelocity, gravity) {
  if (!body.shape.pocket || !body.amount) return;
  const shape = body.shape, depth = Math.max(shape.tolerance, body.level - shape.min[1]);
  for (const [j, i] of [[0, 0], [1, 2]]) {
    const k = Math.PI / (shape.max[i] - shape.min[i]);
    const w2 = gravity * k * Math.tanh(k * depth);
    body.tilt[j].frequency = Math.sqrt(w2);
    body.tilt[j].speed -= w2 / gravity * deltaVelocity[i];
  }
}

export function advanceTilt(body, dt) {
  for (const mode of body.tilt) {
    if (!mode.frequency || (!mode.height && !mode.speed)) continue;
    const angle = mode.frequency * dt, s = Math.sin(angle), c = Math.cos(angle);
    const q = mode.height, v = mode.speed;
    // The exact underdamped oscillator decays to rest independent of tick size.
    const decay = .12 * mode.frequency, wd = mode.frequency;
    const envelope = Math.exp(-decay * dt);
    mode.height = envelope * (q * c + (v + decay * q) / wd * s);
    mode.speed = envelope * (v * c - (wd * q + decay * (v + decay * q) / wd) * s);
  }
}

export function motionAt(body, time, point) {
  const f = body.frame, flow = [0, 0, 0];
  const field = body.field?.time === time ? body.field.value : surfaceField(body, time);
  let pressureHead = 0, surfaceSpeed = 0;
  if (f) {
    const d = sub(point, f.origin), u = dot(d, f.u), v = dot(d, f.v);
    const h = body.level - f.bottom, y = point[1] - f.bottom;
    for (const { kx, kz, k, height: q, speed: rate } of field.modes) {
      const cu = Math.cos(kx * u), su = Math.sin(kx * u), cv = Math.cos(kz * v), sv = Math.sin(kz * v);
      const basis = cu * cv, du = -kx * su * cv, dv = -kz * cu * sv;
      surfaceSpeed += rate * basis;
      const attenuation = verticalRatio(k, h, y, false);
      pressureHead += q * basis * attenuation;
      const potential = h > 0 ? rate * attenuation / (k * Math.tanh(k * h)) : 0;
      for (const i of [0, 2]) {
        const derivative = du * f.u[i] + dv * f.v[i];
        flow[i] += potential * derivative;
      }
      flow[1] += rate * basis * verticalRatio(k, h, y, true);

    }

  }
  const slope = body.slope, offset = sub(point, body.shape.middle);
  const tilt = riseAt(slope, body.shape.middle, point);
  let tiltSpeed = 0;
  for (const [j, i] of [[0, 0], [1, 2]]) {
    const mode = body.tilt[j];
    tiltSpeed += mode.speed * offset[i];
    if (mode.frequency) flow[i] += mode.speed * body.gravity / (mode.frequency ** 2);
  }
  surfaceSpeed += tiltSpeed;
  flow[1] += tiltSpeed * Math.min(1, Math.max(0, (point[1] - body.shape.min[1]) /
    Math.max(body.shape.tolerance, body.level + tilt - body.shape.min[1])));
  return { ...field.at(point[0], point[2]), surfaceSpeed, velocity: plus(plus(flow, body.velocity), wakeAt(body, time, point)), pressureHead };
}

// One material owns retained and airborne water. No renderer clock is used.
// All public coordinates are metres, seconds and kilograms with Y up.
import { amountOf, pointAt, reconcileSlides, speedAt, transport } from './flight.js';
import { boundary, contactFaces, contains, cross, dot, fillGeometry, fromRectangles, identityAxes, length,
  normalise, place, plus, pressurePatch, riseAt, scale, sub, submerged, surfaceFaces } from './geometry.js';
import { advanceTilt, driveContact, tiltRate, driveMode, motionAt, waveFrame } from './motion.js';

import { rectangularPressure, surfaceField } from './surface.js';
import { streamAt, streamRadius } from './stream-query.js';
import { ejectAtWaterline } from './entry.js';
import { kick, moveRigid, solidContacts } from './rigid.js';
import { addWake } from './wake.js';
import { canDischarge, connections, exchange } from './openings.js';

const zero = () => [0, 0, 0];
function vector(v) {
  if (v.length !== 3 || !v.every(Number.isFinite)) throw RangeError('Expected three finite components.');
  return [...v];
}
function positive(v, name) {
  if (!(Number.isFinite(v) && v > 0)) throw RangeError('Expected positive finite ' + name);
  return v;
}
function impulseAt(body, impulse, point) {
  body.impulse = plus(body.impulse, impulse);
  body.angularImpulse = plus(body.angularImpulse, cross(sub(point, body.shape.center), impulse));
}

function updateGeometry(body, center, axes) {
  body.shape = place(body.mesh, center, axes);
  body.frame = body.shape.pocket ? waveFrame(body.shape) : null;
}

function makeBody(input, density, order, gravity) {
  const mesh = boundary(input.rectangles ? fromRectangles(input.rectangles) : input);
  const body = { id: input.id, mesh, density, order, gravity,
    tilt: [0, 1].map(() => ({ height: 0, speed: 0, frequency: 0 })), slope: [0, 0], amount: input.volume ?? 0,
    velocity: vector(input.velocity ?? zero()), angularVelocity: vector(input.angularVelocity ?? zero()),
    mass: input.mass, free: input.free ?? false, inertia: input.inertia?.map(x => positive(x, 'principal inertia')),
    waves: new Map(), wakes: new Map(), previousWet: new Map(), impulse: zero(), angularImpulse: zero() };
  if (!(typeof input.id === 'string' && input.id.length) || !(Number.isFinite(body.amount) && body.amount >= 0))
    throw RangeError('A body needs a unique name and finite nonnegative initial volume.');
  if (body.mass !== undefined) positive(body.mass, 'mass');
  if (body.inertia && body.inertia.length !== 3) throw RangeError('Expected three principal moments.');
  if (body.free && !(body.mass && body.inertia)) throw RangeError('A free body needs mass and principal inertia.');
  updateGeometry(body, vector(input.center ?? zero()), (input.axes ?? identityAxes).map(vector));
  if (body.amount && !body.shape.pocket) throw RangeError('A starting volume needs an open pocket.');
  body.envelope = body.shape.pocket ? submerged(body.shape.hull.map(f => f.points), body.shape.max[1], body.shape.middle).volume : 0;
  body.velocityAt = p => plus(body.velocity, cross(body.angularVelocity, sub(p, body.shape.center)));
  return body;
}

function geometryFor(body, solids) {
  const candidates = solids.filter(s => s !== body && (!s.shape.pocket || s.envelope < body.envelope ||
    (s.envelope === body.envelope && s.id < body.id)) &&
    !s.shape.min.some((v, i) => v >= body.shape.max[i] || s.shape.max[i] <= body.shape.min[i]));
  const cache = body.cache;
  if (cache?.shape === body.shape && candidates.length === cache.others.length &&
      candidates.every((s, i) => s.shape === cache.others[i])) return;
  const excluded = candidates.filter(s => !s.shape.sheet);
  const fill = fillGeometry(body.shape, excluded);
  const contacts = candidates.map(s => ({ body: s, faces: contactFaces(s.shape, body.shape) }));
  body.cache = { shape: body.shape, excluded, others: candidates.map(s => s.shape), fill, contacts };
}

function settle(body, time, gravity) {
  const slope = body.tilt.map(mode => mode.height);
  if (body.sectionCache !== body.cache || slope.some((v, i) => v !== body.slope[i])) {
    body.slope = slope;
    body.section = body.cache.fill.section(slope);
    body.sectionCache = body.cache;
    body.settledAmount = NaN;
  }
  if (body.amount === body.settledAmount) return;
  body.field = null;
  const level = body.section.level(body.amount);
  const water = body.section.content(level, !!body.inertia);
  body.waterCenter = water.center;
  body.waterSecond = water.second && water.volume > 0 ? scale(water.second, body.amount / water.volume) : null;
  body.settledAmount = body.amount;
  const changed = body.level !== level || body.levelShape !== body.shape;
  body.level = level;
  body.faces = body.amount > 0 ? surfaceFaces(body) : [];
  if (changed || !body.amount) {
    body.levelShape = body.shape;
    if (body.amount === 0) {
      body.waves.clear(); body.wakes.clear();
      for (const mode of body.tilt) { mode.height = 0; mode.speed = 0; }
    }
    if (body.frame && body.amount) {
      for (const mode of body.waves.values()) {
        // Preserve both independent coordinates when the frequency changes.
        const { m, n } = mode, f = body.frame;
        const k = Math.hypot(m * Math.PI / f.width, n * Math.PI / f.depth);
        const w = Math.sqrt((gravity + .000072 * k * k) * k * Math.tanh(k * (level - f.bottom)));
        if (w !== mode.frequency && w > 0) {
          const angle = mode.frequency * (time - mode.time), c = Math.cos(angle), s = Math.sin(angle);
          const height = mode.height * c + mode.speed / mode.frequency * s;
          mode.speed = mode.speed * c - mode.height * mode.frequency * s;
          Object.assign(mode, { time, frequency: w, height });
        }
      }
    }
  }
}

function bodyContacts(pocket, time, dt, gravity, arcs) {
  const { shape, density, frame } = pocket, wetNow = new Map(), contactNow = new Map(), pending = [], entries = [];
  for (const part of pocket.cache.fill.intrusions) {
    const wet = submerged(part.polygons, pocket.level, shape.middle, pocket.slope);
    wetNow.set(part.body.id, wet.volume);
  }
  for (const { body, faces } of pocket.cache.contacts) {
    const impulse = zero(), contactMoment = zero();
    let area = 0;
    for (const face of faces) {
      const p = face.points[0], sample = motionAt(pocket, time, p);
      const head = q => pocket.level + riseAt(pocket.slope, shape.middle, q) - q[1] + sample.pressureHead;
      const patch = pocket.field?.value.modes.length ? rectangularPressure(face, pocket.field.value, shape.tolerance) ??
        pressurePatch(face, head) : pressurePatch(face, head);
      if (!patch) continue;
      const { center } = patch, signal = motionAt(pocket, time, center);
      const relative = sub(body.velocityAt(center), signal.velocity);
      const speed = dot(relative, face.normal);
      // A thin two-sided sheet has drag on either face and no enclosed volume.
      // A closed solid receives pressure on each actual wetted face.
      const activeSpeed = body.shape.sheet ? speed : Math.max(0, speed);
      let after = activeSpeed;
      const coefficient = .5 * density * patch.area * dt;
      if (body.free && activeSpeed) {
        const moment = cross(sub(center, body.shape.center), face.normal);
        const inverseMass = body.shape.axes.reduce((sum, axis, i) =>
          sum + dot(moment, axis) ** 2 / body.inertia[i], 1 / body.mass);
        after = 2 * activeSpeed / (1 + Math.sqrt(1 + 4 * coefficient * inverseMass * Math.abs(activeSpeed)));
      }
      const drag = scale(face.normal, -coefficient * after * Math.abs(after));
      if (!body.shape.sheet) {
        const pressure = scale(face.normal, -density * gravity * patch.integral * dt);
        impulseAt(body, pressure, patch.pressureCenter);
        impulseAt(pocket, scale(pressure, -1), patch.pressureCenter);
      }
      impulseAt(body, drag, center);
      for (let j = 0; j < 3; j++) {
        impulse[j] -= drag[j];
        contactMoment[j] += patch.area * center[j];
      }
      area += patch.area;
    }
    if (area) {
      const point = scale(contactMoment, 1 / area);
      const half = axis => Math.max(...body.shape.vertices.map(p => Math.abs(dot(sub(p, point), axis))));
      const delta = (wetNow.get(body.id) ?? 0) - (pocket.previousWet.get(body.id) ?? 0);
      const footprint = [point, frame ? half(frame.u) : Math.sqrt(area) / 2,
        frame ? half(frame.v) : Math.sqrt(area) / 2];
      pending.push([...footprint, delta, impulse]);
      contactNow.set(body.id, footprint);
      if (delta > 0) entries.push({ body, delta });
    }
  }
  for (const [id, volume] of pocket.previousWet) {
    const footprint = pocket.lastContact?.get(id);
    if (volume && footprint && !contactNow.has(id)) pending.push([...footprint, -volume, zero()]);
  }
  pocket.previousWet = wetNow;
  pocket.lastContact = contactNow;
  for (const { body, delta } of entries) ejectAtWaterline(pocket, body, delta, time, dt, gravity, arcs);
  for (const args of pending) driveContact(pocket, time, ...args, gravity);
}

export function createWater({ bodies: inputs = [], gravity = 9.81, density = 1000, order = 4, maxStep = 1 / 60, contactLength = .01 } = {}) {
  positive(gravity, 'gravity'); positive(density, 'density'); positive(maxStep, 'maximum contact step'); positive(contactLength, 'redirect length');
  if (!Number.isSafeInteger(order) || order < 1) throw RangeError('Expected positive integer modal order.');
  const bodies = inputs.map(input => makeBody(input, density, order, gravity));
  const lookup = new Map(bodies.map(b => [b.id, b]));
  if (lookup.size !== bodies.length) throw RangeError('Body names must be unique.');
  const bodyFor = id => { if (!lookup.has(id)) throw RangeError('Unknown body ' + id); return lookup.get(id); };
  const pockets = bodies.filter(b => b.shape.pocket).sort((a, b) => a.envelope - b.envelope || a.id.localeCompare(b.id));
  let time = 0, arcs = [];
  function prepare(at) {
    for (const pocket of pockets) { geometryFor(pocket, bodies); settle(pocket, at, gravity); }
  }
  prepare(time);
  // Initial immersion is an initial condition, not an impact.
  for (const pocket of pockets) for (const part of pocket.cache.fill.intrusions)
    pocket.previousWet.set(part.body.id, submerged(part.polygons, pocket.level, pocket.shape.middle, pocket.slope).volume);

  function updateSlides(at) {
    if (arcs.some(a => a.slide)) arcs = reconcileSlides(arcs, lookup, at, [0, -gravity, 0], contactLength);
  }

  function tick(begin, end, graph) {
    const dt = end - begin;
    prepare(begin);
    for (const b of bodies) { b.impulse = zero(); b.angularImpulse = zero(); }
    const arrivals = [];
    for (const b of pockets) b.field = { time: begin + dt / 2, value: surfaceField(b, begin + dt / 2) };
    exchange(pockets, graph, arcs, begin, end, gravity, impulseAt, (...args) => arrivals.push(args));
    for (const b of pockets) {
      settle(b, begin, gravity);
      if (!b.amount) continue;
      b.field = { time: begin, value: surfaceField(b, begin) };
      bodyContacts(b, begin, dt, gravity, arcs);
      const center = b.waterCenter;
      impulseAt(b, [0, -density * gravity * b.amount * dt, 0], center);
    }
    if (arcs.length) for (const b of pockets) b.field = { time: begin, value: surfaceField(b, begin + dt / 2) };
    if (arcs.length) arcs = transport(arcs, bodies, begin, end, [0, -gravity, 0], contactLength, (hit, volume, outgoing) => {
      const leaving = outgoing.reduce((sum, a) => sum + amountOf(a), 0);
      const captured = hit.capture ? Math.max(0, volume - leaving) : 0;
      let momentum = scale(hit.velocity, volume);
      for (const part of outgoing) momentum = plus(momentum, part.velocity, -amountOf(part));
      const impulse = scale(plus(momentum, hit.body.velocityAt(hit.point), -captured), density);
      impulseAt(hit.body, impulse, hit.point);
      if (captured) {
        hit.body.amount += captured;
        arrivals.push([hit.body, end, hit.point, 0, 0, captured, impulse, gravity]);
      }
    });
    for (const b of bodies) {
      b.totalImpulse = plus(b.totalImpulse, b.impulse);
      b.totalAngular = plus(b.totalAngular, b.angularImpulse);
      if (b.free) {
        const previous = b.velocity;
        kick(b, plus(b.impulse, [0, -gravity, 0], b.mass * dt), b.angularImpulse, dt);
        tiltRate(b, sub(b.velocity, previous), gravity);
      }
      if (b.shape.pocket) advanceTilt(b, dt);
    }
    const before = new Map(bodies.map(b => [b, b.shape]));
    for (const b of bodies) moveRigid(b, dt, updateGeometry);
    prepare(end);
    if (bodies.some(b => b.free)) {
      solidContacts(bodies, before, updateGeometry);
      prepare(end);
    }
    for (const args of arrivals) driveContact(...args);
    updateSlides(end);
  }

  return {
    get time() { return time; },
    advance(seconds) {
      if (!(Number.isFinite(seconds) && seconds >= 0 && Number.isFinite(time + seconds)))
        throw RangeError('Expected a finite nonnegative duration.');
      const target = time + seconds;
      for (const b of bodies) { b.totalImpulse = zero(); b.totalAngular = zero(); }
      while (time < target) {
        const graph = connections(pockets, bodies);
        const active = arcs.length || bodies.some(b => b.free || b.velocity.some(Boolean) || b.angularVelocity.some(Boolean))
          || pockets.some(b => canDischarge(b, graph) || b.tilt.some(q => q.speed || q.height) ||
            ((b.waves.size || b.wakes.size) && b.cache.contacts.length));
        const end = active ? Math.min(target, time + maxStep) : target;
        if (end === time) throw RangeError('Water clock exceeded time precision.');
        tick(time, end, graph);
        time = end;
      }
    },
    move(id, { center, axes, velocity, angularVelocity, free } = {}) {
      const b = bodyFor(id);
      if (free && !(b.mass && b.inertia)) throw RangeError('Release needs mass and principal inertia.');
      if (center || axes) updateGeometry(b, vector(center ?? b.shape.center), (axes ?? b.shape.axes).map(vector));
      if (velocity) {
        const next = vector(velocity);
        tiltRate(b, sub(next, b.velocity), gravity);
        b.velocity = next;
      }
      if (angularVelocity) b.angularVelocity = vector(angularVelocity);
      if (free !== undefined) b.free = free;
      prepare(time);
      updateSlides(time);
    },
    impulse(id, point, impulse) {
      const b = bodyFor(id), j = vector(impulse);
      if (!b.free) throw RangeError('An external impulse needs a released body.');
      const previous = b.velocity;
      kick(b, j, cross(sub(vector(point), b.shape.center), j));
      tiltRate(b, sub(b.velocity, previous), gravity);
    },
    wave(id, m, n, { height = 0, speed = 0 } = {}) {
      const b = bodyFor(id);
      if (![m, n].every(v => Number.isSafeInteger(v) && v >= 0) || m + n === 0 ||
          ![height, speed].every(Number.isFinite)) throw RangeError('Invalid wave mode.');
      if (!b.frame || !b.amount) throw RangeError('Standing waves need a wet, upright rectangular pocket.');
      driveMode(b, time, m, n, height, speed, gravity);
    },
    current(id, point, radius, impulse, angularImpulse = zero()) {
      const b = bodyFor(id);
      positive(radius, 'current radius');
      if (!b.amount) throw RangeError('A current needs retained water.');
      addWake(b, time, vector(point), radius, vector(impulse), vector(angularImpulse));
    },
    field(id) {
      const b = bodyFor(id);
      if (!b.amount) return null;
      return surfaceField(b, time);
    },
    surface(id, x, z) {
      const b = bodyFor(id);
      const h = b.level + riseAt(b.slope, b.shape.middle, [x, 0, z]), p = [x, h, z];
      if (!b.amount || !contains(b.shape, p) || b.cache.excluded.some(s => contains(s.shape, p))) return null;
      return motionAt(b, time, p);
    },
    sample(point) {
      for (const b of pockets) {
        const base = b.level + riseAt(b.slope, b.shape.middle, point);
        if (!b.amount || point[1] < b.shape.min[1]) continue;
        const value = motionAt(b, time, point);
        if (point[1] <= value.height && contains(b.shape, point[1] > base ? [point[0], base, point[2]] : point) &&
            !b.cache.excluded.some(s => contains(s.shape, point)))
          return { ...value, body: b.id, pressure: density * gravity * Math.max(0, base - point[1] + value.pressureHead) };
      }
      return streamAt(arcs, time, point);
    },
    body(id) {
      const b = bodyFor(id);
      return { center: [...b.shape.center], axes: b.shape.axes.map(a => [...a]), velocity: [...b.velocity],
        angularVelocity: [...b.angularVelocity], volume: b.amount, level: b.level, capacity: b.section?.capacity,
        impulse: [...(b.totalImpulse ?? zero())], angularImpulse: [...(b.totalAngular ?? zero())] };
    },
    streams() {
      const now = time;
      return arcs.map(a => ({ volume: amountOf(a), rate: a.rate, first: a.first, last: a.last,
        point: birth => pointAt(a, now - birth), velocity: birth => speedAt(a, now - birth),
        radius: birth => streamRadius(a, now - birth) }));
    },
    volumes() {
      const held = pockets.reduce((v, b) => v + b.amount, 0), flying = arcs.reduce((v, a) => v + amountOf(a), 0);
      return { held, flying, total: held + flying };
    },
  };
}

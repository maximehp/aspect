// Apertures come from holes in the boundary. A coplanar opening into another
// pocket transfers water directly. The exposed remainder feeds ballistic flow.
import { cross, dot, edgePlanes, length, normalise, partition, plus, pressurePatch, scale, signedDistance, sub } from './geometry.js';
import { verticalRatio } from './surface.js';
import { retain } from './flight.js';

function coplanar(a, b, tolerance) {
  return b.points.every(p => Math.abs(signedDistance(a, p)) <= tolerance);
}

export function openingGeometry(source, bodies) {
  const shape = source.shape;
  const near = bodies.filter(b => b !== source && !shape.min.some((v, i) =>
    v > b.shape.max[i] + shape.tolerance || b.shape.min[i] > shape.max[i] + shape.tolerance));
  const cache = source.outlets;
  if (cache?.shape === shape && near.length === cache.near.length && near.every((b, i) => b.shape === cache.near[i]))
    return cache;
  const ports = [], blocked = [];
  for (const opening of shape.openings) {
    let parts = [opening.points];
    function remove(mask, collect) {
      const rest = [];
      for (const poly of parts) {
        const { inside, outside } = partition(poly, mask, shape.tolerance);
        rest.push(...outside);
        if (inside.length >= 3) collect({ normal: opening.normal, points: inside });
      }
      parts = rest;
    }
    for (const b of near) {
      if (b.shape.pocket) continue;
      const sheet = b.shape.sheet;
      if (sheet && !coplanar(opening, b.shape.walls[0], shape.tolerance)) continue;
      const mask = sheet ? edgePlanes(b.shape.walls[0]) : b.shape.hull;
      remove(mask, face => blocked.push({ face, body: b }));
    }
    for (const b of near) {
      for (const other of b.shape.openings) {
        if (dot(opening.normal, other.normal) > -.999999999 ||
            !coplanar(opening, other, shape.tolerance)) continue;
        remove(edgePlanes(other), face => ports.push({ face, destination: b }));
      }
    }
    for (const points of parts) ports.push({ face: { normal: opening.normal, points }, destination: null });
  }
  return source.outlets = { shape, near: near.map(b => b.shape), ports, blocked };
}

function waveHead(b, p) {
  const field = b.field?.value, f = field?.frame;
  if (!f || !field.modes.length) return 0;
  const d = sub(p, f.origin), u = dot(d,f.u), v = dot(d,f.v);
  return field.modes.reduce((s,m) => s + m.height*Math.cos(m.kx*u)*Math.cos(m.kz*v)*
    verticalRatio(m.k, b.level-f.bottom, p[1]-f.bottom, false), 0);
}

const head = (b, p) => b.level - b.section.height(p) + waveHead(b,p);

function rimDischarge(source, face, gravity) {
  const field = source.field?.value, requests = [], coefficient = .6 * (2/3) * Math.sqrt(2*gravity);
  for (let i = 0; i < face.points.length; i++) {
    const a = face.points[i], edge = sub(face.points[(i+1)%face.points.length], a);
    const width = length(edge);
    if (!width) continue;
    const outward = normalise(cross(edge, face.normal)), f = field?.frame;
    const h = t => {
      const p = plus(a, edge, t);
      return (field ? field.at(p[0], p[2]).height : source.level + p[1]-source.section.height(p)) - p[1];
    };
    // An entire edge parallel to a straight crest has zero wave curvature
    // along its length even when curvature across it is optically important.
    const bound = f ? field.modes.reduce((s,m) => s + Math.abs(m.height)*
      (Math.abs(m.kx*dot(edge,f.u)) + Math.abs(m.kz*dot(edge,f.v)))**2, 0) : 0;
    const pending = [[0,1,h(0),h(1)]];
    while (pending.length) {
      const [lo,hi,hl,hr] = pending.pop(), span = hi-lo;
      const error = bound*span*span/8;
      if (Math.max(hl,hr)+error <= 0) continue;
      if (error > 1e-6 + .01*Math.max(0,hl,hr)) {
        const mid = (lo+hi)/2, hm = h(mid);
        pending.push([mid,hi,hm,hr], [lo,mid,hl,hm]);
        continue;
      }
      const start = hl < 0 ? Math.max(0, hl/(hl-hr)) : 0, stop = hr < 0 ? Math.min(1,hl/(hl-hr)) : 1;
      if (!(stop > start)) continue;
      const mid = (start+stop)/2, radius = (stop-start)/Math.sqrt(12);
      const h1 = Math.max(0,hl+(hr-hl)*(mid-radius)), h2 = Math.max(0,hl+(hr-hl)*(mid+radius));
      const w1 = h1**1.5, w2 = h2**1.5, rate = coefficient*width*span*(stop-start)*(w1+w2)/2;
      if (rate > 0) requests.push({ point: plus(a,edge,lo+span*(mid+radius*(w2-w1)/(w2+w1))),
        rate, direction: outward, speed: Math.sqrt(gravity*(h1+h2)) });
    }
  }
  return requests;
}

function discharges(source, face, destination, gravity) {
  const normal = face.normal;
  if (!destination && normal[1] > 1 - 1e-12) return rimDischarge(source, face, gravity);
  const requests = [];
  const delta = p => head(source, p) - (destination ? Math.max(0, head(destination, p)) : 0);
  // On either side of the receiving surface the pressure difference is affine.
  let pieces = [face.points];
  if (destination) {
    const m = destination.shape.middle;
    const plane = { points: [[m[0], destination.level, m[2]]], normal: normalise([-destination.slope[0], 1, -destination.slope[1]]) };
    const cut = partition(face.points, [plane], source.shape.tolerance);
    pieces = [cut.inside, ...cut.outside].filter(p => p.length >= 3);
  }
  for (const points of pieces) {
    const patch = pressurePatch({ points, normal }, delta);
    if (!patch?.integral) continue;
    const speed = Math.sqrt(2 * gravity * patch.integral / patch.area);
    const direction = normal[1] > 0 && !destination ? normalise([normal[0], 0, normal[2]]) : normal;
    const projected = Math.max(0, dot(normal, direction));
    const rate = .62 * projected * patch.area * speed;
    if (rate > 0) requests.push({ point: patch.center, rate, speed, direction });
  }
  return requests;
}

// All ports sharing a retained amount must see the same before/after state.
// Limit each connected set together when the trial transfers would run dry
// or reverse a pressure difference. Unrelated pours keep their own time scale.
function limitTransfers(requests) {
  const parent = new Map(), net = new Map();
  function root(b) {
    const next = parent.get(b);
    if (!next || next === b) return b;
    const r = root(next);
    parent.set(b, r);
    return r;
  }
  for (const r of requests) {
    net.set(r.source, (net.get(r.source) ?? 0) - r.volume);
    if (r.destination) {
      parent.set(root(r.destination), root(r.source));
      net.set(r.destination, (net.get(r.destination) ?? 0) + r.volume);
    }
  }
  const limits = new Map();
  for (const r of requests) {
    const group = root(r.source);
    let hi = limits.get(group) ?? 1;
    const after = (b, fraction) => b.section.level(b.amount + fraction * net.get(b)) - b.section.height(r.point) + waveHead(b,r.point);
    const forward = fraction => after(r.source, fraction) >= (r.destination ? Math.max(0, after(r.destination, fraction)) : 0);
    if (forward(hi)) continue;
    let lo = 0;
    for (let i = 0; i < 36; i++) {
      const mid = (lo + hi) / 2;
      if (forward(mid)) lo = mid; else hi = mid;
    }
    limits.set(group, lo);
  }
  for (const r of requests) r.volume *= limits.get(root(r.source)) ?? 1;
}

// The smaller open shell owns its interior even while it is dipped in a
// larger pocket. Only the submerged part of its opening communicates directly.
// Above the surrounding water the same mouth can still release a falling jet.
export function connections(pockets, bodies) {
  const graph = new Map(pockets.map(b => [b, { ports: [], blocked: [] }]));
  for (const source of pockets) {
    const boundary = openingGeometry(source, bodies), out = graph.get(source);
    out.blocked = boundary.blocked;
    const surrounds = pockets.filter(b => b.cache.excluded.includes(source) && b.amount);
    for (const port of boundary.ports) {
      if (port.destination || !surrounds.length) { out.ports.push(port); continue; }
      let parts = [port.face.points];
      for (const b of surrounds) {
        const m = b.shape.middle;
        const waterPlane = { points: [[m[0], b.level, m[2]]], normal: normalise([-b.slope[0], 1, -b.slope[1]]) };
        const rest = [];
        for (const poly of parts) {
          const cut = partition(poly, [...b.shape.hull, waterPlane], source.shape.tolerance);
          rest.push(...cut.outside);
          if (cut.inside.length < 3) continue;
          const normal = port.face.normal;
          out.ports.push({ face: { points: cut.inside, normal }, destination: b });
          graph.get(b).ports.push({ face: { points: cut.inside.slice().reverse(), normal: scale(normal, -1) }, destination: source });
        }
        parts = rest;
      }
      for (const points of parts) out.ports.push({ face: { points, normal: port.face.normal }, destination: null });
    }
  }
  return graph;
}

export function canDischarge(source, graph) {
  if (!source.amount) return false;
  // This is a future bound. A turning point or a dry vertex does not permit
  // jumping across a later crest that may spill over the middle of an edge.
  let amplitude = 0;
  if (source.frame) for (const m of source.waves.values())
    amplitude += Math.hypot(m.height, m.speed / m.frequency);
  return graph.get(source).ports.some(({ face, destination }) =>
    face.points.some(p => source.level + amplitude > source.section.height(p)) &&
    (!destination || amplitude || destination.waves.size || face.points.some(p => head(source,p) > head(destination,p))));
}

export function exchange(pockets, graph, arcs, begin, end, gravity, impulseAt, drive) {
  const dt = end - begin, requests = [];
  for (const source of pockets) {
    if (!source.amount) continue;
    const { ports, blocked } = graph.get(source);
    for (const { face, body } of blocked) {
      const patch = pressurePatch(face, p => head(source, p));
      if (!patch?.integral) continue;
      const load = scale(face.normal, source.density * gravity * dt * patch.integral);
      // Closed solids already receive this pressure through their wetted skin.
      if (body.shape.sheet) {
        impulseAt(body, load, patch.pressureCenter);
        impulseAt(source, scale(load, -1), patch.pressureCenter);
      }
    }
    if (!canDischarge(source, graph)) continue;
    let lowest = Infinity;
    const local = [];
    for (const { face, destination } of ports) {
      const flows = discharges(source, face, destination, gravity);
      if (!flows.length) continue;
      lowest = Math.min(lowest, ...face.points.map(source.section.height));
      for (const flow of flows) local.push({ source, destination, ...flow, volume: flow.rate * dt });
    }
    if (!local.length) continue;
    lowest -= source.field?.value.amplitude ?? 0;
    const retained = lowest === source.section.lip ? source.section.capacity : source.section.content(lowest).volume;
    const excess = Math.max(0, source.amount - retained);
    const total = local.reduce((sum, flow) => sum + flow.volume, 0);
    const factor = Math.min(1, excess / total);
    for (const r of local) {
      r.volume *= factor;
      if (r.volume > 0) requests.push(r);
    }
  }
  limitTransfers(requests);
  // Observe all heads before changing any quantities. The only owners after
  // this point are source, destination or one continuous release interval.
  for (const { source, destination, point, volume, direction, speed } of requests) {
    if (!volume) continue;
    const velocity = plus(source.velocityAt(point), direction, speed);
    source.amount -= volume;
    impulseAt(source, scale(direction, -volume * source.density * speed), point);
    if (destination) {
      destination.amount += volume;
      const impulse = scale(sub(velocity, destination.velocityAt(point)), volume * source.density);
      impulseAt(destination, impulse, point);
      drive(destination, end, point, 0, 0, volume, impulse, gravity);
    } else {
      retain(arcs, { first: begin, last: end, rate: volume / dt, origin: point, velocity,
        acceleration: [0, -gravity, 0], from: source.id });
    }
  }
}

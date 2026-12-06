// A nearer black-backed source replaces part of a uniform background. The
// interior response to the full background is identical across qualifying
// foreground poses, even when paths reflect or scatter before reaching a reader.
import { exact, addQ, subQ, mulQ, dotQ } from '../authored-scalar.js';
import { airFlight } from './room-air-flight.js';
import { sheetSight } from './sheet-sight.js';
import { interval as I, add, mul, div } from '../elementary-interval.js';
const dims = [0, 1, 2],
  one = Object.freeze([1, 1, 1]);
const diff = (a, b) => a.map((v, k) => subQ(v, b[k]));
const corners = (box) =>
  [0, 1].flatMap((x) =>
    [0, 1].flatMap((y) => [0, 1].map((z) => [exact(box[0][x]), exact(box[1][y]), exact(box[2][z])])),
  );

const sub = (a, b) => add(a, [-b[1], -b[0]]);
const dot = (a, b) => dims.reduce((s, k) => add(s, mul(a[k], b[k])), I(0));
export function coversTerminal(box, front, back) {
  const x = box.map((q, k) => sub(q, back.origin[k])),
    y = front.box.map((q, k) => sub(q, back.origin[k]));
  const frontSide = dot(
    front.normal,
    box.map((q, k) => sub(q, front.origin[k])),
  );
  const hp = dot(back.normal, x),
    hq = dot(back.normal, y),
    separation = sub(hp, hq);
  if (frontSide[1] <= 0 || hq[1] <= 0 || separation[1] <= 0) return false;
  if (
    frontSide[0] > 0 &&
    hq[0] > 0 &&
    separation[0] > 0 &&
    back.dual.every((row) => {
      const z = div(sub(mul(hp, dot(row, y)), mul(hq, dot(row, x))), separation);
      return z[0] >= -1 && z[1] <= 1;
    })
  )
    return true;
  const positions = corners(box);
  const source = [-1, 1].flatMap((u) =>
    [-1, 1].map((v) =>
      dims.map((j) =>
        addQ(front.center[j], addQ(mulQ(exact(u), front.axisU[j]), mulQ(exact(v), front.axisV[j]))),
      ),
    ),
  );
  const heights = (xs) =>
    xs.map((p) => {
      const x = diff(p, back.center);
      return { h: dotQ(back.N, x), z: back.rows.map((r) => dotQ(r, x)) };
    });
  if (positions.some((p) => dotQ(front.N, diff(p, front.center)).n <= 0n)) return false;
  const P = heights(positions),
    Q = heights(source);
  // The front hit must lie strictly between the observer and the rear plane.
  if (Q.some((q) => q.h.n <= 0n)) return false;
  for (const p of P)
    for (const q of Q) {
      const h = subQ(p.h, q.h);
      if (h.n <= 0n) return false;
      for (let j = 0; j < 2; j++) {
        // Native coordinate of the rear hit times h. Both inequalities are
        // multi-affine on the observer box times the emitting parallelogram.
        const num = subQ(mulQ(p.h, q.z[j]), mulQ(q.h, p.z[j]));
        if (subQ(h, num).n < 0n || addQ(h, num).n < 0n) return false;
      }
    }
  return true;
}
export function nestedTerminals(box, fields) {
  if (fields.size !== 2) return;
  const [[i, a], [j, b]] = [...fields];
  if (coversTerminal(box, a, b)) return { front: i, back: j };
  if (coversTerminal(box, b, a)) return { front: j, back: i };
}
const product = (x, y) => (!x || !y ? [0, 0] : mul(I(x), I(y)));
function energy(b, f, B, F, edge) {
  const gap = B === F ? 0 : Math.max(0, add(I(B), I(-F))[edge]);
  const x = product(b, gap),
    y = product(f, F);
  return !x[1] ? y[edge] : !y[1] ? x[edge] : Math.max(0, add(x, y)[edge]);
}
// Every positive linear physical observation has unit-background B >=
// unit-foreground F >= 0. Intersect the independent bounds with that order
// before multiplying by either spectral contrast.
export function bindNestedObservation(back, front, b, f) {
  if (!back || !front) return;
  const result = [[], []];
  for (const j of dims) {
    if (b[j] === f[j]) {
      result[0][j] = Math.max(0, product(b[j], back[0][j])[0]);
      result[1][j] = Math.max(0, product(b[j], back[1][j])[1]);
      continue;
    }
    const B = Math.max(back[0][j], front[0][j]),
      H = back[1][j],
      L = front[0][j],
      F = Math.min(front[1][j], H);
    if (![B, H, L, F].every(Number.isFinite) || B > H || L > F) return;
    const rising = f[j] >= b[j];
    result[0][j] = energy(b[j], f[j], B, rising ? L : Math.min(B, F), 0);
    result[1][j] = energy(b[j], f[j], H, rising ? F : L, 1);
  }
  return result;
}

// Both drives use the same immutable interior objects and indices. A
// retained branch owns only its current response and the native geometry
// needed for its next pose, independent of the other branch's lifetime.
function unitField(common, lamp, key, kernel, compile, unitPupils) {
  const source = { ...lamp, emission: [{ ...lamp.emission[0], rgb: one }] };
  const scene = { ...common.room, rectangles: [...common.room.rectangles, source] };
  const service = compile(scene, kernel, { commonInterior: common, unitPupils, originalLamp: lamp });
  let solid, withAir;
  function material() {
    return (solid ??= service.scatteringRoom(0));
  }
  return {
    key,
    kernel,
    service,
    material,
    enteredAir() {
      return (withAir ??= material()?.withMatteIngress()?.withFirstAir());
    },
  };
}
export function prepareExteriorLayers(room, pair, cache, compile, boundary, unitPupils, kernels = { front: {}, back: {} }) {
  if (
    !pair ||
    room.rectangles.filter((s) => s.emission).length !== 2 ||
    [...(room.solids ?? []), ...(room.roundedBoxes ?? []), ...(room.media ?? [])].some((s) => s.emission)
  )
    return;
  const { front, back } = pair,
    work = { unitFieldsBuilt: 0, unitFieldsReused: 0 };
  const common = (cache.interior ??= {
    room: { ...room, rectangles: room.rectangles.filter((r) => !r.emission) },
    sources: new Map(),
  });
  const index = (i) => i - Number(front < i) - Number(back < i);
  function branch(id) {
    const lamp = room.rectangles[id];
    const key = JSON.stringify([
      lamp.center,
      lamp.axisU,
      lamp.axisV,
      lamp.edgeCoordinates,
      lamp.edgeTransform,
    ]);
    let slot = common.sources.get(id);
    if (slot?.key === key) {
      work.unitFieldsReused++;
      return slot;
    }
    // A changed obstacle invalidates the unit field. Its ordinary geometry
    // directory can still validate individual relationships against the
    // new operands. Keep at most the two physical source roles.
    const kernel = slot?.kernel ?? kernels[id === front ? 'front' : 'back'];
    slot = unitField(common, lamp, key, kernel, compile, unitPupils);
    common.sources.set(id, slot);
    work.unitFieldsBuilt++;
    return slot;
  }
  const b = room.rectangles[back].emission[0].rgb,
    f = room.rectangles[front].emission[0].rgb;
  const identical = b.every((v, j) => v === f[j]);
  const B = branch(back),
    F = identical ? undefined : branch(front);
  const combine = (x, y) =>
    identical && x
      ? x.map((row, e) => row.map((v, j) => Math.max(0, product(v, b[j])[e])))
      : bindNestedObservation(x, y, b, f);
  const interior = (id) =>
    Number.isInteger(id) && id >= 0 && id < room.rectangles.length && id !== back && id !== front;
  return {
    front,
    back,
    work,
    identical,
    box: boundary.box,
    incident(p, d) {
      return boundary.incident(p, d, identical ? back : undefined);
    },
    flights() {
      const rear = B.service.roomFlights(),
        fore = F?.service.roomFlights();
      if (!rear || (!identical && !fore)) return;
      const inside = (p) =>
        p?.length === 3 && dims.every((j) => p[j] >= boundary.box[j][0] && p[j] <= boundary.box[j][1]);
      const sheets = room.rectangles.map((_, i) => i).filter(interior);
      const foreground = identical && sheetSight({
        rectangles: [room.rectangles[front]], roundedBoxes: [], solids: [],
      });
      function observation(x, y) {
        if (!x || (!identical && !y)) return;
        const result = { transmission: x.transmission };
        for (const key of ['air', 'terminal', 'bounds']) {
          result[key] = combine(x[key], y?.[key]);
          if (!result[key]) return;
        }
        return result;
      }
      return {
        between(from, to) {
          if (!inside(from) || !inside(to)) return;
          const x = rear.between(from, to),
            y = fore?.between(from, to);
          if (!x || (!identical && !y)) return;
          return airFlight(combine(x.air, y?.air), x.transmission);
        },
        toMaterial(from, id, side, u, v) {
          if (!inside(from) || !interior(id)) return;
          const read = (s) => s?.toMaterial(from, index(id), side, u, v);
          return observation(read(rear), read(fore));
        },
        along(from, direction) {
          if (!inside(from)) return;
          const x = rear.along(from, direction);
          if (!x) return;
          const y = fore?.along(from, direction);
          if (x.id === sheets.length) {
            // Once the ray leaves the enclosing box, both observations
            // have crossed exactly the same gas. The nearer emitter can
            // replace the rear contact even when their powers are equal.
            const near = identical ? foreground?.(from.map(exact), direction.map(exact)) : y;
            if (!near || (!near.escape && near.id !== (identical ? 0 : sheets.length))) return;
            const result = observation(x, y);
            if (result) return near.escape
              ? { id: back, side: x.side, ...result }
              : { id: front, side: near.side, ...result };
            return;
          }
          // A common first contact gives three positive linear observations.
          // Later branches may reach different exterior sources. Their unit
          // contact labels and individual lower proofs belong to those drives.
          const contact = {};
          for (const key of ['id', 'side', 'solid', 'face', 'sphere', 'rounded', 'escape']) {
            if (y && x[key] !== y[key]) return;
            if (x[key] !== undefined) contact[key] = key === 'id' ? sheets[x.id] : x[key];
          }
          const result = observation(x, y);
          if (result) return { ...contact, ...result, residual: !!(x.residual || y?.residual) };
        },
      };
    },
    material(id, side) {
      if (!interior(id) || ![1, -1].includes(side)) return;
      const passive = B.material()?.surface(index(id), side),
        near = F?.material()?.surface(index(id), side);
      if (!passive || (!identical && !near)) return;
      // The two input material fields are selected before receiving coordinates.
      return {
        readUV(u, v, wo) {
          const bounds = combine(passive.readUV(u, v, wo)?.bounds, near?.readUV(u, v, wo)?.bounds);
          return bounds && { bounds };
        },
      };
    },
    scatteredAirAtSheet(id, side) {
      if (!interior(id)) return;
      const read = (s) => s.service.enclosedAirSupply?.scatteredAtSheet(index(id), side)?.incident;
      return combine(read(B), F && read(F));
    },
    sphereDiameter() {
      const far = B.enteredAir()?.glass,
        near = F?.enteredAir()?.glass;
      if (!far || (!identical && !near)) return;
      return (axis) => combine(far.diameter(axis)?.outgoing, near?.diameter(axis)?.outgoing);
    },
  };
}

import { exact, subQ, mulQ, divQ, dotQ } from '../authored-scalar.js';
import { interval as I, add, mul, div, sqrt } from '../elementary-interval.js';
import { sheetChart } from '../sheet-geometry.js';
import { excludesPlateReturn } from './pane-room-return.js';
import { sphereLineResponse } from './sphere-line-response.js';

const bands = [0, 1, 2],
  zero = () => [0, 0, 0];
const times = (x, y, e) => (x && y ? Math.max(0, mul(I(x), I(y))[e]) : 0);
const plus = (x, y, e) => (x && y ? Math.max(0, add(I(x), I(y))[e]) : x || y);
const neg = (d) => d.map(({ n, d }) => ({ n: -n, d }));
function reflected(d, n) {
  const scale = divQ(mulQ(exact(2), dotQ(n, d)), dotQ(n, n));
  return d.map((x, j) => subQ(x, mulQ(scale, n[j])));
}

// At fixed polarization the reflected and transmitted shares use the
// same Fresnel coefficient. Exterior emission and diffuse reset are
// unpolarized. In air each interior eigenchannel is bounded by the
// passive peak. At fixed total the two extreme allocations fill either
// channel first. Each allocation is affine in each Fresnel coefficient.
export function plateExchange(R, tint, peak, interior, exterior) {
  function bound(kind) {
    return [0, 1].map((e) =>
      bands.map((c) => {
        const cap = peak[c];
        if (!cap) return 0;
        const mean = Math.min(cap, interior[e][c]);
        const half = mul(I(0.5), I(cap));
        const first = Math.min(mean, half[e]);
        const rest = Math.max(0, add(I(mean), I(-half[1 - e]))[e]);
        const outside = times(0.5, exterior[e][c], e);
        function channel(reflection, inside) {
          const remaining = Math.max(0, add(I(1), I(-reflection))[e]);
          const transmission = times(tint[c], remaining, e);
          if (kind === 'absorbed')
            return times(
              plus(inside, outside, e),
              times(remaining, Math.max(0, add(I(1), I(-tint[c]))[e]), e),
              e,
            );
          if (kind === 'total')
            return times(plus(inside, outside, e), Math.min(1, plus(reflection, transmission, e)), e);
          const inward = kind === 'inward';
          return plus(
            times(inward ? inside : outside, reflection, e),
            times(inward ? outside : inside, transmission, e),
            e,
          );
        }
        const extreme = e ? Math.max : Math.min;
        const part = (i, x) => extreme(...R[i].map((r) => channel(Math.max(0, Math.min(1, r)), x)));
        return Math.min(
          kind === 'total' || kind === 'absorbed' ? Infinity : cap,
          extreme(plus(part(0, first), part(1, rest), e), plus(part(0, rest), part(1, first), e)),
        );
      }),
    );
  }
  return {
    inward: bound('inward'),
    outward: bound('outward'),
    total: bound('total'),
    absorbed: bound('absorbed'),
  };
}

// A plane cannot immediately see itself. The tangent separation certificate
// excludes pane -> mirror -> pane for the entire aperture, so recursive
// substitution of reflected arguments terminates by geometry.
export function planarSight(room, field, sight, observe, donations) {
  const pane = field.roomField.paneReflection,
    outdoor = field.roomField.exteriorMattes;
  if (!pane || !outdoor || !sight) return;
  const sheets = room.rectangles,
    gate = sheets[pane.aperture];
  const mirrors = sheets.filter((r) => r.material?.kind === 'mirror');
  if (
    mirrors.length > 1 ||
    sheets.filter((r) => r.material?.kind === 'thinGlass').length !== 1 ||
    !excludesPlateReturn(sheetChart(gate), mirrors.length ? sheetChart(mirrors[0]) : undefined)
  )
    return;
  const mirror = sheets.indexOf(mirrors[0]),
    silver = mirrors[0]?.material.reflectance.slice();
  const tint = gate.material.transmittance.slice();
  const lamps = new Map();
  for (const [id, r] of sheets.entries())
    if (r.emission) {
      if (
        (r.material?.kind ?? 'diffuse') !== 'diffuse' ||
        (r.material?.color ?? r.color).some(Boolean) ||
        r.emission.length !== 1 ||
        r.emission[0].powers?.some(Boolean)
      )
        return;
      lamps.set(id, r.emission[0].rgb.slice());
    }
  const peak = bands.map((c) => Math.max(0, ...Array.from(lamps.values(), (v) => v[c])));
  const settled = field.roomField.settledAbsorption();
  const sphere = sphereLineResponse(field.glass, lamps, peak, donations, settled.source?.lamps);
  const screens = new Map(outdoor.bodies.map((b) => [b.roundedBox, b]));
  const exterior = outdoor.window.withDirectEmitters();
  const solid = field.response?.settled.withVolumeBudget(settled.source);
  function diffuser(hit) {
    const body = screens.get(hit.rounded);
    if (!body) return;
    const base = body.atContact(hit.end, hit.normal).bounds;
    // The convex body cannot illuminate itself on a straight exterior
    // flight. Include reflected self-return and every dielectric visit.
    const owner = room.rectangles.length + room.solids.length + hit.rounded;
    const after = settled.read(hit.end, hit.normal, owner);
    const upper = body.color.map((rho, c) =>
      Math.min(times(rho, peak[c], 1), plus(base[1][c], times(rho, after[c], 1), 1)),
    );
    return [base[0], upper];
  }

  function exteriorInput(hit, d, cos) {
    const outside = sight(hit.end, d);
    if (!outside) return;
    if (outside.escape) return { kind: 'escape', incident: [zero(), zero()], bounds: [zero(), zero()] };
    // Exterior emission and diffuse reset are unpolarized. A previous
    // interior reflection can retain polarization, so its two gains stay separate.
    const R = pane.law.range(cos);
    const T = [Math.max(0, add(I(1), I(-R[1]))[0]), Math.min(1, add(I(1), I(-R[0]))[1])];
    const scale = (v, e) => v.map((x, c) => times(times(x, tint[c], e), T[e], e));
    if (outside.rounded !== undefined) {
      const material = diffuser(outside);
      if (!material) return;
      const lower = exterior.transmittedAt(hit.end.map(I), neg(d).map(I), false)[0];
      const direct = scale(material[0], 0);
      return {
        kind: 'diffuser',
        rounded: outside.rounded,
        incident: material,
        bounds: [lower.map((v, c) => Math.max(v, direct[c])), scale(material[1], 1)],
      };
    }
    if (!lamps.has(outside.id)) return;
    const light = outside.side === 1 ? lamps.get(outside.id) : zero();
    return {
      kind: 'emitter',
      id: outside.id,
      incident: [light, light],
      bounds: [scale(light, 0), scale(light, 1)],
    };
  }
  function read(start, d, hit) {
    if (!hit) return;
    if (hit.escape) {
      const value = observe(start, d, hit, [zero(), zero()]);
      if (value) return { ...value, escape: true };
      return;
    }
    const { id, side, end, u, v, normal } = hit;
    if (hit.rounded !== undefined) {
      const bounds = diffuser(hit);
      const value = bounds && observe(start, d, hit, bounds);
      if (value) return { ...value, rounded: hit.rounded };
      return;
    }
    if (hit.solid !== undefined) {
      const bounds = solid?.readContact(hit.face, end, neg(d));
      const value = bounds && observe(start, d, hit, bounds);
      if (value) return { ...value, solid: hit.solid, face: hit.face };
      return;
    }
    if (hit.sphere !== undefined) {
      const bounds = sphere?.(hit.offset, neg(d));
      const value = bounds && observe(start, d, hit, bounds);
      if (value) return { ...value, sphere: hit.sphere, residual: true };
      return;
    }
    const surface = field.surface(id, side);
    if (surface) return observe(start, d, hit, surface.readUV(u, v, neg(d))?.bounds);
    if (lamps.has(id)) {
      const L = side === 1 ? lamps.get(id) : zero();
      return observe(start, d, hit, [L, L]);
    }
    if (id !== mirror && id !== pane.aperture) return;
    const inward = id === mirror || BigInt(pane.inward) * d[pane.axis].n < 0n;
    const back = reflected(d, normal);
    const intoRoom = inward ? back : d;
    const prior = read(end, intoRoom, sight(end, intoRoom));
    // The room maximum principle applies in air, including after arbitrary
    // visits to both dielectrics. Expose every use of this unresolved range.
    const incident = prior?.bounds ?? [zero(), peak];
    const residual = !prior || !!prior.residual;
    let terminal, through, exteriorReflection, exchange;
    if (id === mirror) {
      terminal = incident.map((row, e) => row.map((x, c) => times(x, silver[c], e)));
    } else {
      const h = mul(I(inward ? -pane.inward : pane.inward), I(d[pane.axis]));
      const length = sqrt(I(dotQ(d, d)));
      const mu = length[0] > 0 ? div(h, length) : [0, 1];
      const cos = [Math.max(0, mu[0]), Math.min(1, mu[1])];
      const outside = exteriorInput(hit, inward ? d : back, cos);
      if (!outside) return;
      const { incident: external, ...transmitted } = outside;
      exchange = plateExchange(pane.law.polarRanges(cos), tint, peak, incident, external);
      const minimum = pane.law.range(cos, true)[0];
      exchange.inward[0] = exchange.inward[0].map((x, c) =>
        Math.max(x, plus(times(incident[0][c], minimum, 0), transmitted.bounds[0][c], 0)),
      );
      terminal = inward ? exchange.inward : exchange.outward;
      if (inward) through = transmitted;
      else exteriorReflection = outside.kind;
    }
    const value = observe(start, d, hit, terminal);
    if (value)
      return { ...value, residual, exchange, exteriorReflection, through: through ?? prior?.through };
  }
  read.sphereResponse = sphere;
  return read;
}

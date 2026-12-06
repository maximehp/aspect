// Signed power supplied to one unchanged passive interior by a translated
// finite black emitter. The six support faces are physical integration
// domains. They never represent samples of the interior illumination.
import { exact, addQ, subQ, mulQ, divQ, absQ, crossQ, dotQ } from '../authored-scalar.js';
import { interval as I, add, mul, div, sqrt, pi } from '../elementary-interval.js';
import { coversTerminal, nestedTerminals } from './exterior-source-layers.js';
import { sheetChart } from '../sheet-geometry.js';
import { obstacleBoxes } from './clear-air-volume.js';
import { passiveMaterialCollection } from './enclosed-air-supply.js';
import { sweepPower, sweepRay } from './emitter-sweep.js';
import { roundedMotion } from './rounded-motion.js';
import { shutterTime } from './shutter-time.js';
import { finitePupilMeasure } from './finite-pupil-measure.js';

const dims = [0, 1, 2],
  zero = [0, 0, 0];
const vector = (p) => Array.isArray(p) && p.length === 3 && p.every(Number.isFinite);
const neg = (v) => [-v[1], -v[0]];
const sub = (a, b) => add(a, neg(b));
const dot = (a, b) => dims.reduce((s, j) => add(s, mul(a[j], b[j])), I(0));
const span = (boxes) =>
  dims.map((j) => [Math.min(...boxes.map((b) => b[j][0])), Math.max(...boxes.map((b) => b[j][1]))]);
const disjoint = (a, b) => dims.some((j) => a[j][1] < b[j][0] || b[j][1] < a[j][0]);
const deltaQ = (a, b) => a.map((v, j) => subQ(v, b[j]));
const sameQ = (a, b) => a.every((v, j) => v.n === b[j].n && v.d === b[j].d);
const productUpper = (a, b) => (a && b ? mul(I(a), I(b))[1] : 0);
const sumUpper = (a, b) => (a && b ? add(I(a), I(b))[1] : a || b);

function terminal(r) {
  const m = r.material ?? { kind: 'diffuse', color: r.color };
  const e = r.emission?.[0];
  return (
    m.kind === 'diffuse' &&
    vector(m.color) &&
    m.color.every((v) => v === 0) &&
    r.emission?.length === 1 &&
    vector(e.rgb) &&
    e.rgb.every((v) => v >= 0) &&
    vector(e.powers) &&
    e.powers.every((v) => v === 0)
  );
}
function emitterFrame(s) {
  const { center, axisU, axisV } = sheetChart(s);
  const N = crossQ(axisU, axisV),
    den = dotQ(N, N);
  if (!den.n) return;
  const rows = [crossQ(axisV, N), crossQ(N, axisU)].map((row) => row.map((v) => divQ(v, den)));
  const radius = dims.map((j) => addQ(absQ(axisU[j]), absQ(axisV[j])));
  const box = dims.map((j) => [I(subQ(center[j], radius[j]))[0], I(addQ(center[j], radius[j]))[1]]);
  const jacobian = sqrt(I(den));
  return {
    center,
    axisU,
    axisV,
    axisU,
    axisV,
    N,
    rows,
    box,
    jacobian,
    origin: center.map(I),
    normal: N.map(I),
    dual: rows.map((r) => r.map(I)),
    rgb: s.emission[0].rgb,
  };
}

function stationaryBounds(room, exterior) {
  const obstacles = obstacleBoxes({
    ...room,
    rectangles: room.rectangles.filter((_, i) => !exterior.has(i)),
  });
  if (!obstacles) return;
  for (const m of room.media ?? [])
    obstacles.push(
      dims.map((j) => [sub(I(m.center[j]), I(m.half[j]))[0], add(I(m.center[j]), I(m.half[j]))[1]]),
    );
  if (!obstacles.length) return;
  return span(obstacles);
}
function enclose(box) {
  box = box.map((b) => [...b]);
  // Any strict enclosing surface works. A physical clearance also lets a
  // first-flight reference launch outside every material on a support face.
  const width = Math.max(...box.map(([l, h]) => h - l));
  if (!(width > 0) || !Number.isFinite(width)) return;
  const pad = I(width * 2 ** -20);
  for (const b of box) {
    b[0] = sub(I(b[0]), pad)[0];
    b[1] = add(I(b[1]), pad)[1];
  }
  return Object.freeze(box.map(Object.freeze));
}
function controlFaces(staticBox, exterior) {
  let box = enclose(staticBox);
  if (!box) return;
  for (;;) {
    const inside = [...exterior].filter(([, s]) => !disjoint(s.box, box));
    if (!inside.length) break;
    for (const [id] of inside) exterior.delete(id);
    if (!exterior.size) return;
    box = enclose(span([box, ...inside.map(([, s]) => s.box)]));
    if (!box) return;
  }
  const faces = dims.flatMap((axis) =>
    [-1, 1].map((sign) => {
      const b = box.map((v, j) => (j === axis ? I(v[Number(sign > 0)]) : v));
      const [u, v] = dims.filter((k) => k !== axis).map((k) => sub(I(b[k][1]), I(b[k][0])));
      return { axis, sign, box: b, area: mul(u, v)[1] };
    }),
  );
  return { box, faces };
}

// Project the second sheet onto the first along lines through a variable
// face point p. In native coordinates its image is h+(1-e)[-1,1]^2.
// Use the authored translation directly so that small motions retain scale.
function exclusive(face, first, second, shift, normalShift) {
  const p = face.box,
    k = face.axis;
  const reach = k === undefined ? undefined : sub(first.box[k], p[k]);
  const front = !reach ? Infinity : face.sign > 0 ? reach[1] : -reach[0];
  if (front <= 0) return { measure: 0, emitting: false };
  const rel = p.map((b, j) => sub(b, I(second.center[j])));
  const z1 = dot(second.normal, rel);
  const z0 = add(z1, normalShift);
  let native = 4;
  if ((z1[0] > 0 && z0[0] > 0) || (z1[1] < 0 && z0[1] < 0)) {
    // e = (N.delta)/(N.(second-p)).
    const e = z1[1] < 0 ? div(normalShift, neg(z1)) : neg(div(normalShift, z1));
    const widths = first.dual.map((row) => {
      const h = add(dot(row, shift), mul(e, dot(row, rel)));
      return Math.min(2, sumUpper(Math.max(0, add(e, h)[1]), Math.max(0, sub(e, h)[1])));
    });
    const [u, v] = widths;
    native = Math.min(4, add(mul(I(2), I(u)), mul(sub(I(2), I(u)), I(v)))[1]);
  }
  // The angular Jacobian is |N.(p-c)| / r^3 with native area du dv.
  // A second cosine projects to the collecting support face.
  const r2 = dims.reduce((s, j) => {
    const gap = Math.max(0, sub(I(p[j][0]), I(first.box[j][1]))[0], sub(I(first.box[j][0]), I(p[j][1]))[0]);
    return add(s, mul(I(gap), I(gap)));
  }, I(0));
  let angle = reach ? pi[1] : productUpper(2, pi[1]);
  if (r2[0] > 0) {
    const r = sqrt(r2),
      cosine = reach ? Math.min(1, div(I(front), r)[1]) : 1;
    const projected = Math.min(first.jacobian[1], div(I(Math.max(-z0[0], z0[1])), r)[1]);
    angle = Math.min(angle, div(mul(mul(I(native), I(projected)), I(cosine)), r2)[1]);
  }
  return { measure: productUpper(face.area, angle), emitting: z0[1] > 0 };
}

function hit(frame, p, d) {
  const dn = dotQ(frame.N, d);
  if (!dn.n) return;
  const rel = deltaQ(frame.center, p),
    t = divQ(dotQ(frame.N, rel), dn);
  if (
    t.n <= 0n ||
    frame.rows.some((row) => {
      const uv = subQ(mulQ(t, dotQ(row, d)), dotQ(row, rel));
      return absQ(uv).n > uv.d;
    })
  )
    return;
  return { t, rgb: dn.n < 0n ? frame.rgb : zero };
}
// Most directions are separated from every physical edge. Use outward
// arithmetic there, with exact chart predicates for ambiguous edges and depth.
function terminalRead(frames, p, d) {
  const point = p.map(I),
    direction = d.map(I);
  let best,
    ambiguous = false;
  for (const frame of frames) {
    const dn = dot(frame.normal, direction);
    if (!dn.every(Number.isFinite) || (dn[0] <= 0 && dn[1] >= 0)) {
      ambiguous = true;
      break;
    }
    const rel = frame.origin.map((x, j) => sub(x, point[j]));
    const height = dot(frame.normal, rel);
    const t = dn[0] > 0 ? div(height, dn) : div(neg(height), neg(dn));
    if (!t.every(Number.isFinite)) {
      ambiguous = true;
      break;
    }
    if (t[1] <= 0 || (best && t[0] > best.t[1])) continue;
    const coords = frame.dual.map((row) => sub(mul(t, dot(row, direction)), dot(row, rel)));
    if (coords.some((range) => !range.every(Number.isFinite))) {
      ambiguous = true;
      break;
    }
    if (coords.some(([lo, hi]) => lo > 1 || hi < -1)) continue;
    if (t[0] <= 0 || coords.some(([lo, hi]) => lo < -1 || hi > 1) || (best && t[1] >= best.t[0])) {
      ambiguous = true;
      break;
    }
    best = { t, rgb: dn[1] < 0 ? frame.rgb : zero };
  }
  if (!ambiguous) return best?.rgb ?? zero;
  const x = p.map(exact),
    w = d.map(exact);
  let exactHit;
  for (const s of frames) exactHit = nearer(hit(s, x, w), exactHit);
  return exactHit?.rgb ?? zero;
}
const nearer = (a, b) => (a && (!b || a.t.n * b.t.d < b.t.n * a.t.d) ? a : b);

// Positive backward propagation between angular redistributions has total
// mass at most one (reduced radiance inside glass). At each eligible reset
// some mass terminates directly on the exterior changed footprint. Once one
// such reset has occurred, every order of later transport is included.
function redistributionLaws(room, primitives) {
  const laws = [],
    seen = new Set();
  let bent = false;
  function record(rho, density) {
    const key = [...rho, density].join(',');
    if (!seen.has(key)) {
      seen.add(key);
      laws.push({ rho, density });
    }
  }
  for (const { m } of primitives().shapes) {
    if (m.kind === 'diffuse') record(m.color, 1);
    else if (m.kind === 'glossy') {
      // cos(i)/(cos(i)+sqrt(alpha²+(1-alpha²)cos²(i))) <= 1/2.
      // D*pi <= 1/alpha² and the outgoing Smith denominator >= alpha.
      const a = I(m.roughness),
        density = div(I(0.5), mul(a, mul(a, a)));
      if (!(density[0] > 0) || !Number.isFinite(density[1])) return;
      record(m.reflectance, density[1]);
    } else if (
      m.kind === 'dielectric' ||
      (m.kind === 'thinGlass' && m.ior !== 1) ||
      (m.kind === 'mirror' && m.reflectance.some(Boolean))
    )
      bent = true;
  }
  for (const m of room.media ?? [])
    record(
      dims.map((k) => {
        const s = m.scattering?.[k] ?? 0,
          a = m.absorption?.[k] ?? 0;
        return !s ? 0 : !a ? 1 : Math.min(1, div(I(s), add(I(a), I(s)))[1]);
      }),
      0.25,
    );
  return { laws, bent };
}
function settledStraight(unitDrive, peak, laws) {
  return dims.map((k) => {
    if (!peak[k] || !unitDrive[k]) return 0;
    let cap = 0;
    for (const { rho, density } of laws) {
      if (!rho[k]) continue;
      const source = Math.min(
        productUpper(rho[k], peak[k]),
        productUpper(productUpper(rho[k], density), div(I(unitDrive[k]), pi)[1]),
      );
      // If the true terminal reward is x, at least x/peak of the
      // scattering row was spent on it. The resulting ratio increases in x.
      const loss = add(sub(I(1), I(rho[k])), div(I(source), I(peak[k])))[0];
      const bound = source && loss > 0 ? div(I(source), I(loss))[1] : peak[k];
      cap = Math.max(cap, Math.min(peak[k], bound));
    }
    return cap;
  });
}

// Material support and passivity use the same authored scene as the ordinary
// field. Only terminal sheets strictly exterior to the common box may move.
export function prepareExteriorMotion(room, primitives, passive, shared = {}) {
  if (room.lampRGB?.some((x) => x !== 0)) return;
  const field = new Map();
  for (const [id, r] of room.rectangles.entries())
    if (terminal(r)) {
      const frame = emitterFrame(r);
      if (!frame) return;
      field.set(id, frame);
    }
  if (!field.size) return;
  if (!shared.fixed) {
    if (!passive()) return;
    const box = stationaryBounds(room, field);
    if (!box) return;
    shared.fixed = {
      box,
      resets: redistributionLaws(room, primitives),
      materials: primitives().shapes.map((s) => s.m),
    };
  }
  const { box, resets, materials } = shared.fixed;
  const control = controlFaces(box, field);
  if (!control) return;
  function outward(p, d) {
    return (
      vector(p) &&
      vector(d) &&
      dims.every((j) => p[j] >= control.box[j][0] && p[j] <= control.box[j][1]) &&
      control.faces.some((f) => p[f.axis] === f.box[f.axis][0] && d[f.axis] * f.sign > 0)
    );
  }
  const boundaries = [...field.values()];
  function between(id, fromCenter, toCenter) {
    const shape = room.rectangles[id];
    if (!field.has(id) || !vector(fromCenter) || !vector(toCenter)) return;
    const at = (c) =>
      c.every((v, k) => v === shape.center[k]) ? field.get(id) : emitterFrame({ ...shape, center: c });
    const a = at(fromCenter),
      b = at(toCenter);
    if (!a || !b || !sameQ(a.axisU, b.axisU) || !sameQ(a.axisV, b.axisV)) return;
    const swept = span([a.box, b.box]),
      others = [...field].filter(([i]) => i !== id).map(([, s]) => s);
    if (!disjoint(swept, control.box) || others.some((s) => !disjoint(swept, s.box))) return;
    const backdrop =
      others.length === 1 &&
      coversTerminal(control.box, a, others[0]) &&
      coversTerminal(control.box, b, others[0])
        ? others[0]
        : undefined;
    const contrast =
      backdrop &&
      dims.map((k) => {
        const x = a.rgb[k],
          y = backdrop.rgb[k];
        return x === y ? 0 : x > y ? sub(I(x), I(y))[1] : -sub(I(y), I(x))[1];
      });
    const background = dims.map((k) => Math.max(0, ...others.map((s) => s.rgb[k])));
    const shift = deltaQ(b.center, a.center),
      moved = shift.some((q) => q.n);
    const v = shift.map(I),
      nv = v.map(neg),
      d = I(dotQ(a.N, shift));
    const gained = [0, 0, 0],
      lost = [0, 0, 0];
    function deposit(face, plus, minus) {
      const old = exclusive(face, a, b, v, d),
        now = exclusive(face, b, a, nv, neg(d));
      for (const k of dims) {
        if (contrast) {
          const amount = Math.abs(contrast[k]);
          const rise = contrast[k] > 0 ? now : old,
            fall = contrast[k] > 0 ? old : now;
          plus[k] = sumUpper(plus[k], productUpper(rise.measure, amount));
          minus[k] = sumUpper(minus[k], productUpper(fall.measure, amount));
        } else {
          const oldLight = old.emitting ? a.rgb[k] : 0,
            newLight = now.emitting ? b.rgb[k] : 0;
          plus[k] = sumUpper(
            plus[k],
            sumUpper(productUpper(old.measure, background[k]), productUpper(now.measure, newLight)),
          );
          minus[k] = sumUpper(
            minus[k],
            sumUpper(productUpper(old.measure, oldLight), productUpper(now.measure, background[k])),
          );
        }
      }
    }
    if (moved) for (const face of control.faces) deposit(face, gained, lost);
    // Coverage at both extremes implies coverage throughout by the
    // same multi-affine perspective inequalities used by coversTerminal.
    const rate = sweepPower(a, shift, control.faces, contrast, background);
    if (rate)
      for (const c of dims) {
        gained[c] = Math.min(gained[c], rate.gained[c]);
        lost[c] = Math.min(lost[c], rate.lost[c]);
      }
    let afterStraightReset;
    if (resets) {
      const plus = [0, 0, 0],
        minus = [0, 0, 0];
      if (moved) deposit({ box: control.box, area: 1 }, plus, minus);
      const peak = contrast ? contrast.map(Math.abs) : dims.map((k) => Math.max(a.rgb[k], background[k]));
      afterStraightReset = {
        gained: settledStraight(plus, peak, resets.laws),
        lost: settledStraight(minus, peak, resets.laws),
        completeRedistributed: !resets.bent,
      };
    }
    if (![...gained, ...lost].every(Number.isFinite)) return;
    const beforeFrames = [a, ...others],
      afterFrames = [b, ...others];
    function readSweep(p, d, restrict) {
      let background;
      const point = p.map(exact),
        direction = d.map(exact);
      for (const s of others) background = nearer(hit(s, point, direction), background);
      return sweepRay(a, shift, background, p, d, restrict);
    }
    return {
      box: control.box,
      gained,
      lost,
      afterStraightReset,
      sweep: {
        rate,
        peak: moved
          ? (contrast?.map(Math.abs) ?? dims.map((k) => Math.max(a.rgb[k], background[k])))
          : [...zero],
        directThroughShutters(edits = []) {
          const terminals = new Map([...field].map(([i, s]) => [i, i === id ? swept : s.box]));
          const velocity = shift.map(I);
          const corners = (t) =>
            [-1, 1].flatMap((u) =>
              [-1, 1].map((v) =>
                a.center.map((x, j) =>
                  addQ(
                    addQ(x, mulQ(t, shift[j])),
                    addQ(mulQ(exact(u), a.axisU[j]), mulQ(exact(v), a.axisV[j])),
                  ),
                ),
              ),
            );
          return shutterTime(
            room,
            terminals,
            edits,
            { id, corners, normal: a.normal, rgb: a.rgb, velocity },
            readSweep,
            (p, d, t) => {
              const moving = {
                ...a,
                origin: a.origin.map((x, j) => add(x, mul(I(t), velocity[j]))),
                get center() {
                  return a.center.map((x, j) => addQ(x, mulQ(exact(t), shift[j])));
                },
              };
              return [...terminalRead([moving, ...others], p, d)];
            },
          );
        },
        ray(p, d) {
          if (!outward(p, d)) return;
          return readSweep(p, d);
        },
        atMaterial(index) {
          if (!rate || !Number.isInteger(index) || field.has(index)) return;
          const plus = passiveMaterialCollection(materials[index], rate.gained),
            minus = passiveMaterialCollection(materials[index], rate.lost);
          if (plus && minus) return { gained: plus, lost: minus };
        },
      },
      // p on a support face, d pointing outward toward the terminal field.
      radiance(p, d) {
        if (!outward(p, d)) return;
        if (!moved) return [...zero];
        const before = terminalRead(beforeFrames, p, d),
          after = terminalRead(afterFrames, p, d);
        return after.map((x, k) => x - before[k]);
      },
      atMaterial(index) {
        if (!Number.isInteger(index) || field.has(index)) return;
        const material = materials[index];
        const plus = passiveMaterialCollection(material, gained),
          minus = passiveMaterialCollection(material, lost);
        if (plus && minus) return { gained: plus, lost: minus };
      },
    };
  }
  let layers, moving;
  function prepareMoving() {
    if (
      room.rectangles.some((r) => r.emission && !terminal(r)) ||
      [...(room.solids ?? []), ...(room.roundedBoxes ?? []), ...(room.media ?? [])].some((r) => r.emission)
    )
      return;
    const boxes = obstacleBoxes(room);
    if (!boxes) return;
    // Every first disagreement must spend a photon entering this
    // enclosure. The positive histories after it share that budget.
    const lamps = room.rectangles.flatMap((r, id) => {
      if (!r.emission) return [];
      const frame = field.get(id);
      if (!frame) return [{ id, rgb: r.emission[0].rgb, entry: Infinity }];
      const area = productUpper(4, frame.jacobian[1]);
      const pupil = { ...frame, area, unit: frame.normal.map((x) => div(x, frame.jacobian)) };
      const entry = control.faces.reduce((v, f) => {
        const normal = dims.map((j) => I(j === f.axis ? f.sign : 0));
        const fraction = finitePupilMeasure(pupil, f.box, normal);
        return sumUpper(v, productUpper(f.area, productUpper(pi[1], fraction)));
      }, 0);
      return [{ id, rgb: frame.rgb, entry: Math.min(entry, productUpper(pi[1], area)) }];
    });
    return (index, to) => roundedMotion(room, index, to, boxes, lamps, control.box);
  }
  return {
    box: control.box,
    faces: control.faces.length,
    emitters: field.size,
    between,
    rounded(index, to) {
      if (moving === undefined) moving = prepareMoving() ?? null;
      return moving?.(index, to);
    },
    incident(p, d, emitter) {
      if (!outward(p, d) || (emitter !== undefined && !field.has(emitter))) return;
      return [...terminalRead(emitter === undefined ? boundaries : [field.get(emitter)], p, d)];
    },
    get nestedTerminals() {
      if (layers === undefined) layers = nestedTerminals(control.box, field) ?? null;
      return layers;
    },
  };
}

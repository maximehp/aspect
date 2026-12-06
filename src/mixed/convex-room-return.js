// Repeated exchange between one convex material and the other room
// participants. Count the energy of a physical first arrival only once.
import { exact, addQ, subQ, mulQ, absQ, divQ, dotQ, crossQ } from '../authored-scalar.js';
import { interval as I, add, mul, div, sqrt, beerEnclosure, pi } from '../elementary-interval.js';
import { plateReflector } from './pane-room-return.js';
import { extinctionBudget } from './axial-escape.js';
import { sheetChart } from '../sheet-geometry.js';
import { obstacleBoxes } from './clear-air-volume.js';
import { clearBoxFlight } from './convex-flight-clearance.js';
import { prepareConvexMatteBacking } from './convex-matte-backing.js';
import { sealedMatteRegions } from './sealed-matte-region.js';
import { ggxDirectionalMeasure } from './ggx-directional-measure.js';
const axes = [0, 1, 2],
  one = I(1),
  zero = I(0);
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const dot = (a, b) => a.reduce((s, v, j) => add(s, mul(v, b[j])), zero);
const square = (a) => {
  const x = [Math.max(0, a[0], -a[1]), Math.max(-a[0], a[1])];
  return mul(x, x);
};
const norm = (v) => sqrt(v.reduce((s, q) => add(s, square(q)), zero));
const distance = (p, q) => norm(p.map((v, j) => sub(v, q[j])));
const unit = (x) => Math.min(1, Math.max(0, x)),
  times = (a, b) => (a && b ? mul(I(a), I(b))[1] : 0);
const mix = (q, r) => unit(add(I(q), mul(sub(one, I(q)), I(r)))[1]);
const spectrum = (s) => s?.length === 3 && s.every((v) => Number.isFinite(v) && v >= 0);
const passive = (s) => spectrum(s) && s.every((v) => v <= 1);
function envelope(solid) {
  const vertices = solid.vertices.map((p) => p.map(exact));
  const centre = axes.map((j) =>
    divQ(
      vertices.reduce((v, p) => addQ(v, p[j]), exact(0)),
      exact(vertices.length),
    ),
  );
  const radius = Math.max(
    ...vertices.map(
      (p) =>
        sqrt(
          I(
            dotQ(
              p.map((q, j) => subQ(q, centre[j])),
              p.map((q, j) => subQ(q, centre[j])),
            ),
          ),
        )[1],
    ),
  );
  return { vertices: vertices.map((p) => p.map(I)), centre: centre.map(I), radius };
}
export function convexSphereExchange(solid, ball) {
  const glass = ball.material;
  if (
    glass?.kind !== 'dielectric' ||
    !Number.isFinite(glass.ior) ||
    glass.ior < 1 ||
    !spectrum(glass.absorption) ||
    glass.scattering?.some(Boolean) ||
    ball.emission ||
    glass.emission ||
    !(ball.radius > 0) ||
    !ball.halfSize.every((v) => v === ball.radius)
  )
    return;
  const domain = envelope(solid),
    centre = ball.center.map(I),
    r = I(ball.radius),
    eta = I(glass.ior);
  const D = distance(domain.centre, centre),
    span = add(I(domain.radius), r),
    gap = sub(D, span);
  if (gap[0] <= 0) return;
  const sin = div(span, D),
    inv = div(one, eta),
    critical = sqrt(sub(one, square(inv)));
  const noFirstChord = sin[1] < inv[0],
    separated = sin[1] < critical[0];
  // Both rays at an exterior reflection see the same finite convex body.
  const side = div(I(domain.radius), sub(D, r));
  const mu = sqrt(sub(one, square(side)));
  // The s eigenvalue dominates p at an external interface and decreases
  // with the exterior cosine. Use their common normal value for the axis.
  function reflectance(c) {
    if (glass.ior === 1) return zero;
    const y = sqrt(add(square(c), sub(square(eta), one)));
    return square(div(sub(y, c), add(y, c)));
  }
  const front = unit(reflectance(I(mu[0]))[1]),
    normalR = reflectance(one);
  const chord = mul(mul(I(2), r), critical);
  const twice = mul(I(2), r);
  const axial = [],
    returned = [];
  for (const s of glass.absorption) {
    const a = beerEnclosure(mul(I(s), twice)[1]),
      b = beerEnclosure(Math.max(0, mul(I(s), twice)[0]));
    const B = [a[0], b[1]],
      rb2 = square(mul(normalR, B));
    axial.push(add(normalR, div(mul(square(sub(one, normalR)), mul(normalR, square(B))), sub(one, rb2))));
    if (glass.ior === 1) {
      returned.push(0);
      continue;
    }
    if (!noFirstChord) {
      returned.push(1);
      continue;
    }
    const survival = beerEnclosure(Math.max(0, mul(I(s), chord)[0]))[1];
    // If consecutive exits cannot both hit the domain, the geometric
    // sum from the second chord has maximum B²(3-2 sqrt(2)). Otherwise
    // its maximum is B²/4. Exterior reflection has the SAME Fresnel r.
    const maximum = separated ? sub(I(3), mul(I(2), sqrt(I(2))))[1] : 0.25;
    const late = times(times(survival, survival), maximum);
    const near = separated ? div(I(2 * front), add(one, I(front)))[1] : mix(front, front);
    returned.push(unit(Math.max(near, late)));
  }
  return {
    domain,
    centre,
    radius: ball.radius,
    gap: gap[0],
    sin: sin[1],
    noFirstChord,
    separated,
    front,
    axial,
    returned,
  };
}
// Each even chord family has a whole accepted cone on a finite wax face.
// Its solid angle falls no faster than (m+1)^-2. Jensen on the geometric
// distribution integrates every even return without constructing exits.
function illuminatedReturn(body, transmit, sphere, glass, room, index, sigma, all) {
  const waxId = room.rectangles.length + index;
  const ballId = room.rectangles.length + room.solids.length + room.roundedBoxes.indexOf(glass);
  const blocks = all.filter((_, i) => i !== waxId && i !== ballId),
    rows = [];
  const gain = [0, 0, 0],
    normalGain = [0, 0, 0],
    incident = [0, 0, 0];
  const R = I(sphere.radius),
    eta = I(glass.material.ior);
  for (const [i, f] of body.faces.entries()) {
    const chart = f.chart;
    if (!chart) continue;
    const centre = chart.center,
      patch = centre.map((q, j) =>
        add(q, add(mul([-0.5, 0.5], chart.basis[0][j]), mul([-0.5, 0.5], chart.basis[1][j]))),
      );
    const H = dot(
      f.normal,
      sphere.centre.map((v, j) => sub(v, centre[j])),
    );
    if (H[0] <= sphere.radius) continue;
    const direction = patch.map((q, j) => sub(q, sphere.centre[j])),
      D = norm(direction);
    if (D[0] <= sphere.radius) continue;
    const mu = unit(div(H, D)[0]),
      rim = Math.min(...chart.dual.map((v) => div(I(0.25), norm(v))[0]));
    const a = Math.max(
      0,
      Math.min(div(I(mu), I(10))[0], div(mul(I(rim), I(mu)), mul(I(2), add(R, mul(I(5), D))))[0]),
    );
    if (!a) continue;
    const axial = direction.map((q) => div(q, D)),
      tilt = mul(I(4), I(a))[1];
    const cap = axial.map((q, j) => add(sphere.centre[j], mul(R, add(q, [-tilt, tilt]))));
    const faceBox = axes.map((j) => [
      Math.min(...f.points.map((p) => I(p[j])[0])),
      Math.max(...f.points.map((p) => I(p[j])[1])),
    ]);
    if (!clearBoxFlight(faceBox, cap, blocks)) continue;
    const cos = sub(one, mul(I(0.5), square(I(a))));
    const lo = div(sub(mul(eta, cos), one), add(eta, one))[0];
    const rMin = lo > 0 ? square(I(lo))[0] : 0;
    if (!rMin) continue;
    const y = sqrt(add(square(cos), sub(square(eta), one)));
    const rMax = unit(square(div(sub(y, cos), add(y, cos)))[1]);
    const sine = mul(I(a), sub(one, div(square(I(a)), I(6))));
    const omega = mul(pi, square(div(mul(R, sine), D)));
    const pupil = mul(chart.jacobian, mul(omega, I(mu / 2)));
    const Twax = I(transmit(mu / 2)),
      Dair = norm(faceBox.map((v, j) => sub(v, cap[j])));
    const kernel = [],
      allEven = [];
    for (const c of axes) {
      const B = I(beerEnclosure(mul(mul(I(2), R), I(glass.material.absorption[c]))[1])[0]);
      const q = square(mul(I(rMin), B));
      const even = div(
        mul(mul(square(sub(one, I(rMax))), mul(I(rMin), square(B))), sub(one, q)),
        square(sub(I(2), q)),
      );
      const air = beerEnclosure(mul(mul(I(2), Dair), sigma[c])[1]);
      const K = mul(pupil, mul(I(air[0]), add(I(rMin), even)));
      normalGain[c] = Math.max(0, add(I(normalGain[c]), K)[0]);
      const hit = (depth) => sub(one, beerEnclosure(Math.max(0, mul(body.sigma[c], I(depth))[0])));
      const source = mul(Twax, hit(chart.depth / 2));
      const arrival = mul(K, source);
      const redistribution = mul(arrival, mul(Twax, mul(body.albedo[c], hit(chart.depth / 4))));
      incident[c] = Math.max(0, add(I(incident[c]), arrival)[0]);
      gain[c] = Math.max(0, add(I(gain[c]), redistribution)[0]);
      kernel.push(redistribution[0]);
      allEven.push(even[0]);
    }
    rows.push({ face: i, a, mu, rim, rMin, rMax, kernel, allEven });
  }
  const unitSupply = body.scatteredSupply([1, 1, 1]);
  const loop = gain.map((v, c) => Math.max(0, mul(I(v), I(unitSupply[c]))[0]));
  return (floor) => ({
    rows, uniformEmitter: normalGain, loop,
    incident: incident.map((v, c) => Math.max(0, mul(I(v), I(floor[c]))[0])),
    redistributed: gain.map((v, c) => Math.max(0, mul(I(v), I(floor[c]))[0])),
    added: loop.map((v, c) => v > 0 && v < 1 ? Math.max(0, div(mul(I(floor[c]), I(v)), sub(one, I(v)))[0]) : 0),
  });
}
const lowerSum = (a, b) => (a && b ? Math.max(0, add(I(a), I(b))[0]) : a || b);
function materialDomains(room, sealed) {
  const surfaces = new Map();
  function surfaceDomain(id, side) {
    const key = 2 * id + Number(side > 0);
    if (surfaces.has(key)) return surfaces.get(key);
    const sheet = room.rectangles[id],
      chart = sheetChart(sheet);
    const raw = crossQ(chart.axisU, chart.axisV),
      len = sqrt(I(dotQ(raw, raw)));
    const n = raw.map((q) => mul(I(side), div(I(q), len)));
    const law =
      sheet.material?.kind === 'glossy' ? ggxDirectionalMeasure(sheet.material.roughness) : undefined;
    const color = (law ? sheet.material.reflectance : (sheet.material?.color ?? sheet.color)).slice();
    const k = raw.findIndex((q) => q.n);
    const enclosed =
      raw.filter((q) => q.n).length === 1 &&
      sealed(
        k,
        raw[k].n > 0n ? side : -side,
        chart.center.map((q, j) => {
          const r = addQ(absQ(chart.axisU[j]), absQ(chart.axisV[j]));
          return [subQ(q, r), addQ(q, r)];
        }),
      );
    const domain = { chart, raw, n, law, color, enclosed };
    surfaces.set(key, domain);
    return domain;
  }
  return surfaceDomain;
}
function roomEmission(room) {
  return axes.map((c) =>
    Math.max(0, ...room.rectangles.flatMap((r) => r.emission?.map((e) => e.rgb[c]) ?? [])),
  );
}
function bindMaterialSides(
  room,
  surfaceDomain,
  { settled, backing = [], floor, emission = roomEmission(room) } = {},
) {
  return (prior, id, side) => {
    if (!prior) return;
    const { chart, raw, n, law, color, enclosed } = surfaceDomain(id, side);
    const donors = backing.filter((b) => b.id === id && b.side === side);
    let ceiling;
    function readUV(u, v, wo, audit) { return materialRead(u,v,wo,audit); }
    function materialRead(u, v, wo, audit, tagged) {
      if (audit && prior.explainUV) audit.beforeBodies = prior.explainUV(u, v, wo);
      const prev = audit?.beforeBodies?.value ?? prior.readUV(u, v, wo);
      if (!prev) return;
      if (BigInt(side) * dotQ(raw, wo.map(exact)).n <= 0n)
        return {
          bounds: [
            [0, 0, 0],
            [0, 0, 0],
          ],
          fromWax: [0, 0, 0],
        };
      const cell = axes.map((j) =>
        I(addQ(chart.center[j], addQ(mulQ(exact(u), chart.axisU[j]), mulQ(exact(v), chart.axisV[j])))),
      );
      if (enclosed && enclosed.contains(cell))
        return {
          bounds: [
            [0, 0, 0],
            [0, 0, 0],
          ],
          fromWax: [0, 0, 0],
        };
      const arrival = settled?.onward.onSurface(id, side, u, v);
      if (settled && !arrival) return;
      const ratio = law ? law.ratio(n, law.direction(wo))[0] : 1;
      const local = donors.map((b) => b.surface(cell, floor));
      const fromWax = arrival
        ? axes.map((c) =>
            Math.max(0, mul(I(arrival[0][c]), mul(I(color[c]), I(ratio)))[0], ...local.map((row) => row[c])),
          )
        : [0, 0, 0];
      const low = prev.bounds[0].map((v, c) => lowerSum(v, fromWax[c]));
      const after = tagged ? tagged.upper(cell) : prior.afterDielectric?.(cell, wo, audit);
      if (tagged && !after) return;
      ceiling ??= prior.settledCeiling?.();
      const upper = color.map((v, c) =>
        Math.min(
          times(v, emission[c]),
          ceiling?.[c] ?? Infinity,
          after ? add(I(prev.bounds[1][c]), I(after[c]))[1] : Infinity,
        ),
      );
      if (audit)
        Object.assign(audit, {
          afterDielectricUpper: after,
          materialCeiling: ceiling,
          passiveUpper: color.map((v, c) => times(v, emission[c])),
        });
      const complete = prior.limitOpenings?.(cell, upper) ?? upper;
      return { bounds: [low, complete], fromWax };
    }
    return {
      ...prior,
      // Bind the complete tagged comparison on a physical aperture.
      // This may be wider than point-specific pricing. No uncovered
      // point can silently trigger fresh terminal work in this method.
      prepareMaterialRegion(u,v) {
        const tagged=prior.prepareTaggedRegion?.(u,v);
        if(!tagged)return;
        const [l,h]=u,[a,b]=v;
        return {
          tagged,
          readUV(x,y,wo){
            if(!(x>=l && x<=h && y>=a && y<=b))return;
            return materialRead(x,y,wo,undefined,tagged);
          },
        };
      },
      // A proved, disjoint addition to the before-body and wax histories.
      // Bind once on a physical receiver aperture. A failed relationship
      // contributes no lower guarantee and leaves the complete upper intact.
      prepareSphereRegion(u, v) {
        if (!prior.prepareFiniteSphereSource) return;
        const rows = room.rectangles.flatMap((r, i) =>
          r.emission
            ? (prior.prepareFiniteSphereSource(i, u, v) ?? []).map((q) => ({ ...q, emitter: i }))
            : [],
        );
        const active = rows.filter((q) => q.lowerUV);
        const sum = (values) => values.reduce((a, b) => a.map((x, c) => lowerSum(x, b[c])), [0, 0, 0]);
        return {
          rows,
          readUV(x, y, wo) {
            const base = readUV(x, y, wo);
            if (!base || !base.bounds[1].some(Boolean)) return base;
            const fromSphere = sum(active.map((q) => q.lowerUV(x, y)).filter(Boolean));
            return { ...base, fromSphere, bounds: [sum([base.bounds[0], fromSphere]), base.bounds[1]] };
          },
          onto(id, side, ranges) {
            const fields = active.map((q) => q.onto?.(id, side, ranges)).filter(Boolean);
            return {
              work: fields.map((f) => f.work),
              lower: (cell) => sum(fields.map((f) => f.lower(cell)).filter(Boolean)),
            };
          },
        };
      },
      readUV,
      explainUV(u, v, wo) {
        const audit = { charts: [], planes: [] },
          value = readUV(u, v, wo, audit);
        return value && { ...audit, value };
      },
    };
  };
}
export function sphereRoomSides(room, obstacles) {
  const domains = materialDomains(room, sealedMatteRegions(room, obstacles));
  return bindMaterialSides(room, domains);
}
function prepareRoomExchange(room, index, body, transmit, exterior, medium, domains) {
  const solid = room.solids[index];
  if (
    room.media.length !== 1 ||
    room.solids.length !== 1 ||
    !solid ||
    !body ||
    !transmit ||
    !medium ||
    !spectrum(medium.absorption) ||
    !spectrum(medium.scattering)
  )
    return;
  const panes = room.rectangles.filter((r) => r.material?.kind === 'thinGlass');
  if (panes.length !== 1 || !passive(panes[0].material.transmittance)) return;
  const apert = sheetChart(panes[0]),
    raw = crossQ(apert.axisU, apert.axisV),
    len = sqrt(I(dotQ(raw, raw)));
  const axis = raw.findIndex((q) => q.n);
  if (axis < 0 || raw.filter((q) => q.n).length !== 1 || len[0] <= 0) return;
  const plate = plateReflector(panes[0].material.ior);
  if (!plate) return;
  const rounded = room.roundedBoxes ?? [],
    glass = rounded.filter((b) => b.material?.kind === 'dielectric');
  if (glass.length > 1) return;
  const sphere = glass.length ? convexSphereExchange(solid, glass[0]) : undefined;
  if (glass.length && !sphere) return;
  const max = axes.map(() => 0);
  for (const o of [...room.rectangles, ...rounded]) {
    if (o === glass[0] || o === panes[0] || o.emission) continue;
    const m = o.material,
      kind = m?.kind ?? 'diffuse';
    if (!['diffuse', 'glossy', 'mirror'].includes(kind)) return;
    const reflect = kind === 'diffuse' ? (m?.color ?? o.color) : m.reflectance;
    if (!passive(reflect)) return;
    for (const c of axes) max[c] = Math.max(max[c], reflect[c]);
  }
  const sigma = axes.map((c) => add(I(medium.absorption[c]), I(medium.scattering[c])));
  const alpha = axes.map((c) =>
    medium.scattering[c] ? (medium.absorption[c] ? unit(div(I(medium.scattering[c]), sigma[c])[1]) : 1) : 0,
  );
  const vertices = sphere ? sphere.domain.vertices : solid.vertices.map(p => p.map(I));
  const family = axes.map(j => {
    const bounds = vertices.map(p => p[j]);
    if (sphere) bounds.push(add(sphere.centre[j], [-sphere.radius, sphere.radius]));
    return [Math.min(...bounds.map(p => p[0])), Math.max(...bounds.map(p => p[1]))];
  });
  const inside = family.every(
    (p, j) =>
      p[0] >= sub(I(medium.center[j]), I(medium.half[j]))[1] &&
      p[1] <= add(I(medium.center[j]), I(medium.half[j]))[0],
  );
  const plane = I(apert.center[axis]),
    planeGap = sub(family[axis], plane);
  if (planeGap[0] <= 0 && planeGap[1] >= 0) return;
  const planeBox = apert.center.map((v, j) => {
    const size = add(
      I(Math.max(...I(apert.axisU[j]).map(Math.abs))),
      I(Math.max(...I(apert.axisV[j]).map(Math.abs))),
    );
    return add(I(v), [-size[1], size[1]]);
  });
  const mu = unit(div(I(Math.max(0, planeGap[0], -planeGap[1])), distance(planeBox, family))[0]);
  const R = plate.range([mu, 1], true)[1];
  const exteriorPeak = exterior.bodies.reduce(
    (v, b) => {
      const o = rounded[b.roundedBox],
        color = o.material?.color ?? o.color;
      return v.map((q, c) => Math.max(q, color[c]));
    },
    [0, 0, 0],
  );
  // Test all exterior sheets, including a reflective object outside the
  // glazed shell on a changed scene. Coplanar surrounds are not hit by a
  // departing ray with strictly outward normal component.
  for (const o of room.rectangles) {
    if (o === panes[0] || o.emission) continue;
    const c = sheetChart(o);
    const h = add(
      I(Math.max(...I(c.axisU[axis]).map(Math.abs))),
      I(Math.max(...I(c.axisV[axis]).map(Math.abs))),
    );
    const z = sub(I(c.center[axis]), plane);
    if (planeGap[0] > 0 ? z[0] >= h[1] : -z[1] >= h[1]) continue;
    if (!c.axisU[axis].n && !c.axisV[axis].n && !subQ(c.center[axis], apert.center[axis]).n) continue;
    const color = o.material?.reflectance ?? o.material?.color ?? o.color;
    for (const j of axes) exteriorPeak[j] = Math.max(exteriorPeak[j], color[j]);
  }
  for (const o of rounded)
    if (o !== glass[0]) {
      const color = o.material?.color ?? o.color;
      for (const j of axes) exteriorPeak[j] = Math.max(exteriorPeak[j], color[j]);
    }
  // Once transmitted, a ray returning to the room must encounter a
  // medium or another exterior material before it can reach this pane.
  const other = max.map((v, c) => Math.max(v, alpha[c], mix(R, Math.max(exteriorPeak[c], alpha[c]))));
  // A straight exterior departure cannot return to its convex origin.
  // Without another dielectric every return pays an ordinary room loss.
  const ballistic = sphere ? sphere.returned.map((v, c) =>
    times(v, inside ? beerEnclosure(Math.max(0, mul(sigma[c], I(2 * sphere.gap))[0]))[1] : 1),
  ) : [0, 0, 0];
  const gain = ballistic.map((q, c) => mix(q, other[c]));
  const obstacles = domains ?? obstacleBoxes(room),
    sealed = sealedMatteRegions(room, obstacles);
  const returnToSolid = sphere && illuminatedReturn(body, transmit, sphere, glass[0], room, index, sigma, obstacles);
  const backingFor = prepareConvexMatteBacking(room,index,body,transmit,obstacles,sigma);
  const surfaceDomain = materialDomains(room, sealed);
  return { sphere, R, inside, other, gain, ballistic, returnToSolid, backingFor, surfaceDomain };
}
export function convexRoomReturn(room, index, body, window, exterior, medium, prepared, interior = room, domains) {
  if (!window) return;
  // An exterior terminal cannot obstruct a chord between two interior
  // events. Its current power and window remain specific to this drive.
  const geometry = prepared?.get(body) ?? prepareRoomExchange(interior,index,body,window.transmit,exterior,medium,domains);
  if (!geometry) return;
  prepared?.set(body,geometry);
  const { sphere, R, inside, other, gain, ballistic, returnToSolid, backingFor, surfaceDomain } = geometry;
  const positive = returnToSolid ? returnToSolid(window.scatteredFloor) : {
    rows: [], uniformEmitter: [0,0,0], loop: [0,0,0], incident: [0,0,0], redistributed: [0,0,0], added: [0,0,0],
  };
  const visits = gain.map((q, c) => (q < 1 ? div(I(window.power.ceiling[c]), sub(one, I(q)))[1] : Infinity));
  const directVisits = ballistic.map((q, c) =>
    q < 1 ? div(I(window.power.ceiling[c]), sub(one, I(q)))[1] : Infinity,
  );
  const emission = roomEmission(room);
  const backing = backingFor(window);
  const loop = backing.reduce((v, b) => v.map((x, c) => lowerSum(x, b.loop[c])), positive.loop);
  const first = backing.reduce(
    (v, b) => v.map((x, c) => lowerSum(x, b.firstScattering[c])),
    positive.redistributed,
  );
  const additional = first.map((v, c) => (v && loop[c] < 1 ? div(I(v), sub(one, I(loop[c])))[0] : v));
  const added = body.scatteredSupply(additional),
    floor = window.scatteredFloor.map((v, c) => lowerSum(v, added[c]));
  for (const b of backing) {
    b.mean = b.hit.map((v, c) => {
      const later = Math.max(0, mul(I(additional[c]), I(b.U[c]))[0]);
      return div(I(lowerSum(v, later)), mul(pi, b.area))[0];
    });
  }
  const incidentLower = (face, p, d) =>
    backing.reduce(
      (v, b) => {
        const light = b.incident(face, p, d, floor);
        return light ? v.map((x, c) => lowerSum(x, light[c])) : v;
      },
      [0, 0, 0],
    );
  // The first entry of any photon into the enclosing room precedes
  // its first dielectric encounter, even after unmodeled room relays.
  const entry=exterior.firstIngress;
  const allWaxVisits=entry?.upper.map((v,c)=>gain[c]<1?div(I(v),sub(one,I(gain[c])))[1]:Infinity);
  const budget = gain.map((g,c)=>extinctionBudget(body.albedo[c],body.effectiveExit[c],g));
  const absorbed = entry?.upper.map((v,c)=>times(v,budget[c].absorbed));
  const settled = window.withReturns(gain, added, visits, emission, incidentLower, absorbed, budget, entry?.upper);
  return {
    sphere,
    budget,
    firstEncounters:entry&&{...entry,allWaxVisits},
    ballistic,
    other,
    gain,
    visits,
    directVisits,
    plate: R,
    inside,
    positive,
    backing,
    loop,
    additional,
    settled,
    onRoomSurface: bindMaterialSides(room, surfaceDomain, {settled, backing, floor, emission}),
    // Every directly reached terminal can receive at most the complete
    // power leaving wax, counting a new visit only after physical return.
    across(position, u, v) {
      const first = window.onward.across(position, u, v);
      if (!first) return;
      const N = crossQ(u.map(exact), v.map(exact)),
        area = mul(I(4), sqrt(I(dotQ(N, N))));
      const den = mul(pi, area);
      return [
        first[0],
        first[1].map((q, c) => {
          const extra = times(visits[c], gain[c]);
          return Number.isFinite(extra) ? add(I(q), div(I(extra), den))[1] : Infinity;
        }),
      ];
    },
  };
}

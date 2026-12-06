import { projectedDeparture } from './projected-departure.js';
// Charge every absorbed photon after its first interior dielectric encounter to
// the same first entry into the room, even if it later crosses the window again.
import { interval as I, add, mul, div, sqrt, pi } from '../elementary-interval.js';
import { sheetBoundaryMass } from './projected-boundary-mass.js';
import { lastAirGeometry } from './last-air-origin.js';
import { planarRevisits, cappedRates, reciprocalMean } from './planar-revisit.js';
import { finiteRelay, residualFlight, apertureAir } from './terminal-aperture.js';
import { ggxDirectionalMeasure } from './ggx-directional-measure.js';
import { finitePupilMeasure, facingFraction, normalDensity } from './finite-pupil-measure.js';
import { lastCollisionMean, reciprocalCollisionMean } from './open-matte-compartment.js';
import { wallAndAir } from './shared-scattering-budget.js';
import { plateReflector } from './pane-room-return.js';
import { solidTerminalPupil, terminalTarget } from './solid-terminal-pupil.js';
import { firstRoomEvent } from './first-room-event.js';
import { coveredReturns } from './covered-return.js';
import { prepareAirLines } from './air-line-power.js';
import { airSourceProfile, occupiedBrightness } from './air-source-profile.js';
import { redistributionPupil } from './redistribution-pupil.js';
import { ballVolumePrice } from './ball-volume-price.js';
import { prepareSphereSpreading } from './sphere-spreading.js';
import { bindEntry } from './entry-renewal.js';
import { redirectBrightness } from './redirect-brightness.js';
import { compartmentField, compartmentGeometry } from './compartment-field.js';
import { ownerShadow } from './owner-shadow.js';
import { closedPlanePorts } from './planar-port.js';
const channels = [0, 1, 2],
  one = I(1);
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const times = (a, b) => (a && b ? mul(I(a), I(b))[1] : 0);
const plus = (a, b) => (a && b ? add(I(a), I(b))[1] : a || b);
const dot = (a, b) => a.reduce((s, v, j) => add(s, mul(v, b[j])), I(0));
const norm2 = (a) => a.reduce((s, v) => add(s, mul(I(v), I(v))), I(0));
const near = (q) => Math.max(0, q[0], -q[1]);
const far = (q) => Math.max(-q[0], q[1]);
const ratio = (a, b) => (!a ? 0 : b > 0 ? div(I(a), I(b))[1] : Infinity);
function distances(box, cell, n) {
  const delta = box.map((b, j) => sub(b, cell[j]));
  return { height: dot(n, delta)[1], d2: Math.max(0, norm2(delta.map(near))[0]) };
}
function ballPupil(b, cell, n) {
  const delta = b.center.map((q, j) => sub(q, cell[j])),
    h = dot(delta, n);
  if (add(h, I(b.radius))[1] <= 0) return 0;
  const d2 = norm2(delta.map(near))[0],
    s2 = Math.min(1, ratio(times(b.radius, b.radius), d2));
  if (h[0] < b.radius) return s2;
  return Math.min(s2, times(s2, ratio(h[1], sqrt(I(d2))[0])));
}
function reflect(v, n) {
  const k = mul(I(2), dot(v, n));
  return v.map((x, j) => sub(x, mul(k, n[j])));
}
function reflectedSite(cell, n, g) {
  const local = cell.map((x, j) => sub(x, g.origin[j]));
  return { cell: reflect(local, g.unit).map((x, j) => add(x, g.origin[j])), n: reflect(n, g.unit) };
}
function planeWeight(plane, cell) {
  if (!plane.plate) return plane.color;
  const delta = plane.g.box.map((b, j) => sub(b, cell[j]));
  const D = sqrt(norm2(delta.map(far)))[1];
  const h = dot(
    plane.g.unit,
    cell.map((x, j) => sub(x, plane.g.origin[j])),
  );
  const mu = D > 0 ? Math.min(1, Math.max(0, div(I(near(h)), I(D))[0])) : 0;
  const weight = plane.plate.range([mu, 1], true)[1];
  return [weight, weight, weight];
}
const sameBox = (a, b) => a.every((r, j) => r[0] === b[j][0] && r[1] === b[j][1]);
function roomRelationships(room, sheets, boxes, ingress, shell, sides, solidBody, cache) {
  const donors = [],
    planes = [],
    bodies = [];
  const bindTargets = new Map();
  let convex = true;
  const physical = [...room.rectangles, ...room.solids, ...room.roundedBoxes];
  for (const [i, o] of physical.entries()) {
    if (o.emission) continue;
    const m = o.material ?? { kind: 'diffuse', color: o.color },
      g = sheets[i];
    if (g && (m.kind === 'thinGlass' || m.kind === 'mirror')) {
      const plate = m.kind === 'thinGlass' && plateReflector(m.ior);
      if (m.kind === 'thinGlass' && !plate) return;
      planes.push({ i, g, boundary: sheetBoundaryMass(g.chart), plate, ior: m.ior, color: m.reflectance });
    } else if (m.kind === 'dielectric') {
      const box = boxes[i];
      const center = box.map((b) => I(b[0] / 2 + b[1] / 2));
      const radius = sqrt(norm2(box.map((b, j) => far(sub(b, center[j])))))[1];
      const sphere = o.halfSize?.every((x) => x === o.radius);
      const body = {
        i,
        box,
        center: sphere ? box.sphere.centre : center,
        radius: sphere ? box.sphere.radius[1] : radius,
      };
      // A first volume read may occur after the caller edits the authored material.
      if (sphere && !m.scattering?.some(Boolean))
        body.clear = { material: { ior: m.ior, absorption: m.absorption?.slice() }, radius: o.radius };
      const facets = o.faces && solidBody?.(i - room.rectangles.length)?.faces;
      if (!sphere && !facets) convex = false;
      // convexVolumeReturn preserves the face array only after comparing
      // every authored vertex and face index. A sphere uses centre and radius.
      const optics = [
        m.ior,
        m.phase,
        m.anisotropy,
        m.absorption?.length,
        ...(m.absorption ?? []),
        ...(m.scattering ?? []),
      ];
      const prior = cache.solidPupils?.get(i) ?? cache.previousSolidPupils?.get(i);
      const reuse =
        prior &&
        prior.facets === facets &&
        prior.sphere === sphere &&
        prior.radius === body.radius &&
        sameBox(prior.center, body.center) &&
        sameBox(prior.box, box) &&
        prior.optics.length === optics.length &&
        optics.every((v, k) => v === prior.optics[k]);
      body.law = reuse ? prior.law : solidTerminalPupil(body, o, facets);
      const targets = new Map();
      bindTargets.set(body, (id, bounds) => {
        const old = reuse && prior.targets.get(id);
        const field =
          old && sameBox(old.box, bounds)
            ? old
            : body.law.target(terminalTarget(bounds.map((r) => r.slice())));
        targets.set(id, field);
        return field;
      });
      cache.solidPupils?.set(i, {
        law: body.law,
        facets,
        sphere,
        radius: body.radius,
        center: body.center,
        box: box.map((r) => r.slice()),
        optics,
        targets,
      });
      body.scatter = channels.map((c) =>
        ratio(m.scattering?.[c] ?? 0, add(I(m.scattering?.[c] ?? 0), I(m.absorption?.[c] ?? 0))[0]),
      );
      body.isotropic = (m.phase ?? 'isotropic') === 'isotropic' && !(m.anisotropy ?? 0);
      bodies.push(body);
    } else if (m.kind === 'diffuse' || m.kind === 'glossy') {
      const rho = m.color ?? m.reflectance;
      const glossy = m.kind === 'glossy' ? ggxDirectionalMeasure(m.roughness) : undefined;
      if (!rho || rho.some((v) => !(v >= 0 && v <= 1)) || (m.kind === 'glossy' && !glossy)) return;
      donors.push({
        i,
        g,
        rho,
        glossy: !!glossy,
        top: glossy?.top ?? 1,
        box: boxes[i],
        price: rho.map((v) => times(glossy?.top ?? 1, ratio(v, sub(one, I(v))[0]))),
      });
    } else return;
  }
  // With no dielectric body the body sums are empty. The finite sheet
  // pupils, aperture ingress, material absorption and gas still apply.
  if (!ingress || room.media.length !== 1) return;

  const medium = room.media[0];
  const reset = channels.map((c) =>
    Math.min(
      1,
      Math.max(
        ratio(medium.scattering[c], add(I(medium.scattering[c]), I(medium.absorption[c]))[0]),
        ...donors.map((d) => d.rho[c]),
      ),
    ),
  );
  for (const b of bodies) {
    const bind = bindTargets.get(b);
    b.sources = ingress.perLamp.map((l) => bind(l.emitter, sheets[l.emitter].box));
    b.relays = [...planes, ...bodies.filter((other) => other !== b)].map((r) => ({
      id: r.i,
      plate: Boolean(r.plate),
      target: bind(r.i, r.g?.box ?? r.box),
      gain: r.g ? planeWeight(r, b.box) : [1, 1, 1],
    }));
  }
  const opaque = donors.map((d) => d.g).filter(Boolean);
  for (const body of bodies) body.shadow = ownerShadow(body, opaque);
  const enclosedPower = convex
    ? prepareAirLines(medium, donors, [...planes.map((p) => p.g), ...bodies])
    : undefined;
  const entry = [];
  const lamps = firstRoomEvent({
    collect: (i, data) => {
      entry[i] = data;
    },
    room,
    sheets,
    planes,
    donors,
    bodies,
    ingress,
    ballPupil,
    shell,
    sides,
    enclosed: !!enclosedPower,
  });
  const emitters = lamps?.map((l) => sheets[l.id]);
  const balance =
    lamps && enclosedPower &&
    redistributionPupil(planes, bodies, donors, emitters, medium, reset, cache.redistributionGeometry);
  const linePower = balance && enclosedPower(balance.packed.upper);
  if (linePower) {
    for (const body of bodies)
      if (body.clear) body.spreading = prepareSphereSpreading(body, donors, medium, { planes, bodies, emitters });
  }
  const revisits = planarRevisits(donors, planes, bodies, medium, ballPupil);
  for (const r of revisits) donors.find((d) => d.i === r.id).revisit = r.prices;
  let renewal;
  if (linePower && entry.length) {
    const start = performance.now();
    const pane = planes.find((p) => p.plate);
    const tint = physical[pane.i].material.transmittance;
    const geometry = { lamps, planes, bodies, donors, linePower, emitters };
    const projected = lamps.map((l) => channels.map((c) => linePower.projected(l.exceptional[c], 1, c)));
    const rows = lamps.map((lamp, i) => {
      const unit = lamps.map((_, j) => channels.map(() => Number(i === j)));
      const profile = airSourceProfile(geometry, unit, projected, medium);
      return bindEntry(lamp, entry[i], medium, pane.plate, tint, profile);
    });
    renewal = { rows, ms: performance.now() - start };
  }
  const brightness = linePower && redirectBrightness(planes, bodies, lamps, emitters, medium, reset, balance);
  if (brightness)
    for (const b of bodies) {
      b.levels = lamps.map((_, i) =>
        channels.map((c) =>
          b.relays
            .map((r, j) => ({
              index: j,
              gain: r.plate ? r.gain[c] : 1,
              value: Math.min(1, plus(brightness.reset[i][c], brightness.excess(r.id, b.i, i, c))),
            }))
            .concat({
              index: -1,
              gain: 1,
              value: lamps[i].envelope?.[c].entries.find((e) => e.id === b.i)?.value ?? 1,
            })
            .sort((a, b) => b.value - a.value),
        ),
      );
    }
  const compartments = compartmentGeometry(room, boxes, cache.airCoverage);
  return { donors, planes, bodies, lamps, reset, linePower, emitters, brightness, revisits, renewal, compartments };
}
export function settledRoomAbsorption(room, sheets, boxes, ingress, weights, shell, sides, cache, solidBody) {
  const geometry = (cache.relationships ??= roomRelationships(
    room,
    sheets,
    boxes,
    ingress,
    shell,
    sides,
    solidBody,
    cache,
  ));
  if (!geometry) return;
  const { donors, planes, bodies, lamps, reset } = geometry,
    medium = room.media[0],
    energy = ingress.afterPrimaryAbsorption;
  const peak = channels.map((c) => Math.max(0, ...weights.map((w) => w[c])));
  const weighted = (fn) =>
    channels.map((c) => weights.reduce((v, w, i) => plus(v, times(w[c], fn(i, c))), 0));
  const source = lamps && {
    lamps,
    clean: weighted((i, c) => lamps[i].common[c]),
    exceptional: weighted((i, c) => Math.min(lamps[i].exceptional[c], ingress.perLamp[i].directPower[c])),
  };
  const afterBody = lamps ? weighted((i, c) => (lamps[i].excluded ? lamps[i].common[c] : 1)) : peak;
  const terminalPeak = peak.map((v, c) => Math.min(v, afterBody[c]));
  function budget(q, firstRedirect = false) {
    const perPi = q.map((v) => ratio(v, pi[0]));
    const mass = perPi.map((v, c) =>
      times(0.25, times(v, ratio(medium.scattering[c], medium.absorption[c]))),
    );
    // Only the tagged supply still owns its complete first-arrival
    // budget. The total already deducted selected primary absorption.
    const air = mass.map((v, c) =>
      firstRedirect
        ? reciprocalCollisionMean(v, medium.scattering[c], medium.absorption[c])
        : lastCollisionMean(v, times(medium.scattering[c], peak[c])),
    );
    return { perPi, mass, air };
  }
  const total = budget(energy);
  const unit = [1, 1, 1];
  const bare = source?.lamps.map((l) => {
    const bounds = budget(l.exceptional, true);
    bounds.line = unit.map((v, c) => geometry.linePower?.projected(l.exceptional[c], v, c) ?? Infinity);
    bounds.local = unit.map((v, c) => geometry.linePower?.prepareSeparated(l.exceptional[c], v, c));
    return bounds;
  });
  const origins =
    geometry.linePower &&
    (geometry.origin ??= lastAirGeometry(
      donors,
      [...planes.map((p) => p.g.box), ...bodies.map((b) => b.box)],
      medium,
      geometry.linePower,
      lamps,
    ));
  const throughAir = residualFlight(medium);
  const gates = planes.map((p) => finiteRelay(p.g, [...donors, ...bodies, ...planes.filter((q) => q !== p)]));
  const ports = closedPlanePorts(planes);
  function terminals(cell, n, self, work, joint, minimum = 0, relay) {
    const rejected = [];
    const flight = (target) =>
      relay ? throughAir(relay.box, target, relay.first) : throughAir(cell, target);
    const prices = work?.compareDonors && channels.map(() => []);
    const reward = [0, 0, 0],
      owners = [null, null, null];
    for (const b of donors) {
      // Only on an actual straight flight does self have zero projected area.
      if (b.i === self || (!relay && b.i === joint?.cover?.omit)) continue;
      const { height, d2: boxDistance } = distances(b.box, cell, n);
      if (height <= 0) continue;
      const separation = relay ? minimum : Math.max(minimum, joint?.cover?.minimum.get(b.i) ?? 0);
      const d2 = Math.max(boxDistance, timesLower(separation, separation));
      // Both cosines refer to the same unit vector. Their product is
      // bounded by the largest eigenvalue of the symmetric dyad of the
      // normals, (1+|n.m|)/2 for a two-sided donor. Keep both projected
      // heights in squared-distance form. Only one clipped cosine can
      // require a radical, and only if this donor can win a channel.
      const offset =
        b.g &&
        dot(
          b.g.unit,
          cell.map((x, j) => sub(x, b.g.origin[j])),
        );
      const to = offset ? far(offset) : Infinity;
      if (!to) continue;
      const angle = b.g && dot(n, b.g.unit);
      const alignment = !angle ? 1 : offset[0] > 0 ? -angle[0] : offset[1] < 0 ? angle[1] : far(angle);
      const dyad = facingFraction(alignment);
      const denominator = timesLower(pi[0], d2);
      const both = b.g ? ratio(times(height, to), d2) : 1;
      let K = ratio(Math.min(dyad, both), denominator);
      if (offset) K = Math.min(K, normalDensity(alignment, near(offset)));

      if (relay && !relay.admits(b.box)) {
        if (work) rejected.push(b.i);
        continue;
      }
      const short = Math.min(height, to),
        long = Math.max(height, to);
      if (d2 > 0 && timesLower(short, short) < d2 && long * long > d2) {
        const cosine = ratio(short, sqrt(I(d2))[0]);
        K = Math.min(K, ratio(cosine, denominator));
      }
      const angular = !relay && joint?.angular ? joint.angular(b.box) : 1;
      if (angular < 1) K = times(angular, K);
      const T = flight(b.box).transmission;
      for (const c of channels) {
        const r = times(T[c], times(K, b.price[c]));
        if (joint) {
          const sums = joint.rates.get(b) ?? [0, 0, 0];
          sums[c] = plus(sums[c], times(relay?.weight[c] ?? 1, r));
          joint.rates.set(b, sums);
        }
        prices?.[c].push({
          rate: r,
          price: b.price[c],
          peak: b.rho[c],
          height: offset && near(offset),
          alignment,
        });
        if (r > reward[c]) {
          reward[c] = r;
          owners[c] = b.i;
        }
      }
    }
    let pupil = 0;
    const bodyUpper = [0, 0, 0],
      bodyRows = work && [];
    for (const b of bodies) {
      if (distances(b.box, cell, n).height <= 0) continue;
      if (relay && !relay.admits(b.box)) {
        if (work) rejected.push(b.i);
        continue;
      }
      // After a relay the physical last connector starts at its aperture.
      if (b.shadow.blocked(relay?.box ?? cell)) {
        if (work) rejected.push(b.i);
        continue;
      }
      const lastFlight = flight(b.box);
      const cut = b.law.receiver(cell, n, ballPupil(b, cell, n));
      if (!cut.pupil) continue;
      // Collision losses below refer to the complete pupil. Intersect
      // the final brightness cap independently of that lost measure.
      const admittedPupil = Math.min(cut.pupil, relay?.projected?.(b.box) ?? 1);
      pupil = plus(pupil, cut.pupil);
      const relays = b.relays.map((r) => cut.through(r.target));
      const barePupils = b.sources.map((t, i) =>
        lamps?.[i].first.find((f) => f.id === b.i)?.gate === false ? 0 : cut.through(t),
      );
      const collision = b.law.collision?.(cell, n);
      const spreading = b.spreading?.(cell, n);
      // For a material region separate direct clear pupils from the
      // additive terminal totals. All other histories keep their full
      // region comparison. Only the final projection changes on read.
      const split = !relay && joint?.pencils && spreading?.channels.every(f => f?.joint) && lamps
        ? { base: [0,0,0], disk: [0,0,0] } : undefined;
      const value = channels.map((c) => {
        // Until the first angular redistribution, reaching a brighter
        // input requires the emitter itself or a distinct specular relay.
        // Conditioning on that event leaves the complementary probability
        // at most the albedo of the first redistribution, for all histories.
        const g = Math.min(1, Math.max(reset[c], b.scatter[c]));
        const relay = b.relays.reduce((v, r, j) => plus(v, times(relays[j], r.gain[c])), 0);
        return Math.min(
          times(admittedPupil, terminalPeak[c]),
          weights.reduce((v, w, i) => {
            const high = Math.min(cut.pupil, plus(barePupils[i], relay));
            const mix = plus(times(g, cut.pupil), times(sub(one, I(g))[1], high));
            let bound = mix;
            const brightness = geometry.brightness;
            const background = brightness && Math.min(g, plus(brightness.reset[i][c], brightness.internal[i][c]));
            const occupied = (mass) => brightness
              ? occupiedBrightness(mass, background, barePupils[i], relays, b.levels[i][c])
              : mass;
            if (brightness) bound = Math.min(bound, occupied(cut.pupil));
            if (lamps) {
              const clean = times(cut.pupil, lamps[i].common[c]);
              const fan = spreading?.channels?.[c];
              if (fan) {
                const diffuse = times(fan.price, lamps[i].exceptional[c]);
                const disk = plus(spreading.remainder, plus(fan.relay, plus(fan.gas, diffuse)));
                bound = Math.min(bound, plus(clean, plus(barePupils[i], times(spreading.projected, disk))));
                if (fan.joint) {
                  const q = fan.joint;
                  const power = lamps[i].exceptional[c];
                  const turns = q.turns.reduce((v, t) => plus(v, t.next === undefined ? t.whole :
                    Math.min(t.whole, plus(t.next, times(t.price, power)))), 0);
                  const mass = plus(q.residual, plus(turns, plus(fan.gas, times(q.price, power))));
                  bound = Math.min(bound, plus(clean, plus(barePupils[i], times(spreading.projected, mass))));
                  if (split) {
                    split.base[c] = plus(split.base[c], times(w[c], plus(clean, barePupils[i])));
                    split.disk[c] = plus(split.disk[c], times(w[c], Math.min(disk, mass)));
                  }
                }
              }
              if (lamps[i].excluded) bound = Math.min(bound, clean);
              else if (collision) {
                // Each comparison removes a guaranteed extinction mass and
                // restores its possible scatter using the same absorption
                // budget. Remaining histories include every later return.
                for (const law of collision.guided ? [collision, collision.guided] : [collision]) {
                  if (!(law.lost[c] > 0)) continue;
                  const surviving = Math.max(0, sub(I(cut.pupil), I(law.lost[c]))[1]);
                  const scattered = times(law.price[c], lamps[i].exceptional[c]);
                  bound = Math.min(bound, plus(occupied(surviving), plus(scattered, clean)));
                }
              }
            }
            return plus(v, times(w[c], bound));
          }, 0),
        );
      });
      const angular = !relay && joint?.angular ? joint.angular(b.box) : 1;
      for (const c of channels) {
        value[c] = times(value[c], lastFlight.transmission[c]);
        if (angular < 1) value[c] = times(angular, value[c]);
        if (!split) bodyUpper[c] = plus(bodyUpper[c], value[c]);
      }
      if (split) joint.pencils.push({
        ...split, center:b.center, radius:b.radius, cap:value,
        transmission:lastFlight.transmission, projected:spreading.projected,
      });
      bodyRows?.push({
        id: b.i,
        pupil: cut.pupil,
        barePupils,
        lastFlight,
        relays,
        collision,
        spreading,
        value,
        ...(cut.axial.length && { axial: cut.axial, sourceAxes: b.sources.map((s) => s.bands) }),
      });
    }
    pupil = Math.min(1, pupil);
    const gap = geometry.linePower?.clearance(cell);
    const localLines = gap > 0 ? bare?.map((b) => b.local.map((f) => f(gap))) : undefined;
    if (localLines && !relay && self !== undefined) joint.origin = origins(cell, self, gap);
    const wallAir = (b, c, L, i) => {
      const angular = relay
        ? apertureAir(b.mass[c], times(medium.scattering[c], L), relay.aperture, minimum)
        : Infinity;
      const cap = Math.min(L, angular, ratio(b.mass[c], timesLower(pi[0], timesLower(minimum, minimum))));
      // The distance cap applies to the whole entering budget. It need not
      // decrease as the cube root of the unknown air share.
      return wallAndAir(
        times(b.perPi[c], reward[c]),
        b.air[c],
        Math.min(cap, localLines?.[i]?.[c] ?? b.line?.[c] ?? Infinity),
      );
    };
    const diffuse = total.perPi.map((P, c) => times(P, reward[c]));
    const combined = channels.map((c) =>
      Math.min(
        peak[c],
        wallAir(total, c, peak[c]),
        bare
          ? bare.reduce(
              (v, b, i) =>
                plus(
                  v,
                  times(weights[i][c], Math.min(1, plus(source.lamps[i].common[c], wallAir(b, c, 1, i)))),
                ),
              0,
            )
          : Infinity,
      ),
    );
    if (work)
      work.push({
        rejected,
        connectorGap: gap,
        localLines,
        ...(prices && {
          dissipation: prices.map((rows, c) => {
            const bound = work.compareDonors(rows);
            return {
              total: Math.min(peak[c], times(peak[c], bound(ratio(total.perPi[c], peak[c])))),
              exceptional:
                bare &&
                Math.min(
                  peak[c],
                  bare.reduce(
                    (s, b, i) => plus(s, times(weights[i][c], plus(lamps[i].common[c], bound(b.perPi[c])))),
                    0,
                  ),
                ),
            };
          }),
        }),
        diffuse,
        lastMatteOnly: channels.map((c) =>
          Math.min(
            peak[c],
            diffuse[c],
            bare
              ? bare.reduce(
                  (s, b, i) =>
                    plus(
                      s,
                      times(
                        weights[i][c],
                        Math.min(1, plus(lamps[i].common[c], times(b.perPi[c], reward[c]))),
                      ),
                    ),
                  0,
                )
              : Infinity,
          ),
        ),
        lastAirOnly: channels.map((c) =>
          Math.min(
            peak[c],
            total.air[c],
            bare
              ? bare.reduce(
                  (s, b, i) =>
                    plus(
                      s,
                      times(
                        weights[i][c],
                        Math.min(
                          1,
                          plus(lamps[i].common[c], Math.min(b.air[c], localLines?.[i]?.[c] ?? b.line[c])),
                        ),
                      ),
                    ),
                  0,
                )
              : Infinity,
          ),
        ),
        limitingDonor: owners,
        air: total.air,
        pupil,
        combined,
        minimum,
        bodyUpper,
        bodyRows,
      });
    if (joint) {
      if (!relay) joint.lines = localLines;
      for (const c of channels)
        joint.other[c] = plus(joint.other[c], times(relay?.weight[c] ?? 1, bodyUpper[c]));
    }
    return combined.map((v, c) => Math.min(terminalPeak[c], plus(v, bodyUpper[c])));
  }
  function read(cell, n, self, work, cover, angular) {
    return collect(cell,n,self,work,cover,angular);
  }
  function collect(cell, n, self, work, cover, angular, pencils) {
    const active = planes
      .map((plane, index) => ({
        plane,
        index,
        aperture: Math.min(finitePupilMeasure(plane.g, cell, n), plane.boundary(cell)?.(n)?.[1] ?? 1),
      }))
      .filter((p) => p.aperture > 0);
    const joint = { rates: new Map(), other: [0, 0, 0], images: [], cover, angular, pencils };
    const straight = terminals(cell, n, self, work?.charts, joint),
      result = straight.slice();
    for (const { plane, index, aperture } of active) {
      const image = reflectedSite(cell, n, plane.g),
        scale = angular ? angular(plane.g.box) : 1,
        physical = planeWeight(plane, cell),
        weight = scale < 1 ? physical.map((v) => times(scale, v)) : physical;
      const gate = gates[index](image.cell);
      const first = throughAir(cell, plane.g.box).distance;
      const next = terminals(image.cell, image.n, undefined, work?.charts, joint, gate.minimum, {
        ...gate,
        first,
        aperture,
        weight,
        box: plane.g.box,
      });
      joint.images.push({ weight, aperture, d: gate.minimum });
      const repeat = channels.map(() => 0);
      const repeatedLight = channels.map(() => 0);
      for (const [j, other] of planes.entries()) {
        if (other === plane || !gate.admits(other.g.box)) continue;
        const f = Math.min(aperture, finitePupilMeasure(other.g, image.cell, image.n));
        if (!f) continue;
        const r = planeWeight(other, image.cell);
        const port = ports[index].get(j);
        let incoming;
        if (port && lamps) {
          const virtual = reflectedSite(image.cell, image.n, other.g);
          const last = gates[j](virtual.cell);
          // The first opening sees the image of the terminal owner in
          // the second plane. Air lengths still use the physical legs.
          const admits = (box) =>
            port(box) && last.admits(box) && gate.admits(reflectedSite(box, image.n, other.g).cell);
          const distance = throughAir(plane.g.box, other.g.box, first).distance;
          incoming = terminals(virtual.cell, virtual.n, undefined, undefined, undefined, last.minimum, {
            admits,
            first: distance,
            aperture: f,
            box: other.g.box,
          });
          if (!other.plate) {
            for (const [i, lamp] of lamps.entries()) {
              if (!lamp.first.some((t) => t.id === other.i && t.gate)) continue;
              const emitter = geometry.emitters[i];
              if (!admits(emitter.box)) continue;
              const mass = finitePupilMeasure(emitter, virtual.cell, virtual.n);
              for (const c of channels) incoming[c] = plus(incoming[c], times(mass, weights[i][c]));
            }
          }
        }
        for (const c of channels) {
          repeat[c] = plus(repeat[c], times(f, r[c]));
          const cap = times(f, terminalPeak[c]);
          repeatedLight[c] = plus(repeatedLight[c], times(r[c], Math.min(cap, incoming?.[c] ?? Infinity)));
        }
      }
      const admitted = work && [];
      for (const c of channels) {
        const v = times(
          weight[c],
          Math.min(times(aperture, terminalPeak[c]), plus(next[c], repeatedLight[c])),
        );
        result[c] = Math.min(terminalPeak[c], plus(result[c], v));
        joint.other[c] = plus(joint.other[c], times(weight[c], repeatedLight[c]));
        if (admitted) admitted.push(v);
      }
      if (work) work.planes.push({ id: plane.i, aperture, weight, repeat, repeatedLight, admitted });
    }
    if (cover) return result;
    const originWork = work && [];
    // Sum the adjoint kernels at each physical donor BEFORE maximizing.
    // Every last matte absorption pays once, however many images see it.
    // With air share x, bound the reflected air by B*x or its radial cap.
    // Direct and reflected histories partition a passive backwards walk,
    // so the common brightness allowance is also paid only once.
    const dual = channels.map((c) => cappedRates(joint.rates, c));
    const rates = dual.map((v) => v.peak);
    const price = (b, c, L, i) => {
      const cap = Math.min(L, joint.lines?.[i]?.[c] ?? b.line?.[c] ?? Infinity);
      let B = 0,
        C = 0;
      for (const { weight, aperture, d } of joint.images) {
        B = plus(B, times(weight[c], ratio(b.mass[c], timesLower(pi[0], timesLower(d, d)))));
        C = plus(C, times(weight[c], apertureAir(b.mass[c], times(medium.scattering[c], L), aperture, d)));
      }
      const at = (rate) => {
        const A = times(rate, b.perPi[c]);
        const radial = plus(C, wallAndAir(A, b.air[c], cap));
        if (!Number.isFinite(B) || !Number.isFinite(A)) return radial;
        const diff = Math.max(0, sub(I(A), I(B))[1]);
        return Math.min(radial, plus(B, wallAndAir(diff, b.air[c], cap)));
      };
      const old = at(rates[c]),
        d = dual[c];
      const prior =
        d.L === rates[c] || !Number.isFinite(d.extra)
          ? old
          : Math.min(old, plus(times(d.extra, b.perPi[c]), at(d.L)));
      if (i === undefined || !joint.origin || prior <= 0) return prior;
      const stats = work && {};
      const limit = Math.min(prior, Math.max(0, sub(one, I(lamps[i].common[c]))[1]));
      const next = joint.origin(lamps[i].exceptional[c], c, joint.rates, B, limit, stats);
      if (work) originWork.push({ i, c, prior, next, ...stats });
      return Math.min(prior, next);
    };
    const shared = channels.map((c) =>
      plus(
        joint.other[c],
        Math.min(
          price(total, c, peak[c]),
          bare
            ? bare.reduce(
                (s, b, i) =>
                  plus(s, times(weights[i][c], Math.min(1, plus(lamps[i].common[c], price(b, c, 1, i))))),
                0,
              )
            : Infinity,
        ),
      ),
    );
    if (work)
      work.shared = {
        originWork,
        dual,
        rates,
        donors: joint.rates.size,
        other: joint.other,
        separate: result,
        shared,
      };
    return result.map((v, c) => Math.min(v, shared[c]));
  }
  // At a Lambertian surface, pi*A*L equals reflected power. Absorption
  // charges at all visits are disjoint. This is also valid at a caustic.
  function mean(area, rho, id) {
    const donor = donors.find((d) => d.i === id);
    const recurrence = geometry.revisits.find((r) => r.id === id);
    return rho.map((v, c) => {
      const visit = donor?.rho[c] === v ? donor.revisit?.[c].den : 0;
      const den = timesLower(timesLower(pi[0], area), Math.max(visit ?? 0, sub(one, I(v))[0]));
      const prior = Math.min(
        times(v, peak[c]),
        ratio(times(ingress.upper[c], v), den),
        source ? plus(source.clean[c], ratio(times(source.exceptional[c], v), den)) : Infinity,
      );
      if (!visit || !prior) return prior;
      const price = (power) => reciprocalMean(area, v, recurrence.prices[c], recurrence.loss[c], power);
      const bound = weights.reduce((sum, w, i) => {
        if (!w[c]) return sum;
        const full = price(ingress.perLamp[i].ceiling[c]);
        const tagged = lamps
          ? plus(lamps[i].common[c], price(Math.min(lamps[i].exceptional[c], ingress.perLamp[i].directPower[c])))
          : Infinity;
        return plus(sum, times(w[c], Math.min(full, tagged)));
      }, 0);
      return Math.min(prior, bound);
    });
  }
  function materialCeiling(rho) {
    return channels.map((c) =>
      Math.min(
        times(rho[c], peak[c]),
        lamps
          ? weights.reduce(
              (v, w, i) =>
                plus(v, times(w[c], lamps[i].excluded ? Math.min(rho[c], lamps[i].common[c]) : rho[c])),
              0,
            )
          : Infinity,
      ),
    );
  }
  // Optional downstream comparison for the immediately preceding
  // isotropic gas event. Never charge this as the full solid response.
  const volumePrices = new Map();
  const covers = coveredReturns(room, boxes, donors, peak, (a, n, cover) =>
    read(a.box, n, a.i, undefined, cover),
  );
  function limitCovered(id, n, values) {
    for (const p of covers) {
      const side = mul(I(p.sign), n[p.k]);
      const bound = id === p.a && side[0] > 0 ? p.front : id === p.b && side[1] < 0 ? p.back : undefined;
      if (bound) values = values.map((v, c) => Math.min(v, bound[c]));
    }
    return values;
  }
  function throughBallGas(id, cell, n) {
    const b = bodies.find((r) => r.i === id);
    if (!b?.clear || !bare || !geometry.linePower) return;
    const delta = b.center.map((q, j) => sub(q, cell[j]));
    const distance = sqrt(I(Math.max(0, norm2(delta.map(near))[0])))[0];
    if (!(distance > b.radius)) return;
    const sine = ratio(b.radius, distance),
      pupil = ballPupil(b, cell, n);
    if (!volumePrices.has(id)) {
      const length = sqrt(norm2(medium.half.map((x) => 2 * x)))[1];
      volumePrices.set(
        id,
        channels.map((c) =>
          ballVolumePrice(b.clear.radius, b.clear.material.ior, b.clear.material.absorption?.[c], length),
        ),
      );
    }
    const details = [];
    const upper = channels.map((c) =>
      weights.reduce((total, w, i) => {
        if (!w[c] || !medium.scattering[c] || !pupil) return total;
        const cap = times(pupil, lamps[i].envelope?.[c].air ?? 1);
        const work = { i, c, cap };
        const exceptional =
          volumePrices
            .get(id)
            [c]?.({ sine, pupil, peak: medium.scattering[c], mass: bare[i].mass[c] }, work) ?? Infinity;
        const price = Math.min(cap, plus(times(pupil, lamps[i].common[c]), exceptional));
        details.push({ ...work, price });
        return plus(total, times(w[c], price));
      }, 0),
    );
    return { upper, details };
  }
  let profile;
  return {
    prepareTagged(box,n,id) {
      const pencils=[];
      const rest=collect(box,n,id,undefined,undefined,undefined,pencils);
      return {
        pencils:pencils.length,
        departure:(aperture,domain,color,peak)=>projectedDeparture(aperture,domain,color,peak,rest,pencils),
        read(cell,work) {
          if (!channels.every(j=>cell[j]?.[0]>=box[j][0] && cell[j][1]<=box[j][1] &&
              cell[j][0]<=cell[j][1])) return;
          const result=rest.slice();
          for(const q of pencils){
            if(work) work.projections=(work.projections??0)+1;
            const v=q.center.map((x,j)=>sub(x,cell[j]));
            const d2=norm2(v.map(near))[0], D=sqrt(I(Math.max(0,d2)))[0];
            const k=ratio(q.radius,D);
            const axial=dot(v,n);
            if(add(axial,I(q.radius))[1]<=0)continue;
            const h=plus(Math.max(0,axial[1]),q.radius);
            let projected=q.projected;
            if(k<1){
              const s=times(k,k),den=sqrt(I(Math.max(0,sub(one,I(s))[0])))[0];
              projected=Math.min(projected,ratio(times(s,Math.min(1,ratio(h,D))),den));
            }
            for(const c of channels){
              const mass=plus(q.base[c],times(projected,q.disk[c]));
              result[c]=plus(result[c],Math.min(q.cap[c],times(mass,q.transmission[c])));
            }
          }
          return result.map((x,c)=>Math.min(x,terminalPeak[c]));
        },
      };
    },
    throughBallGas,
    // One exterior launch precedes the first interior event. A reset
    // costs no more than the unrestricted redirect continuation. Each
    // oriented line sees at most one crossing of a later planar detector.
    exteriorVariation: geometry.linePower && ((power, brightness) => {
      const lines = geometry.linePower;
      const counts = lines.launches.map(v => plus(1,v));
      return {
        lineMass: channels.map(c => times(power[c],counts[c])),
        projectedLastGas: channels.map(c => lines.projected(power[c],brightness[c],c,counts[c])),
      };
    }),
    openings: compartmentField(geometry.compartments, medium, sides, peak),
    airProfile() {
      return (profile ??= airSourceProfile(
        geometry,
        weights,
        bare?.map((b) => b.line),
        medium,
      ));
    },
    read,
    mean,
    energy,
    peak,
    source,
    terminalPeak,
    materialCeiling,
    limitCovered,
    geometry: {
      covers,
      revisits: geometry.revisits,
      renewal: geometry.renewal,
      donors: donors.length,
      planes: planes.length,
      bodies: bodies.length,
      ...(geometry.brightness && { brightness: geometry.brightness.summary }),
      ...(geometry.linePower && {
        airLines: {
          distance: geometry.linePower.distance,
          pair: geometry.linePower.pair,
          planes: geometry.linePower.planes,
          terminal: geometry.linePower.terminal,
          launches: geometry.linePower.launches,
          projected: bare.map((b) => b.line),
        },
      }),
    },
  };
}
function timesLower(a, b) {
  return a > 0 && b > 0 ? Math.max(0, mul(I(a), I(b))[0]) : 0;
}


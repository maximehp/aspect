import { exact, addQ, subQ, mulQ, divQ, crossQ, dotQ } from '../authored-scalar.js';
import { interval as I, add, mul, div, sqrt, beerEnclosure } from '../elementary-interval.js';
import { sheetChart } from '../sheet-geometry.js';
import { clearBoxFlight } from './convex-flight-clearance.js';
import { sheetSight } from './sheet-sight.js';
import { planarSight } from './planar-sight.js';
import { windowLineSupply } from './window-line-supply.js';
import { confinedAir } from './convex-air-supply.js';

const axes = [0, 1, 2];
const vector = (p) => Array.isArray(p) && p.length === 3 && p.every(Number.isFinite);
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const valid = (b) =>
  b?.length === 2 && b.every(vector) && axes.every((j) => b[0][j] >= 0 && b[0][j] <= b[1][j]);

// A flight carries the same atmospheric emission regardless of which
// instrument reads it. The caller may supply any terminal radiance bounds.
export function airFlight(air, transmission) {
  if (!valid(air)) return;
  return {
    air,
    transmission,
    apply(terminal) {
      if (!valid(terminal)) return;
      return [0, 1].map((e) =>
        axes.map((c) => {
          const emitted = air[e][c],
            incident = terminal[e][c],
            T = transmission[c][e];
          if (!incident || !T) return emitted;
          const passed = T === 1 ? incident : mul(I(incident), I(T))[e];
          return Math.max(0, emitted ? add(I(emitted), I(passed))[e] : passed);
        }),
      );
    },
  };
}

export function roomAirFlight(room, obstacles, field, first, faces) {
  if (!field || !first || !obstacles) return;
  const donations = [];
  if (field.glass)
    for (const surface of field.roomField.surfaces) {
      if (surface.kind !== 'diffuse') continue;
      let charged = false;
      for (const [id, sheet] of room.rectangles.entries()) {
        if (!sheet.emission || !surface.illuminatedStrips?.(id)?.strips.length) continue;
        const read = field.glass.toSheet(surface.id)?.fromSun(surface, id, { returns: true });
        if (!read) continue;
        donations.push({ read, ceiling: charged ? undefined : surface.settledCeiling?.() });
        charged = true;
      }
    }
  return prepareFlights(room, obstacles, field, first, faces, new Map(), [], donations);
}

function prepareFlights(room, obstacles, field, first, faces, openings, residence, donations = [], confined) {
  const settled = field?.roomField.settledAbsorption?.();
  const profile = settled?.airProfile();
  if (!profile || !first || !obstacles) return;
  const medium = room.media[0];
  const sigma = axes.map((c) => add(I(medium.absorption[c]), I(medium.scattering[c])));
  const volume = axes.map((j) => {
    const x = exact(medium.center[j]),
      r = exact(medium.half[j]);
    return [subQ(x, r), addQ(x, r)];
  });
  const matte = field.roomField.matteAirChords();
  const gaps = field.surfaces.flatMap((s) => s.scatteredDonation?.gaps ?? []);
  const sight = sheetSight(room, faces);
  const vacuum = () =>
    airFlight(
      [axes.map(() => 0), axes.map(() => 0)],
      axes.map(() => I(1)),
    );
  function chord(start, delta, hit) {
    // Authored faces and medium boundaries can differ by less than a
    // floating-point spacing. Keep the vacuum portion out of both terms.
    if (!delta.some((x) => x.n)) return;
    let lo = exact(0),
      hi = hit.t;
    for (const j of axes) {
      const l = subQ(volume[j][0], start[j]),
        h = subQ(volume[j][1], start[j]);
      if (!delta[j].n) {
        if (l.n > 0n || h.n < 0n) return vacuum();
        continue;
      }
      const a = divQ(delta[j].n > 0n ? l : h, delta[j]),
        b = divQ(delta[j].n > 0n ? h : l, delta[j]);
      if (subQ(a, lo).n > 0n) lo = a;
      if (!hi || subQ(b, hi).n < 0n) hi = b;
      if (subQ(hi, lo).n <= 0n) return vacuum();
    }
    const at = (t) => start.map((x, j) => I(addQ(x, mulQ(t, delta[j]))));
    if (hit.lower && subQ(hit.lower, hi).n < 0n) {
      if (subQ(hit.lower, lo).n <= 0n) return;
      const a = at(hit.lower),
        b = at(hi);
      return inAir(
        at(lo),
        a.map(([l, h], j) => [Math.min(l, b[j][0]), Math.max(h, b[j][1])]),
      );
    }
    return inAir(at(lo), at(hi));
  }
  function inAir(p, q) {
    const v = q.map((x, j) => sub(x, p[j]));
    const length = sqrt(v.reduce((s, x) => add(s, mul(x, x)), I(0)));
    if (!(length[0] > 0 && Number.isFinite(length[1]))) return;
    const transmission = sigma.map((s, c) => {
      if (!medium.absorption[c] && !medium.scattering[c]) return I(1);
      const tau = mul(s, length);
      return [beerEnclosure(tau[1])[0], beerEnclosure(Math.max(0, tau[0]))[1]];
    });
    if (settled.openings?.dark(p,q)) {
      const zero = axes.map(() => 0);
      return { ...airFlight([zero.slice(), zero.slice()], transmission),
        directLower: zero.slice(), matteLower: zero.slice(), repeatedLower: zero, gasReturnLower: zero.slice() };
    }
    const loss = transmission.map((t) => Math.min(1, sub(I(1), t)[1]));
    const direction = v.map((x) => div(x, length));
    const direct = first.chordLower(p, direction, length[0]);
    if (residence.length) {
      // Distinct first emitters add. The older direct comparison can
      // contain the very same histories, so compare their totals.
      const credit = [0, 0, 0];
      for (const law of residence) {
        const value = law.lower(p, q, length);
        for (const c of axes) if (value[c]) credit[c] = Math.max(0, add(I(credit[c]), I(value[c]))[0]);
      }
      for (const c of axes) direct[c] = Math.max(direct[c], credit[c]);
    }
    // First scattering overlaps the other direct proofs. Later gas-only
    // returns have neither a matte visit nor a crossing between sheets.
    const gas = confined?.chord(p, q, length);
    if (gas) for (const c of axes) direct[c] = Math.max(direct[c], gas.first[c]);
    const {first:reflected,later:returned} = matte.withReturns(p, direction, length[0]);
    // Alternative corridors can contain the same volume histories.
    const repeated = returned.slice();
    for (const gap of gaps) {
      const value = gap.chord(p, direction, length[0]);
      for (const c of axes) repeated[c] = Math.max(repeated[c], value[c]);
    }
    const lowerLight = direct.map((x, c) =>
      x && reflected[c] ? Math.max(0, add(I(x), I(reflected[c]))[0]) : x || reflected[c],
    );
    for (const c of axes)
      if (repeated[c]) lowerLight[c] = Math.max(0, add(I(lowerLight[c]), I(repeated[c]))[0]);
    const upper = profile.upper(p, q, length[1], loss, length[0], false, p);
    const upperLight = settled.openings?.air(p, q, length[1], upper) ?? upper;
    // At least two gas collisions with no matte visit. A selected
    // corridor can overlap the ordinary source, including after edits.
    const airReturns = first.repeatedChord?.(p, q, length);
    const gasReturnLower = axes.map(c => Math.max(airReturns?.[c] ?? 0, gas?.later[c] ?? 0));
    for (const c of axes) {
      const extra = gasReturnLower[c];
      if (extra) lowerLight[c] = Math.max(0, add(I(lowerLight[c]), I(extra))[0]);
    }
    const result = airFlight([lowerLight, upperLight], transmission);
    return result && { ...result, directLower: direct, matteLower: reflected, repeatedLower: repeated, gasReturnLower };
  }
  function observe(start, d, hit, terminal) {
    const flight = chord(start, d, hit);
    if (!flight) return;
    const bounds = flight.apply(terminal);
    if (bounds)
      return {
        air: flight.air,
        transmission: flight.transmission,
        terminal,
        bounds,
        directLower: flight.directLower,
        matteLower: flight.matteLower,
        repeatedLower: flight.repeatedLower,
        gasReturnLower: flight.gasReturnLower,
      };
  }
  const planar = planarSight(room, field, sight, observe, donations);
  function windowLines(emitter, longitudinalAxis) {
    const pane = field.roomField.paneReflection;
    if (!pane || !Number.isInteger(emitter) || !axes.includes(longitudinalAxis)) return;
    const key = emitter + ',' + longitudinalAxis;
    if (!openings.has(key))
      openings.set(key, windowLineSupply(room, obstacles, pane, emitter, longitudinalAxis));
    return openings.get(key);
  }
  return {
    windowLines,
    sphereResponse: planar?.sphereResponse,
    confined,
    withClearAir(domain, illuminated) {
      if (!Array.isArray(domain) || domain.length !== 3 || domain.some((r, j) =>
        !Array.isArray(r) || r.length !== 2 || !r.every(Number.isFinite) || r[0] >= r[1] ||
        subQ(exact(r[0]), volume[j][0]).n < 0n || subQ(volume[j][1], exact(r[1])).n < 0n)) return;
      const corridor = domain.map(r => r.slice());
      if (!clearBoxFlight(corridor, corridor, obstacles)) return;
      if (illuminated !== undefined && (!Array.isArray(illuminated) || illuminated.length !== 3 ||
        illuminated.some((r, j) => !Array.isArray(r) || r.length !== 2 || !r.every(Number.isFinite) ||
          !(corridor[j][0] <= r[0] && r[0] < r[1] && r[1] <= corridor[j][1])))) return;
      const box = (illuminated ?? corridor).map(r => r.slice());
      const window = field.roomField.exteriorMattes?.window.withDirectEmitters();
      const mean = window?.directAirMean(box);
      if (!mean?.some(Boolean)) return;
      const source = confinedAir(box, mean, medium.scattering, sigma, illuminated && corridor);
      return prepareFlights(room, obstacles, field, first, faces, openings, residence, donations, source);
    },
    directGlassOnly() {
      return prepareFlights(room, obstacles, field, first, faces, openings, residence, [], confined);
    },
    withWindowAir(longitudinalAxis) {
      const laws = room.rectangles.flatMap((sheet, i) => {
        if (!sheet.emission) return [];
        const law = windowLines(i, longitudinalAxis)?.airResidence();
        return law ? [law] : [];
      });
      if (laws.length) return prepareFlights(room, obstacles, field, first, faces, openings, laws, donations, confined);
    },
    owners: profile.owners,
    illuminatedRegions: matte.regions,
    shadowCones: matte.shadows,
    between(from, to) {
      if (!vector(from) || !vector(to)) return;
      const start = from.map(exact),
        end = to.map(exact);
      if (clearBoxFlight(start.map(I), end.map(I), obstacles))
        return chord(
          start,
          end.map((x, j) => subQ(x, start[j])),
          { t: exact(1) },
        );
    },
    along(from, direction) {
      if (!vector(from) || !vector(direction) || !direction.some(Boolean)) return;
      const start = from.map(exact),
        d = direction.map(exact);
      const hit = sight?.(start, d);
      if (!hit) return;
      const { id, side, u, v } = hit;
      const surface = field.surface(id, side);
      const result = surface
        ? observe(
            start,
            d,
            hit,
            surface.readUV(
              u,
              v,
              direction.map((x) => -x),
            )?.bounds,
          )
        : planar?.(start, d, hit);
      if (result) return { id, side, ...result };
    },
    toMaterial(from, id, side, u, v) {
      if (
        !vector(from) ||
        !Number.isInteger(id) ||
        ![1, -1].includes(side) ||
        ![u, v].every((x) => Number.isFinite(x) && Math.abs(x) < 1)
      )
        return;
      const surface = field.surface(id, side);
      if (surface?.kind !== 'diffuse') return;
      const chart = sheetChart(room.rectangles[id]),
        start = from.map(exact);
      const end = chart.center.map((x, j) =>
        addQ(x, addQ(mulQ(exact(u), chart.axisU[j]), mulQ(exact(v), chart.axisV[j]))),
      );
      const n = crossQ(chart.axisU, chart.axisV);
      if (
        BigInt(side) *
          dotQ(
            n,
            start.map((x, j) => subQ(x, end[j])),
          ).n <=
        0n
      )
        return;
      if (!clearBoxFlight(start.map(I), end.map(I), obstacles, id)) {
        const hit = sight?.(
          start,
          end.map((x, j) => subQ(x, start[j])),
        );
        if (hit?.id !== id || hit.side !== side || hit.t.n !== hit.t.d) return;
      }
      // Lambertian radiance is constant on the outward hemisphere.
      const axis = n.findIndex((x) => x.n);
      const wo = axes.map((j) => (j === axis ? side * (n[j].n > 0n ? 1 : -1) : 0));
      return observe(
        start,
        end.map((x, j) => subQ(x, start[j])),
        { t: exact(1) },
        surface.readUV(u, v, wo)?.bounds,
      );
    },
  };
}

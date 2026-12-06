// Straight finite-emitter supply through an axial pane into a homogeneous
// medium. Certified umbras remove only light blocked for the entire emitter.
// The returned multiple-scattering interval stops at the next material surface.
import { exact, addQ, subQ, mulQ, divQ, absQ, crossQ, dotQ } from '../authored-scalar.js';
import { interval, add, mul, div, sqrt, hypotOne, pi, angle, beerEnclosure } from '../elementary-interval.js';
import { prepareWindowFlight } from './window-first-flight.js';
import { windowEntryPower } from './window-entry-power.js';
import { volumeCollisionResponse } from './volume-collision-response.js';
import { mirrorExternalDrive } from './mirror-external-drive.js';
import { mirrorBacking } from './mirror-backing.js';
import { mirrorAirReturn } from './mirror-air-return.js';
import { clearAirVolume } from './clear-air-volume.js';

const q = exact,
  zero = q(0),
  axes = [0, 1, 2];
const cmp = (a, b) => Math.sign(Number(a.n * b.d - b.n * a.d));
const min = (arr) => arr.reduce((a, b) => (cmp(a, b) < 0 ? a : b));
const max = (arr) => arr.reduce((a, b) => (cmp(a, b) > 0 ? a : b));
const line = (b, m = zero) => ({ b, m });
const value = (l, x) => addQ(l.b, mulQ(l.m, x));
const diff = (a, b) => add(a, [-b[1], -b[0]]);
const rgb = (a) => a?.length === 3 && a.every((v) => Number.isFinite(v) && v >= 0);

// Cut only at physical edge crossings. Each slab has a certified integral
// even when two computed crossing depths coalesce or change order in binary64.
function sectionVolume(bands, end) {
  const upperEnd = interval(end)[1],
    lowerEnd = Math.max(0, interval(end)[0]);
  if (!end.n) return [0, 0];
  const edges = bands.map((s) =>
    s.map((lines) => lines.map((l) => ({ b: interval(l.b), m: interval(l.m) }))),
  );
  const events = [0, lowerEnd, upperEnd];
  const at = (l, x) => add(l.b, mul(l.m, interval(x)));
  for (const sides of edges) {
    const lines = sides.flat();
    for (let i = 0; i < lines.length; i++)
      for (const b of lines.slice(i + 1)) {
        const a = lines[i],
          x = (a.b[0] - b.b[0]) / (b.m[0] - a.m[0]);
        if (x > 0 && x < upperEnd) events.push(x);
      }
  }
  events.sort((a, b) => a - b);
  let volume = interval(0);
  for (let i = 1; i < events.length; i++) {
    const a = events[i - 1],
      b = events[i];
    if (a === b) continue;
    const mid = (a + b) / 2;
    const widths = edges.map(([lo, hi]) => {
      const lower = lo.reduce((l, r) => (at(l, mid)[0] > at(r, mid)[0] ? l : r));
      const upper = hi.reduce((l, r) => (at(l, mid)[1] < at(r, mid)[1] ? l : r));
      const ends = [a, b].map((t) => {
        // A single upper/lower edge pair majorizes the true width.
        const raw = diff(at(upper, t), at(lower, t))[1];
        const floor = diff(
          interval(Math.min(...hi.map((l) => at(l, t)[0]))),
          interval(Math.max(...lo.map((l) => at(l, t)[1]))),
        )[0];
        return [floor, Math.max(0, raw)];
      });
      // min(high)-max(low) is concave; the chord between two positive
      // lower endpoints bounds the width from below throughout the slab.
      const loss = Math.max(0, ...ends.map((w) => -w[0]));
      for (const w of ends) w[0] = b > lowerEnd ? 0 : Math.max(0, w[0]);
      return { ends, loss };
    });
    const [
      {
        ends: [u, v],
        loss: lu,
      },
      {
        ends: [s, t],
        loss: ls,
      },
    ] = widths;
    const area = div(add(add(mul(u, s), mul(v, t)), mul(add(u, v), add(s, t))), interval(6));
    // At a zero-width crossing, a rounded negative endpoint can move the
    // lower chord up by at most its deficit. Bound the product change.
    const penalty = add(
      mul(interval(lu), interval(Math.max(s[0], t[0]))),
      mul(interval(ls), interval(Math.max(u[0], v[0]))),
    );
    area[0] = Math.max(0, diff(area, penalty)[0]);
    volume = add(volume, mul(diff(interval(b), interval(a)), area));
  }
  return [Math.max(0, volume[0]), volume[1]];
}

function signedPlane(l, side) {
  const slope = interval(l.m);
  return { slope, base: interval(l.b), norm: hypotOne(slope)[1], side };
}
function clearance(plane, x, y) {
  const gap = diff(y, add(plane.base, mul(plane.slope, x)));
  return Math.max(0, div(interval(plane.side > 0 ? gap[0] : -gap[1]), interval(plane.norm))[0]);
}

export function scatteredAperture(room, emitter, aperture, prepared, airCoverage, obstacles) {
  const flight=prepared??prepareWindowFlight(room,emitter,aperture);
  if (!flight)return;
  const {pane,medium,chart,Q,gate,k,g,sign,transverse,depth,box,end,cores,
    gateArea,shutterMeasure,bodyDiagonal,sigma,residence}=flight;
  const sourceIntervals = Q.map((p) => ({ position: p.map(interval), depth: interval(depth(p)) }));
  const project = (e, j, upper) => {
    // p is beyond e. For the complete convex source the extreme slope
    // is attained at a vertex because the denominator has a fixed sign.
    const dimension = interval(e[j]),
      level = interval(depth(e)),
      side = upper ? 1 : 0;
    const ranges = sourceIntervals.map((s) => div(diff(dimension, s.position[j]), diff(level, s.depth)));
    const slope = upper ? Math.max(...ranges.map((v) => v[1])) : Math.min(...ranges.map((v) => v[0]));
    const intercept = diff(dimension, mul(level, interval(slope)))[side];
    // (s-depth(e)) is nonnegative. Outward rounding the slope first
    // and then its intercept gives one valid line at every later depth.
    if (Number.isFinite(slope) && Number.isFinite(intercept)) return line(q(intercept), q(slope));
    // An almost coincident physical source can defeat binary64 division.
    const slopes = Q.map((s) => divQ(subQ(e[j], s[j]), subQ(depth(e), depth(s))));
    const m = upper ? max(slopes) : min(slopes);
    return line(subQ(e[j], mulQ(m, depth(e))), m);
  };
  const beam = transverse.map((j) =>
    [false, true].map((upper) => {
      const edge = (upper ? max : min)(gate.map((p) => p[j]));
      return project(
        gate.find((p) => !cmp(p[j], edge)),
        j,
        upper,
      );
    }),
  );
  const roomBands = beam.map((s, t) => s.map((l, side) => [l, line(box[transverse[t]][side])]));
  const supportPlanes = beam.map(([lo, hi]) => [signedPlane(lo, -1), signedPlane(hi, 1)]);
  const shadows=[];
  for(const {z,core,loZ,hiZ} of cores){
    const bands = transverse.map((j) =>
      [false, true].map((upper) => {
        if (j === z)
          return core.map((p) => {
            const e = [...p];
            e[z] = upper ? hiZ : loZ;
            return project(e, j, !upper);
          });
        const candidates = core.map((e) => project(e, j, !upper));
        // Any pair of core vertices suffices. Choose the widest guaranteed
        // interval at the gate; retain those vertices throughout the volume.
        return [candidates.reduce((a, b) => (cmp(a.b, b.b) * (upper ? 1 : -1) > 0 ? a : b))];
      }),
    );
    shadows.push(bands);
  }
  // Sum only shadows with disjoint interiors over the complete room depth.
  // Overlapping shadows remain eligible for local distance certificates.
  const disjoint = (a, b) =>
    a.some((s, j) =>
      [false, true].some((swap) => {
        const [left, right] = swap ? [b[j], s] : [s, b[j]];
        return left[1].some((l) =>
          right[0].some((r) => [zero, end].every((t) => cmp(value(l, t), value(r, t)) <= 0)),
        );
      }),
    );
  const counted = [];
  let volume = sectionVolume(roomBands, end),
    unshadowed = volume;
  for (const shadow of shadows)
    if (counted.every((other) => disjoint(other, shadow))) {
      const clipped = roomBands.map((s, j) => s.map((a, i) => a.concat(shadow[j][i])));
      const blocked = sectionVolume(clipped, end);
      if (blocked[0] > 0) {
        volume = diff(volume, blocked);
        counted.push(shadow);
      }
    }
  const umbras = shadows.map((b) =>
    b.map((s) => s.map((edges, i) => edges.map((l) => signedPlane(l, i ? -1 : 1)))),
  );
  const body = box.reduce((v, [l, h]) => mulQ(v, subQ(h, l)), q(1));
  const squaredGap = axes.reduce((v, i) => {
    const h = max([zero, subQ(box[i][0], max(Q.map((p) => p[i]))), subQ(min(Q.map((p) => p[i])), box[i][1])]);
    return addQ(v, mulQ(h, h));
  }, zero);
  const areaVector = crossQ(chart.axisU, chart.axisV);
  const area = mul(interval(4), sqrt(interval(dotQ(areaVector, areaVector))));
  // The apparent solid angle is bounded by area/minimum squared separation.
  const fraction = squaredGap.n
    ? Math.min(0.5, div(area, mul(mul(interval(4), pi), interval(squaredGap)))[1])
    : 0.5;
  const unitPeak = medium.scattering.map((s, i) =>
    !s || !fraction || !pane.material.transmittance[i]
      ? 0
      : mul(
          mul(interval(Math.min(1, div(interval(s), sigma[i])[1])), interval(fraction)),
          interval(pane.material.transmittance[i]),
        )[1],
  );
  // Bound the source's total power once at the window. Rearrangement of
  // any nonnegative density with both a height and a mass constraint uses
  // at most mass/height of completely bright volume.
  const halfWidths = transverse.map((j) =>
    interval(divQ(subQ(max(gate.map((p) => p[j])), min(gate.map((p) => p[j]))), q(2))),
  );
  const entry = windowEntryPower(flight.entry,shadows,cores);
  const fluxDensity = sigma.map((s, i) => mul(mul(mul(interval(4), pi), s), interval(unitPeak[i])));
  const unitFlux = sigma.map((s, i) => {
    if (!unitPeak[i]) return 0;
    const gateGain = interval(entry.power[i]);
    const absorb = diff(interval(1), beerEnclosure(mul(s, bodyDiagonal)[1]));
    let meanLoss = absorb;
    if (residence && gateGain[0]>0) {
      const mean = div(interval(residence.moment[i]),gateGain);
      const joint = diff(interval(1),beerEnclosure(mul(s,mean)[1]));
      meanLoss = interval(Math.min(meanLoss[1],joint[1]));
    }
    const transmitted = mul(gateGain, mul(div(interval(medium.scattering[i]), s), meanLoss));
    return Math.min(mul(fluxDensity[i], interval(volume[1]))[1], transmitted[1]);
  });
  const equivalentVolume = unitFlux.map((w, i) =>
    w ? Math.min(volume[1], div(interval(w), fluxDensity[i])[1]) : 0,
  );
  const op = volumeCollisionResponse(
    medium.scattering,
    medium.absorption,
    interval(body)[1],
    equivalentVolume,
  );
  if (!op) return;
  const gateCoord = interval(g),
    polarity = Number(sign.n);
  const blocks = obstacles?.filter((_,i)=>i!==emitter && i!==aperture);
  const lit = clearAirVolume(room, emitter, aperture, k, polarity, blocks);
  const firstExtent = box.map((r, j) => {
    if (j === k) return polarity > 0 ? [max([r[0], g]), r[1]] : [r[0], min([r[1], g])];
    const [lo, hi] = beam[transverse.indexOf(j)];
    return [max([r[0], min([lo.b, value(lo, end)])]), min([r[1], max([hi.b, value(hi, end)])])];
  });
  function distance(points) {
    const coords = points.map((p) => ({ x: mul(interval(polarity), diff(interval(p[k]), gateCoord)), p }));
    const entire = (f) => Math.min(...coords.map(f));
    let d = Math.max(
      0,
      entire(({ x }) => -x[1]),
    );
    transverse.forEach((j, t) => {
      for (const plane of supportPlanes[t])
        d = Math.max(
          d,
          entire(({ x, p }) => clearance(plane, x, interval(p[j]))),
        );
    });
    for (const shadow of umbras) {
      let inner = entire(({ x }) => x[0]);
      for (let t = 0; inner > d && t < 2; t++)
        for (const edges of shadow[t])
          for (const plane of edges) {
            inner = Math.min(
              inner,
              entire(({ x, p }) => clearance(plane, x, interval(p[transverse[t]]))),
            );
            if (inner <= d) break;
          }
      d = Math.max(d, inner);
    }
    return d;
  }
  const valid = (p) => p?.length === 3 && p.every(Number.isFinite);
  const planes=(rows,sense)=>rows.flatMap((list,t)=>list.flat().map(p=>({...p,j:transverse[t],sense:sense*p.side})));
  const firstScatterSupport={k,polarity,gate:gateCoord,end:interval(end)[1],
    box:box.map(([l,h])=>[interval(l)[0],interval(h)[1]]),inner:box.map(([l,h])=>[interval(l)[1],interval(h)[0]]),beam:planes(supportPlanes,-1),umbra:umbras.map(s=>planes(s,1))};
  const coverage = airCoverage?.().forGate(pane);
  function withPower(spectrum) {
    if (!rgb(spectrum)) throw TypeError('Expected a nonnegative finite RGB emitter spectrum');
    const power = spectrum.slice();
    const scaled = (values, index) =>
      values.map((v, i) => (!v || !power[i] ? 0 : Math.max(0, mul(interval(v), interval(power[i]))[index])));
    const localFlight = flight.planesFor(power);
    const entryUpper = scaled(entry.power,1);
    function firstInSlab(axis,side,plane,height) {
      const b=flight.entry.planeBeam;
      if(!b || !height)return height?firstCollision[1].slice():[0,0,0];
      const near = axis===k ? gateCoord :
        [b.frame[transverse.indexOf(axis)][0][0],b.frame[transverse.indexOf(axis)][1][1]];
      const velocity = axis===k ? interval(polarity) : mul(interval(polarity),b.slopes[transverse.indexOf(axis)]);
      const towards=mul(interval(side),velocity);
      const offset=mul(interval(side),diff(near,plane));
      if(offset[1]<0 && towards[1]<=0)return [0,0,0];
      const abs=Math.max(0,velocity[0],-velocity[1]);
      const len=abs>0?Math.min(bodyDiagonal[1],div(mul(interval(height),interval(b.norm)),interval(abs))[1]):bodyDiagonal[1];
      return firstCollision[1].map((v,c)=>{
        if(!v || !medium.scattering[c])return 0;
        const absorb=diff(interval(1),beerEnclosure(mul(sigma[c],interval(len))[1]));
        return Math.min(v,mul(interval(entryUpper[c]),mul(div(interval(medium.scattering[c]),sigma[c]),absorb))[1]);
      });
    }
    const peak = scaled(unitPeak, 1);
    const amplitude = scaled(
      medium.scattering.map((s, i) =>
        s ? mul(div(interval(s), sigma[i]), interval(pane.material.transmittance[i]))[1] : 0,
      ),
      1,
    );
    const vector=axes.map(j=>j===k ? interval(polarity) : entry.slopes[transverse.indexOf(j)].map(x=>-x).reverse());
    let scatteredCrossing, interaction;
    const cutDensities=new Map();
    function crossingDensity(axis,side) {
      const key=axis*2+(side>0?1:0);
      if(cutDensities.has(key))return cutDensities.get(key);
      const slope=mul(interval(side),vector[axis])[1];
      const angle=Math.min(pi[1],Math.max(0,mul(interval(Math.max(0,slope)),interval(entry.cone))[1]));
      interaction??=sigma.map(s=>diff(interval(1),beerEnclosure(mul(s,bodyDiagonal)[1]))[1]);
      // Crossing before the first birth can supply this component only if
      // that photon subsequently scatters. For a previous birth, integrate
      // the complete bounded atmospheric radiance over the incident half-space.
      scatteredCrossing??=op.gains(0).map((g,c)=>!peak[c]?0:mul(pi,mul(interval(peak[c]),
        mul(add(interval(1),interval(g.all)),interval(interaction[c]))))[1]);
      const density=power.map((w,c)=>{
        if(!w||!medium.scattering[c])return 0;
        const direct=mul(interval(w),mul(interval(pane.material.transmittance[c]),
          mul(interval(angle),mul(div(interval(medium.scattering[c]),sigma[c]),interval(interaction[c])))));
        return add(direct,interval(scatteredCrossing[c]))[1];
      });
      cutDensities.set(key,density);
      return density;
    }
    const floorPower = lit?.region?.mass.map((m, i) =>
      Math.max(0, mul(mul(mul(interval(4), pi), sigma[i]), interval(m))[0]),
    ) ?? [0, 0, 0];
    const firstCollision = [scaled(floorPower,0),scaled(unitFlux,1)];
    function evaluate(points, chord, includeLower) {
      const d = distance(points),
        gain = op.gains(d);
      const later = peak.map((v, i) => (v ? mul(interval(v), interval(gain[i].all))[1] : 0));
      let direct = [0, 0, 0];
      if (!(d > 0)) {
        const h = Math.max(
          0,
          Math.min(...points.map((p) => mul(interval(polarity), diff(interval(p[k]), gateCoord))[0])),
        );
        let solidFraction = 0.5;
        if (h > 0) {
          // An axial rectangle subtends its largest angle on its centre
          // normal. The kernel decreases in both transverse coordinates.
          const h2 = mul(interval(h), interval(h)),
            [w, v] = halfWidths;
          const den = mul(interval(h), sqrt(add(h2, add(mul(w, w), mul(v, v)))));
          if (den[0] > 0) solidFraction = Math.min(0.5, div(angle(div(mul(w, v), den)), pi)[1]);
        }
        direct = peak.map((v, i) =>
          v ? Math.min(v, mul(interval(solidFraction), interval(amplitude[i]))[1]) : 0,
        );
      }
      const directLower = lit && includeLower && !(d > 0) ? scaled(lit.directOver(points), 0) : [0, 0, 0];
      const laterLower = lit && includeLower ? scaled(lit.laterOver(points), 0) : [0, 0, 0];
      if (!chord) return { distance: d, direct, directLower, later, laterLower };
      const weight = sigma.map((s) =>
        Math.min(1, diff(interval(1), beerEnclosure(mul(interval(chord[1]), s)[1]))[1]),
      );
      const lower =
        chord[0] > 0
          ? sigma.map((s) => Math.max(0, diff(interval(1), beerEnclosure(mul(interval(chord[0]), s)[0]))[0]))
          : [0, 0, 0];
      return {
        distance: d,
        direct: direct.map((v, i) => v && mul(interval(v), interval(weight[i]))[1]),
        directLower: directLower.map((v, i) => v && Math.max(0, mul(interval(v), interval(lower[i]))[0])),
        laterLower: laterLower.map((v, i) => v && Math.max(0, mul(interval(v), interval(lower[i]))[0])),
        later: later.map((v, i) => v && mul(interval(v), interval(weight[i]))[1]),
      };
    }
    function bound(a, b) {
      if (!valid(a) || (b && !valid(b))) throw TypeError('Expected finite spatial endpoints');
      if (!b) {
        const field = evaluate([a], undefined, true);
        if (localFlight && field.direct.some(x=>x>0)) {
          const local = localFlight.airSource(a);
          if(local) {
            field.direct = field.direct.map((x,c)=>Math.min(x,local.power[1][c]));
            field.directLower = field.directLower.map((x,c)=>Math.max(x,local.power[0][c]));
          }
        }
        return field;
      }
      const delta = a.map((v, j) => diff(interval(v), interval(b[j])));
      const chord = sqrt(delta.reduce((s, x) => add(s, mul(x, x)), interval(0)));
      return evaluate([a, b], chord, true);
    }
    function pencil(a, b, includeLower = true) {
      const box = (v) =>
        v?.length === 3 && v.every((r) => r?.length === 2 && r.every(Number.isFinite) && r[1] >= r[0]);
      if (!box(a) || !box(b)) return;
      const extremes = (v) => Array.from({ length: 8 }, (_, i) => v.map((r, k) => r[(i >> k) & 1]));
      // Every signed halfspace is affine on the convex hull of both boxes.
      // The corner extrema apply to all chords and require no transport rays.
      const endpoints = [...extremes(a), ...extremes(b)];
      const delta = a.map((r, j) => diff(r, b[j]));
      const chord = sqrt(
        delta.reduce((s, x) => {
          const abs = [Math.max(0, x[0], -x[1]), Math.max(-x[0], x[1])];
          return add(s, mul(abs, abs));
        }, interval(0)),
      );
      return { ...evaluate(endpoints, chord, includeLower), length: chord };
    }
    function matteUnit(receiver, patch, axis, orientation) {
      const low = lit?.matte ? scaled(lit.matte(receiver, patch, axis, orientation), 0) : [0, 0, 0];
      const corners = Array.from({ length: 8 }, (_, i) => patch.map((r, k) => r[(i >> k) & 1]));
      const within = patch.every((r, j) => cmp(q(r[0]), box[j][0]) >= 0 && cmp(q(r[1]), box[j][1]) <= 0);
      const gap = distance(corners);
      const height = (ext) => {
        const e = orientation > 0 ? 1 : 0,
          delta = subQ(ext[axis][e], q(patch[axis][1 - e]));
        if (orientation * cmp(delta, zero) <= 0) return 0;
        return interval(absQ(delta))[1];
      };
      const projected = op.matteGain(gap, height(firstExtent), height(box), bodyDiagonal[1], within);
      const gain = op.gains(gap),
        uniform = op.gains(0);
      const high = peak.map((v, i) => {
        if (!v) return 0;
        const maxChord = diff(interval(1), beerEnclosure(mul(sigma[i], bodyDiagonal)[1]));
        const cap = Math.min(
          projected[i] ? mul(interval(v), interval(projected[i]))[1] : 0,
          mul(mul(interval(v), add(interval(1), interval(uniform[i].all))), maxChord)[1],
        );
        if (!within) return cap;
        // In an air chord the matte incident integral uses the same Green
        // kernel as the next isotropic collision, with one positive cosine.
        const isotropic = mul(interval(v), interval(gain[i].all));
        return Math.min(
          cap,
          div(mul(mul(interval(4), sigma[i]), isotropic), interval(medium.scattering[i]))[1],
        );
      });
      return [low, high];
    }
    return {
      bound,
      sourceOver: (corners) => evaluate(corners, undefined, true),
      pencil,
      matteUnit,
      mirrorReturns(index) {
        return mirrorAirReturn(
          room.rectangles[index],
          medium,
          interval(body)[1],
          equivalentVolume,
          peak,
          op,
          distance,
          lit,
          power,
          index,
          (mirror) =>
            mirrorExternalDrive({
              obstacles:blocks,
              room,
              emitter,
              aperture,
              index,
              k,
              polarity,
              gateCoord,
              mirror,
              power,
              spectrum: amplitude,
              bodyVolume: interval(body)[1],
              medium,
              sigma,
              sourceRange: Q.map((p) => p.map(interval)),
              sourceArea: area,
              gateRange: gate.map((p) => p.map(interval)),
              gateArea,
              gateInAir: gate.every((p) =>
                axes.every((j) => cmp(p[j], box[j][0]) >= 0 && cmp(p[j], box[j][1]) <= 0),
              ),
            }),
          () => mirrorBacking(room, index),
        );
      },
      withPower,
      get power() {
        return power.slice();
      },
      peak: peak.slice(),
      // The radial response is collision number density. Dividing by
      // scattering per metre gives scalar fluence at the sheet. Both
      // terms use the same peak and mass of the physical first source.
      firstScatterExtent:firstExtent.map(([l,h])=>[interval(l)[0],interval(h)[1]]),
      airFluenceAt(corners){
        const d=distance(corners),g=op.gains(d),heights=scaled(fluxDensity.map(r=>r[1]),1);
        return g.map((row,i)=>{
          const density=heights[i];
          if(!density)return {direct:0,later:0,distance:d};
          const factor=div(interval(density),interval(medium.scattering[i]))[1];
          return {direct:mul(interval(factor),interval(row.first))[1],
            later:mul(interval(factor),interval(row.higher))[1],distance:d};
        });
      },
      firstFlightLines: {vector,entryPower:entryUpper.slice()},
      compartmentAtSheet:(sheet,side)=>coverage?.sheet(sheet,side,crossingDensity),
      excludesAirRay:(p,d)=>coverage?.darkRay(p,d),
      firstCollisionPower: firstCollision,
      firstInSlab,
      firstScatterSupport,
      fullBeam:lit?.fullBeam && {...lit.fullBeam,floor:scaled(lit.fullBeam.floor,0)},
      firstScatterDomain:lit?.firstScatterDomain && {...lit.firstScatterDomain,floor:scaled(lit.firstScatterDomain.floor,0)},
      entryPowerUpper: entryUpper.slice(),
      entryOpenArea: entry.openArea,
      shutterMeasure,
      sourceShutter: entry.sourceShutter,
      planesInClosedRoom: limits=>flight.planesFor(power,limits),
      firstFlightPlanes: localFlight,
      transverseOpening: entry.transverseOpening,
      firstFlightResidence: residence,
      entryProjectedAngle: entry.projectedAngle,
      entryShadow: entry.shadow,
      equivalentVolume: equivalentVolume.slice(),
      lit: lit && {
        center: lit.center?.slice(),
        radius: lit.radius,
        firstBall:lit.firstBall && {box:lit.firstBall.box,response:lit.firstBall.response,power:scaled(lit.firstBall.power,0)},
        inner: lit.inner && scaled(lit.inner, 0),
        obstacles: lit.obstacles,
        region: lit.region && { ...lit.region, mass: scaled(lit.region.mass, 0) },
      },
      bodyVolume: interval(body)[1],
      supportVolume: volume[1],
      beamVolume: unshadowed[1],
      shadows: umbras.length,
      disjointShadows: counted.length,
    };
  }
  return withPower(room.rectangles[emitter].emission[0].rgb);
}

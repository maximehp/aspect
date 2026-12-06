// The same distance comparison serves a wall, an onward aperture and
// a continuous flight in air. Exterior histories may leave and re-enter
// arbitrarily often. Charge the actual inward radiance at every opening.
import { interval as I, add, mul, div, sqrt } from '../elementary-interval.js';
import { airCompartments } from './air-compartment.js';
import { compartmentColor, sealedMatteBoxes } from './sealed-matte-region.js';
import { openMatteCompartments } from './open-matte-compartment.js';
import { meanDistanceCap } from './air-source-profile.js';
import { flightPoint } from './flight-admission.js';
const axes = [0, 1, 2];
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const times = (a, b) => (a && b ? mul(I(a), I(b))[1] : 0);
const dot = (a, b) => a.reduce((s, x, j) => add(s, mul(x, b[j])), I(0));

// Inscribe the common interval of a flight in the physical chamber.
// Charge uncertain endpoint lengths at the full passive ceiling.
function inside(p, q, box) {
  let lo = 0,
    hi = 1;
  for (const j of axes)
    for (const e of [0, 1]) {
      const gap = (x) => (e ? sub(I(box[j][1]), x[j])[0] : sub(x[j], I(box[j][0]))[0]);
      const a = gap(p),
        b = gap(q);
      if (a <= 0 && b <= 0) return;
      if (a <= 0) lo = Math.max(lo, div(I(-a), sub(I(b), I(a)))[1]);
      if (b <= 0) hi = Math.min(hi, div(I(a), sub(I(a), I(b)))[0]);
      if (!(hi > lo)) return;
    }
  return { p: flightPoint(p, q, lo), q: flightPoint(p, q, hi), width: sub(I(hi), I(lo)) };
}

// Any supporting direction gives an affine distance minorant. Choose
// it from the midpoint, then verify its norm and both endpoint gaps.
function separation(p, q, box) {
  const a = box.map(([l, h], j) => {
    const x = (p[j][0] + q[j][0]) / 2;
    return I(x - Math.max(l, Math.min(h, x)));
  });
  const norm = sqrt(dot(a, a));
  if (!(norm[0] > 0)) return [0, 0];
  return [p, q].map(
    (x) =>
      div(
        dot(
          a,
          x.map((v, j) => sub(v, box[j])),
        ),
        norm,
      )[0],
  );
}
// Every candidate lies between opaque panel coordinates. Exterior lamps
// disjoint from their hull cannot touch a chamber. The cut object certifies
// the panel geometry. Recheck materials, hazards and gas before sharing.
const interiors = new WeakMap();
function chamberKey(room, obstacles) {
  if (!obstacles || room.media.length !== 1) return;
  const panels = obstacles.filter((o) => o.receiver !== undefined && !room.rectangles[o.receiver].emission);
  if (!panels.length) return;
  const hull = axes.map((j) => [
    Math.min(...panels.map((o) => o[j][0])),
    Math.max(...panels.map((o) => o[j][1])),
  ]);
  const stops = obstacles.flatMap((o) => {
    const sheet = room.rectangles[o.receiver];
    if (sheet?.emission && hull.some(([l, h], j) => o[j][1] < l || o[j][0] > h)) return [];
    return [[o, o.receiver, !!sheet?.emission, sheet?.material?.kind, sheet && compartmentColor(sheet)]];
  });
  const { center, half, absorption, scattering, phase, anisotropy, emission } = room.media[0];
  return JSON.stringify([
    center,
    half,
    absorption,
    scattering,
    phase,
    anisotropy,
    !!emission,
    !!room.lampRGB?.some(Boolean),
    stops,
    [...(room.solids ?? []), ...(room.roundedBoxes ?? [])].some((o) => o.emission),
  ]);
}
export function compartmentGeometry(room, obstacles, coverage) {
  const cuts = coverage?.() ?? airCompartments(room);
  const key = chamberKey(room, obstacles);
  const prior = interiors.get(cuts);
  if (key && prior?.key === key) return prior.geometry;
  const additional = cuts.openingBoxes();
  const chambers = openMatteCompartments(room, obstacles, additional);
  const sealed = sealedMatteBoxes(room, obstacles).map((box) => box.map(([l, h]) => [I(l)[1], I(h)[0]]));
  const geometry = { chambers, sealed };
  if (key) interiors.set(cuts, { key, geometry });
  return geometry;
}
export function compartmentField({ chambers, sealed }, medium, sides, peak) {
  if (!chambers.length && !sealed.length) return;

  const sigma = axes.map((c) => add(I(medium.scattering[c]), I(medium.absorption[c])));
  const emissivity = axes.map((c) => times(medium.scattering[c], peak[c]));
  const walls = new Map();
  const fields = chambers.map((chamber) => {
    const read = chamber.bind(peak, peak, peak);
    for (const s of sides) {
      const d = s.lamps[0]?.t.d;
      if (s.law || !d || !s.within) continue;
      const surface = chamber.select(d);
      if (!surface) continue;
      const key = s.id + ',' + s.side;
      if (!walls.has(key)) walls.set(key, []);
      walls.get(key).push({ surface, read, color: s.color });
    }
    const radius = read.renewal.map((v, c) =>
      v && emissivity[c] > 0 ? sqrt(div(mul(sigma[c], I(v.volume)), I(emissivity[c])))[1] : Infinity,
    );
    return { chamber, radius };
  });
  return {
    count: fields.length,
    apertures: chambers.map(({ openFaces, openingArea }) => ({ openFaces, openingArea })),
    sealed: sealed.length,
    // A clear physical chord cannot cross the opaque enclosure. A strict
    // interior midpoint therefore certifies its entire open length.
    dark(p, q) {
      if (!sealed.length) return false;
      const mid = flightPoint(p, q, 0.5);
      return sealed.some((box) => box.every(([l, h], j) => mid[j][0] > l && mid[j][1] < h));
    },
    wall(id, side, cell, upper) {
      for (const { surface, read, color } of walls.get(id + ',' + side) ?? []) {
        if (!surface.contains(cell)) continue;
        const cap = read(surface.geometry(cell), color);
        upper = upper.map((v, c) => Math.min(v, cap[c]));
      }
      return upper;
    },
    air(p, q, length, upper) {
      for (const { chamber, radius } of fields) {
        const part = inside(p, q, chamber.inner);
        if (!part) continue;
        const gaps = chamber.pieces.map((t) => separation(part.p, part.q, t.face));
        upper = upper.map((v, c) => {
          if (!emissivity[c]) return 0;
          if (!Number.isFinite(radius[c]) || !(radius[c] > 0)) return v;
          // Distance to a union is a minimum. Sum the positive capped
          // responses to dominate their maximum, even for disjoint gaps.
          let fraction = sub(I(1), part.width);
          for (const [a, b] of gaps)
            fraction = add(fraction, mul(part.width, I(meanDistanceCap(a, b, radius[c]))));
          const cap = times(times(length, emissivity[c]), Math.min(1, fraction[1]));
          return Number.isFinite(cap) ? Math.min(v, cap) : v;
        });
      }
      return upper;
    },
  };
}

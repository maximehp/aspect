// A unit source can exceed the common redistribution ceiling only in
// directions reaching the source or a redirect before any reset. A plate
// consumes only its reflected fraction. Straight transmission keeps going.
import { interval as I, add, mul, div, sqrt, pi, logRatio, beerEnclosure } from '../elementary-interval.js';
import { finitePupilMeasure } from './finite-pupil-measure.js';
const axes = [0, 1, 2],
  one = I(1),
  sub = (a, b) => add(a, [-b[1], -b[0]]);
const sum = (x, y) => (x && y ? add(I(x), I(y))[1] : x || y);
const times = (x, y) => (x && y ? mul(I(x), I(y))[1] : 0);
const sq = (x) => mul(I(x), I(x));
function gap(a, b) {
  return Math.max(
    0,
    sqrt(
      a.reduce((v, r, j) => {
        const d = sub(r, b[j]);
        return add(v, sq(Math.max(0, d[0], -d[1])));
      }, I(0)),
    )[0],
  );
}
function pupil(o, d) {
  const den = sq(d)[0];
  return den > 0 ? Math.min(o.cap, div(I(o.scale), I(den))[1]) : o.cap;
}
// At a common point let i be the closest enclosing box, at distance t.
// Every j is at least max(t,Dij-t) away. On each active branch the
// sum of capped inverse squares is convex. Its maximum is at zero,
// a nearest-distance switch, or a cap switch. Beyond all switches the
// sum decreases. Use lower separations and bracket all switch locations.
export function packedPupil(items) {
  let upper = 0,
    events = 0;
  const radii = items.map((o) => sqrt(div(I(o.scale), I(o.cap))));
  for (const [i, a] of items.entries()) {
    const distances = items.map((b) => I(gap(a.box, b.box)));
    const cuts = [I(0), radii[i]];
    for (const [j, d] of distances.entries())
      if (i !== j) cuts.push(mul(d, I(0.5)), radii[j], sub(d, radii[j]));
    for (const t of cuts) {
      if (t[1] < 0) continue;
      events++;
      let value = 0;
      for (const [j, b] of items.entries())
        value = sum(value, pupil(b, Math.max(0, t[0], sub(distances[j], t)[0])));
      upper = Math.max(upper, value);
    }
  }
  return { upper: Math.min(1, upper), events };
}
function projected(box) {
  const d = box.map(([l, h]) => sub(I(h), I(l)));
  return axes.reduce((s, j) => add(s, mul(d[j], d[(j + 1) % 3])), I(0))[1];
}
// Affine upper on rho times the expectation when at most p of its
// angular probability can exceed B. Include all later visits by solving
// a common supersolution across every pair of material and air laws.
export function resetBalance(material, air, s) {
  const law = ([rho, p]) => [times(rho, p), times(rho, Math.max(0, sub(one, I(p))[1]))];
  const [a, b] = law(air);
  let B = 0;
  function admit(x, y) {
    const loss = sub(one, I(y))[0];
    B = Math.max(B, loss > 0 ? div(I(x), I(loss))[1] : 1);
  }
  const q = Math.max(0, sub(one, I(s))[1]);
  for (const [u, v] of [[0, 0], ...material.map(law)]) {
    admit(u, v);
    admit(sum(times(q, u), times(s, a)), sum(times(q, v), times(s, b)));
  }
  B = Math.min(1, B);
  const evalLaw = ([u, v]) => sum(u, times(v, B));
  const surface = Math.min(1, Math.max(0, ...material.map(law).map(evalLaw)));
  const volume = Math.min(1, evalLaw([a, b]));
  return { B, surface, volume, peak: Math.max(surface, volume) };
}
// s has the larger plate reflection since q >= eta. Integrating
// 2q/(1+q²) over positive cosine gives this endpoint difference.
export function plateMass(eta) {
  if (eta === 1) return 0;
  const c = sub(sq(eta), one);
  if (c[0] <= 0) return 0.5;
  const b = sqrt(mul(I(0.5), c));
  function primitive(y) {
    const lo = sub(y, b),
      hi = add(y, b);
    if (lo[0] <= 0) return;
    return sub(y, mul(mul(I(0.5), b), logRatio(lo, hi, mul(I(2), b))));
  }
  const a = primitive(sqrt(c)),
    d = primitive(I(eta));
  if (!a || !d) return 0.5;
  return Math.min(0.5, Math.max(0, mul(I(0.5), sub(one, sub(d, a)))[1]));
}
export function redistributionPupil(planes, bodies, donors, emitters, medium, reset, cache = {}) {
  const air = medium.center.map((x, j) => add(I(x), [-medium.half[j], medium.half[j]]));
  const diameter = sqrt(air.reduce((s, [l, h]) => add(s, sq(sub(I(h), I(l))[1])), I(0)))[1];
  // Compare precisely the physical operands used by this bound. A
  // previous consumer can retain its object when a new scene replaces it.
  const signature = JSON.stringify([
    bodies.map((b) => [b.box, b.box.sphere ? b.radius : null]),
    planes.map((p) => [p.g.box, p.g.area, p.g.unit, p.g.origin, p.plate ? p.ior : null]),
  ]);
  const reused = signature === cache.signature;
  const objects = reused
    ? cache.objects
    : [
        ...bodies.map((b) => ({
          box: b.box,
          area: b.box.sphere ? mul(pi, sq(b.radius))[1] : projected(b.box),
          cap: 0.5,
        })),
        ...planes.map((p) => {
          const cap = p.plate ? plateMass(p.ior) : 0.5;
          return { box: p.g.box, area: p.g.area, cap, plane: p.g };
        }),
      ].map((o) => ({ ...o, scale: div(I(o.area), mul(I(4), pi))[1] }));
  const packed = reused ? cache.packed : packedPupil(objects.filter((o) => o.cap > 0));
  Object.assign(cache, { signature, objects, packed });
  const maximum = axes.map((c) => Math.max(0, ...donors.map((d) => d.rho[c])));
  const priority = (d) => axes.reduce((v, c) => v + Number(d.rho[c] === maximum[c]), 0);
  const order = donors.map((_, i) => i).sort((i, j) => priority(donors[j]) - priority(donors[i]));
  const rows = emitters.map((e) => {
    const pAir = Math.min(1, sum(packed.upper, finitePupilMeasure(e, air)));
    function aperture(d) {
      // A glossy or uncharted receiver retains its full possible pupil.
      if (!d.g || d.glossy) return 1;
      return Math.max(
        ...[d.g.unit, d.g.unit.map((v) => [-v[1], -v[0]])].map((n) => {
          let p = finitePupilMeasure(e, d.box, n);
          for (const o of objects)
            p = sum(
              p,
              o.plane
                ? Math.min(times(4, o.cap), finitePupilMeasure(o.plane, d.box, n))
                : times(4, pupil(o, gap(o.box, d.box))),
            );
          return Math.min(1, p);
        }),
      );
    }
    // A saturated angular bound supplies the constant affine law rho.
    // Every smaller albedo is dominated for every B in [0,1].
    const saturated = [0, 0, 0],
      pupils = donors.map(() => null),
      material = axes.map(() => []);
    for (const j of order) {
      const d = donors[j];
      if (axes.every((c) => d.rho[c] <= saturated[c])) continue;
      const p = (pupils[j] = aperture(d));
      for (const c of axes) {
        material[c].push([d.rho[c], p]);
        if (p === 1) saturated[c] = Math.max(saturated[c], d.rho[c]);
      }
    }
    const channels = axes.map((c) => {
      const sigma = add(I(medium.scattering[c]), I(medium.absorption[c]));
      const alpha = medium.scattering[c]
        ? sigma[0] > 0
          ? Math.min(1, div(I(medium.scattering[c]), sigma)[1])
          : 1
        : 0;
      const s = Math.min(1, sub(one, beerEnclosure(times(diameter, sigma[1])))[1]);
      const result = resetBalance(material[c], [alpha, pAir], s);
      return { ...result, peak: Math.min(reset[c], result.peak) };
    });
    return { pAir, pupils, channels };
  });
  return { packed, rows, reused };
}

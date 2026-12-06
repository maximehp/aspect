// Transport the residual only on rays that can cross the finite relay.
// The unknown density may be discontinuous anywhere in the surviving set.
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
import { mediumFlightFamily } from './medium-separation.js';
import { jointApertureCone } from './joint-aperture-cone.js';
import { cubeRootUpper } from './volume-collision-response.js';
const axes = [0, 1, 2],
  zero = I(0),
  one = I(1);
const neg = (x) => [-x[1], -x[0]],
  sub = (a, b) => add(a, neg(b));
const diff = (a, b) => a.map((x, j) => sub(x, b[j]));
const dot = (a, b) => a.reduce((s, x, j) => add(s, mul(x, b[j])), zero);
const cross = (a, b) =>
  axes.map((i) => {
    const j = (i + 1) % 3,
      k = (i + 2) % 3;
    return sub(mul(a[j], b[k]), mul(a[k], b[j]));
  });
const near = (x) => Math.max(0, x[0], -x[1]);
const box = (r) => ({ lo: r.map((v) => v[0]), hi: r.map((v) => v[1]) });
const sq = (x) => mul(x, x);
export function residualFlight(medium) {
  // A successful terminal leg cannot enter any displacing solid:
  // that would be a different last event. Transmission across a sheet
  // does not displace air. Never apply this factor to earlier collisions.
  const length = mediumFlightFamily({ c: medium.center, half: medium.half }, []);
  const sigma = axes.map((c) => add(I(medium.absorption[c]), I(medium.scattering[c])));
  return (a, b, prior = 0) => {
    const distance = Math.max(0, add(I(prior), I(length(box(a), box(b))))[0]);
    return {
      distance,
      transmission: sigma.map((s) => (distance ? beerEnclosure(Math.max(0, mul(s, I(distance))[0]))[1] : 1)),
    };
  };
}
// For the actual parallelogram, each dual coordinate equals ±1 on
// its two edges. This also handles skew charts and either orientation.
export function finiteRelay(g, owners = []) {
  const cones = new Map(owners.map((o) => {
    const box = o.g?.box ?? o.box;
    return [box, jointApertureCone(g, box, o.g?.chart)];
  }));
  const admitted = (image, target) => cones.get(target)?.admits(image) ?? true;
  const u = g.chart.axisU.map(I),
    v = g.chart.axisV.map(I),
    n = cross(u, v),
    den = dot(n, n);
  const dual = den[0] > 0 ? [cross(v, n), cross(n, u)].map((d) => d.map((x) => div(x, den))) : [];
  const normals = dual.map((d) => ({ d, length: sqrt(dot(d, d)) }));
  return (image) => {
    const y = diff(image, g.origin),
      h = dot(y, g.unit);
    let minimum = near(h);
    // Distance to an edge strip combined with the perpendicular depth.
    // Each coordinate is tangent, so its squared gap adds independently
    // to height. Never add both transverse gaps for a skew chart.
    for (const { d, length } of normals) {
      const gap = near(dot(y, d));
      if (gap > 1 && length[0] > 0) {
        const transverse = div(sub(I(gap), one), length);
        minimum = Math.max(minimum, sqrt(add(sq(I(near(h))), sq(transverse)))[0]);
      }
    }
    if (!near(h)) return { minimum, admits: (target) => admitted(image, target) };
    const N = h[1] < 0 ? g.unit : g.unit.map(neg),
      H = h[1] < 0 ? neg(h) : h;
    // For endpoint X relative to gate centre, d=N.X >= 0.
    // Gate coordinate is (H*u.X+d*u.Y)/(H+d). Both limits
    // are linear in X. Maximize each over the full endpoint box.
    const cuts = [];
    for (const a of dual) {
      const t = dot(a, y);
      for (const s of [-1, 1]) {
        const b = sub(one, mul(I(s), t));
        cuts.push(N.map((q, j) => sub(mul(b, q), mul(mul(I(s), H), a[j]))));
      }
    }
    return {
      minimum,
      projected(target) {
        const cone = cones.get(target);
        if (!cone) return 1;
        // Unit cosine projection is at most the solid angle divided by pi.
        return Math.min(1, mul(I(2), I(cone.cosineWidth(image, minimum)))[1]);
      },
      admits: (target) => {
        const x = diff(target, g.origin);
        return !(dot(N, x)[1] < 0) && cuts.every((c) => !(add(H, dot(c, x))[1] < 0)) &&
          admitted(image, target);
      },
    };
  };
}
// A last isotropic collision has emissivity <= J, integral <= mass.
// On an aperture of normalized projected area p, beyond depth d,
// the radial rearrangement spends the entire budget nearest first.
export function apertureAir(mass, J, p, d) {
  if (mass === 0 || J === 0 || p === 0) return 0;
  if (![mass, J, p, d].every(Number.isFinite) || !(p > 0 && J > 0 && mass > 0 && d >= 0)) return Infinity;
  const scale = mul(I(J), I(p)),
    depth = I(d);
  if (!(scale[0] > 0)) return Infinity;
  const r = cubeRootUpper(add(mul(depth, sq(depth)), div(mul(I(3), I(mass)), mul(pi, scale)))[1]);
  const cap = mul(scale, sub(I(r), depth))[1];
  return Number.isFinite(cap) && cap >= 0 ? cap : Infinity;
}

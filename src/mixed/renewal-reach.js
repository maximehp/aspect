// Conditional on an exterior redistribution ceiling G, label high
// directions by their last change before that redistribution. A direct
// line and a once-reflected source have finite angular supports. At a
// redirect the brighter predecessor bounds a passive mixture, including
// polarization. Rank overlapping supports against one probability unit.
import { interval as I, add, mul, div } from '../elementary-interval.js';
import { finitePupilMeasure } from './finite-pupil-measure.js';
const axes = [0, 1, 2],
  neg = (x) => [-x[1], -x[0]],
  sub = (a, b) => add(a, neg(b));
const dot = (a, b) => a.reduce((s, v, j) => add(s, mul(v, b[j])), I(0));
const product = (a, b) => (a && b ? mul(I(a), I(b))[1] : 0);
const plus = (a, b) => (a && b ? add(I(a), I(b))[1] : a || b);
export function reflectedBox(box, g) {
  const h = dot(
    g.unit,
    box.map((x, j) => sub(x, g.origin[j])),
  );
  return box.map((x, j) => sub(x, mul(mul(I(2), h), g.unit[j])));
}
function image(source, g) {
  const reflect = (v, h) => v.map((x, j) => sub(x, mul(mul(I(2), h), g.unit[j])));
  return {
    box: reflectedBox(source.box, g),
    origin: reflectedBox(source.origin, g),
    unit: reflect(source.unit, dot(g.unit, source.unit)),
    area: source.area,
  };
}
// Let H be the largest actual exterior reset. For an owner of
// absolute ceiling L the excess above H is at most (L-H)+. For each
// brightness prefix solve H <= rho*(sum(m*L)+(1-sum(m))*H).
// The active prefix at the true maximum is among those considered.
export function renewalMaximum(rows, rho) {
  if (!(rho > 0)) return 0;
  if (rho >= 1) return 1;
  let remaining = 1,
    mass = I(0),
    light = I(0),
    peak = 0;
  for (const { mass: capacity, value } of rows.sort((a, b) => b.value - a.value)) {
    if (!value || !remaining) break;
    const take = Math.min(capacity, remaining);
    mass = add(mass, I(take));
    light = add(light, mul(I(take), I(value)));
    remaining = take === remaining ? 0 : sub(I(remaining), I(take))[1];
    const loss = sub(I(1), mul(I(rho), sub(I(1), mass)))[0];
    if (!(loss > 0)) return rho;
    peak = Math.max(peak, div(mul(I(rho), light), I(loss))[1]);
  }
  return Math.min(rho, peak);
}
function sourceMass(source, box, volume, top) {
  const omega = finitePupilMeasure(source, box);
  return volume ? omega : Math.min(1, product(4 * top, omega));
}
function bodyMass(b, box, volume, top) {
  const gap = b.box.reduce((s, x, j) => {
    const d = sub(x, box[j]),
      r = I(Math.max(0, d[0], -d[1]));
    return add(s, mul(r, r));
  }, I(0))[0];
  const omega = gap > 0 ? Math.min(0.5, div(mul(I(b.radius), I(b.radius)), mul(I(2), I(gap)))[1]) : 0.5;
  return volume ? omega : Math.min(1, product(4 * top, omega));
}
function bandMass(target, volume, top) {
  let result = 1;
  for (const spans of target.returns ?? []) {
    const width = spans.reduce((s, [a, b]) => plus(s, sub(I(b), I(a))[1]), 0);
    result = Math.min(result, product(volume ? 1 : 2 * top, width));
  }
  return result;
}
export function renewalReach(planes, bodies, donors, medium, source, lamp, index) {
  const air = {
    box: medium.center.map((x, j) => add(I(x), [-medium.half[j], medium.half[j]])),
    volume: true,
    rho: axes.map((c) => {
      const s = medium.scattering[c],
        t = add(I(s), I(medium.absorption[c]))[0];
      return !s ? 0 : t > 0 ? Math.min(1, div(I(s), I(t))[1]) : 1;
    }),
  };
  const images = planes.map((p) => image(source, p.g));
  const nodes = [...planes, ...bodies];
  const active = (b) => lamp.first.find((f) => f.id === b.i)?.gate !== false;
  const domains = [air, ...donors].map(({ box, volume, top = 1, rho, i }) => {
    const mass = (g) => sourceMass(g, box, volume, top);
    return {
      rho,
      id: volume ? 'air' : i,
      direct: mass(source),
      planes: planes.map((p, j) => ({ mass: mass(p.g), direct: mass(images[j]) })),
      bodies: bodies.map((b) => {
        const pupil = bodyMass(b, box, volume, top);
        const cut = (t) => Math.min(pupil, bandMass(t, volume, top));
        return {
          pupil,
          direct: active(b) ? cut(b.sources[index]) : 0,
          relays: b.relays.map((r) => cut(r.target)),
        };
      }),
    };
  });
  return (c, internal, link, direct) => {
    let peak = 0,
      limiting;
    for (const d of domains) {
      if (d.rho[c] <= peak) continue;
      const rows = [{ mass: d.direct, value: 1 }];
      for (const [j, p] of planes.entries()) {
        const gain = p.color?.[c] ?? 1;
        rows.push({ mass: d.planes[j].direct, value: gain });
        const incoming = Math.max(0, ...nodes.filter((a) => a !== p).map((a) => link(a.i, p.i)));
        rows.push({ mass: d.planes[j].mass, value: product(gain, incoming) });
      }
      for (const [j, b] of bodies.entries()) {
        const m = d.bodies[j];
        rows.push({ mass: m.direct, value: direct(b) });
        rows.push({ mass: m.pupil, value: Math.min(internal, b.scatter[c]) });
        for (const [k, r] of b.relays.entries()) rows.push({ mass: m.relays[k], value: link(r.id, b.i) });
      }
      const value = renewalMaximum(rows, d.rho[c]);
      if (value > peak) {
        peak = value;
        limiting = d.id;
      }
    }
    return { peak, limiting };
  };
}

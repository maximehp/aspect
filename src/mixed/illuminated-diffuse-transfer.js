// Integrate the common fully illuminated part of a matte into any
// perpendicular receiver. All boundaries come from physical support
// changes. No source, donor, receiver or angular samples are used.
import { interval as I, add, mul, div, sqrt, beerEnclosure, pi } from '../elementary-interval.js';
import { clearBoxFlight } from './convex-flight-clearance.js';
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const scale = (a, b) => mul(I(a), b);
const zero = () => [0, 0, 0];
export function openIntervals(l, h, holes) {
  let cursor = l;
  const open = [];
  for (const [a, b] of holes.filter((r) => r[1] >= l && r[0] <= h).sort((p, q) => p[0] - q[0])) {
    if (a > cursor) open.push([cursor, Math.min(h, a)]);
    cursor = Math.max(cursor, b);
  }
  if (h > cursor) open.push([cursor, h]);
  return open;
}
export function solarDonorStrips(source) {
  const support = source.clearSolarDomain;
  if (!source.gateGeometry || !support) return;
  const { common, masks, shear, z, x } = support,
    donor = source.innerBox;
  const x0 = Math.max(donor[x][0], common[0][0]),
    x1 = Math.min(donor[x][1], common[0][1]);
  if (x0 >= x1 || common[1][0] >= common[1][1]) return;
  const cuts = [...new Set([x0, x1, ...masks.flatMap((m) => m[0]).filter((v) => v > x0 && v < x1)])].sort(
    (a, b) => a - b,
  );
  const strips = [];
  for (let i = 1; i < cuts.length; i++) {
    const l = cuts[i - 1],
      h = cuts[i],
      shift = scale(shear, [l, h]);
    // On the whole width in x keep only the common real z span.
    for (const [a, b] of openIntervals(
      ...common[1],
      masks.filter((m) => m[0][0] < h && m[0][1] > l).map((m) => m[1]),
    )) {
      const bottom = Math.max(donor[z][0], add(I(a), shift)[1]),
        top = Math.min(donor[z][1], add(I(b), shift)[0]);
      if (top > bottom) strips.push({ l, h, bottom, top });
    }
  }
  return strips;
}
export function illuminatedMatteStrips(source) {
  return (solarDonorStrips(source) ?? []).flatMap(({ l, h, bottom, top }) => {
    const box = source.box.map((r) => r.slice());
    box[source.clearSolarDomain.x] = [l, h];
    box[source.clearSolarDomain.z] = [bottom, top];
    const unit = source.unoccludedSolar(box)?.[0];
    return unit
      ? [{ box, unit, longitudinal: source.clearSolarDomain.z, emitter: source.emitter, power: source.power }]
      : [];
  });
}
export function illuminatedDiffuseTransfer(source, target, obstacles) {
  const support = source.clearSolarDomain,
    y = source.axis,
    x = target.axis;
  if (!source.gateGeometry || !support || x !== support.x || y === x) return;
  const strips = solarDonorStrips(source);
  if (!strips?.length) return;
  const { z } = support,
    donor = source.innerBox,
    wall = target.qbox[x][0],
    gate = source.gateGeometry;
  const box = donor.map((r) => r.slice());
  box[x] = [Math.min(...strips.map((s) => s.l)), Math.max(...strips.map((s) => s.h))];
  box[z] = [Math.min(...strips.map((s) => s.bottom)), Math.max(...strips.map((s) => s.top))];
  if (scale(target.sign, sub(box[x], I(wall)))[0] <= 0) return;
  const centreX = I(wall),
    donorY = source.box[y];
  const height = (p) => scale(source.sign, sub(p, donorY));
  const maxHeight = height(target.box[y])[1];
  const screens = obstacles.flatMap((b) => {
    const h = height(b[y]);
    if (h[1] <= 0 || h[0] > maxHeight || clearBoxFlight(box, target.box, [b])) return [];
    return [{ at: Math.max(0, h[0]), body: b }];
  });
  function moment(bottom, top) {
    const mass = [],
      xs = [],
      zs = [],
      radii = [];
    let area = I(0),
      xmin = Infinity,
      xmax = -Infinity,
      zmin = Infinity,
      zmax = -Infinity;
    // z is measured about a fixed material origin for stable translation.
    const o = target.box[z][0];
    for (const row of strips) {
      const l = Math.max(bottom, row.bottom),
        h = Math.min(top, row.top);
      if (h <= l) continue;
      const width = sub(I(row.h), I(row.l)),
        dz = sub(I(h), I(l)),
        A = mul(width, dz);
      const dx = sub(scale(0.5, add(I(row.h), I(row.l))), centreX);
      const Z = sub(scale(0.5, add(I(h), I(l))), I(o));
      const vx = div(mul(width, width), I(12)),
        vz = div(mul(dz, dz), I(12));
      // Weighted by delta = target.sign * (x - wall).
      const m = mul(A, scale(target.sign, dx));
      const first = mul(scale(target.sign, A), add(mul(dx, dx), vx));
      const second = mul(m, add(mul(dx, dx), scale(3, vx)));
      mass.push(m);
      xs.push(first);
      zs.push(mul(m, Z));
      radii.push(add(second, mul(m, add(mul(Z, Z), vz))));
      area = add(area, A);
      xmin = Math.min(xmin, row.l);
      xmax = Math.max(xmax, row.h);
      zmin = Math.min(zmin, l);
      zmax = Math.max(zmax, h);
    }
    if (!mass.length) return;
    const total = (a) => a.reduce(add, I(0)),
      m = total(mass);
    if (m[0] <= 0) return;
    const meanX = add(centreX, div(total(xs), m)),
      meanZ = div(total(zs), m),
      meanR2 = div(total(radii), m);
    const physical = box.map((r) => r.slice());
    physical[x] = [xmin, xmax];
    physical[z] = [zmin, zmax];
    const light = source.solarDrive(physical);
    if (!light) return;
    const entry = mul(I(light.metric), add(scale(gate.sign, sub(meanX, gate.box[x])), I(light.spill)));
    const coefficient = target.color.map((rho, i) => mul(I(light.unit[i]), div(scale(rho, m), pi))[0]);
    return {
      area: area[0],
      read(p, H) {
        const Z = sub(I(p[z]), I(o)),
          d2 = add(mul(H, H), add(meanR2, sub(mul(Z, Z), scale(2, mul(Z, meanZ)))));
        if (d2[1] <= 0) return zero();
        const t = I(d2[1]),
          dist = add(entry, sqrt(t));
        return coefficient.map((c, i) => {
          const length = mul(gate.sigma[i], dist)[1];
          const decay = beerEnclosure(Math.max(0, length))[0];
          return Math.max(0, div(mul(I(c), mul(H, I(decay))), mul(t, t))[0]);
        });
      },
    };
  }
  // A straight line between two endpoints in one clear longitudinal
  // interval stays in that interval. A blocker participates only once
  // the receiving height can reach its nearest physical elevation.
  const knots = [...new Set([0, ...screens.map((s) => s.at)])].sort((a, b) => a - b),
    records = new Map();
  // Two physical affine coordinates bound clear flights. The second is
  // constant on the central longitudinal direction of the incoming light.
  // Both coordinates agree with z on the donor, so overlap is explicit.
  const directions = [0];
  if (Number.isFinite(support.longitudinalSlope) && support.longitudinalSlope !== 0)
    directions.push(support.longitudinalSlope);
  const laws = directions.map((slope) => {
    const projected = (b) => (slope ? sub(b[z], scale(slope, sub(b[y], donorY))) : b[z]);
    const domain = projected(target.box),
      extent = [Math.min(domain[0], box[z][0]), Math.max(domain[1], box[z][1])];
    const holes = screens.map((s) => ({ at: s.at, span: projected(s.body) }));
    return {
      slope,
      layers: knots.map((h) =>
        openIntervals(
          ...extent,
          holes.filter((s) => s.at <= h).map((s) => s.span),
        ).flatMap(([l, r]) => {
          const key = l + ',' + r;
          if (!records.has(key)) records.set(key, moment(l, r));
          const value = records.get(key);
          return value ? [{ l, r, value }] : [];
        }),
      ),
    };
  });
  const values = [...records.values()].filter(Boolean);
  if (!values.length) return;
  return {
    strips: strips.length,
    heights: knots.length,
    coordinates: laws.length,
    moments: values.length,
    maxArea: Math.max(...values.map((v) => v.area)),
    read(p) {
      const h = height(I(p[y]));
      if (h[0] <= 0) return zero();
      let a = 0,
        b = knots.length - 1;
      while (a < b) {
        const i = (a + b + 1) >> 1;
        if (h[1] >= knots[i]) a = i;
        else b = i - 1;
      }
      const layer = a,
        gathered = [];
      for (const law of laws) {
        const row = law.layers[layer],
          v = law.slope ? sub(I(p[z]), scale(law.slope, sub(I(p[y]), donorY))) : I(p[z]);
        a = 0;
        b = row.length;
        while (a < b) {
          const i = (a + b) >> 1;
          if (row[i].r <= v[0]) a = i + 1;
          else b = i;
        }
        if (a < row.length && row[a].l < v[0] && row[a].r > v[1]) gathered.push(row[a]);
      }
      if (!gathered.length) return zero();
      const [first, second] = gathered,
        lo = first.value.read(p, h);
      if (!second || second.value === first.value) return lo;
      const other = second.value.read(p, h);
      const disjoint = first.r <= second.l || second.r <= first.l;
      return lo.map((q, i) => (disjoint ? Math.max(0, add(I(q), I(other[i]))[0]) : Math.max(q, other[i])));
    },
  };
}

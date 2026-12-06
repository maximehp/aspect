// Alternate between two diffuse apertures, allowing any uninterrupted
// sequence of gas collisions on every crossing. Keep the straight-only
// field available for consumers that already charge some air histories.
import { exact, addQ, subQ } from '../authored-scalar.js';
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
import { airBridge } from './air-bridge.js';
import { scatteredSheetDensity } from './isotropic-newton.js';
const axes = [0, 1, 2],
  one = I(1);
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const low = (x) => Math.max(0, x[0]);
const sq = (x) => mul(x, x);
const normal = (d) => axes.map((j) => I(j === d.axis ? d.sign : 0));

export function sheetAirBridge(room, obstacles, donor, target, A, B, norm) {
  if (room.media?.length !== 1) return;
  const m = room.media[0];
  if (!m.scattering?.some(Boolean) || m.anisotropy || (m.phase ?? 'isotropic') !== 'isotropic') return;
  const gas = m.center.map((v, j) => {
    const x = exact(v),
      h = exact(m.half[j]);
    return [I(subQ(x, h))[1], I(addQ(x, h))[0]];
  });
  const others = obstacles.filter((o) => o.receiver !== donor.receiver && o.receiver !== target.receiver);
  const bridge = airBridge(A, normal(donor), B, normal(target), gas, others, m);
  if (!bridge) return;
  const height =
    donor.axis === target.axis ? mul(I(donor.sign), sub(B[donor.axis], A[donor.axis])) : undefined;
  const diameter = mul(I(2), sqrt(m.half.reduce((v, x) => add(v, sq(I(x))), I(0))));
  const area = axes
    .filter((j) => j !== donor.axis)
    .reduce((v, j) => mul(v, sub(I(A[j][1]), I(A[j][0]))), one);
  const extra = [],
    total = [];
  for (const c of axes) {
    if (!m.scattering[c] || !target.color[c]) {
      extra.push(0);
      total.push(norm[c]);
      continue;
    }
    const s = I(m.scattering[c]),
      sigma = add(s, I(m.absorption[c]));
    const loss = sub(one, beerEnclosure(mul(sigma, diameter)[1]));
    const p = sigma[0] > 0 ? Math.min(1, div(mul(s, loss), sigma)[1]) : s[1] ? 1 : 0;
    // Removing both projections, attenuation and obstacles gives pi^3/R
    // for the first convolution. Newton's shell identity contracts 1/R
    // by at most p at each further collision in the bounded gas.
    let cap = p;
    if (p > 0 && p < 1) {
      const top = mul(mul(pi, s), area);
      const den = mul(I(4), mul(bridge.distance, sub(one, I(p))));
      if (den[0] > 0) cap = Math.min(cap, div(top, den)[1]);
    }
    const density = scatteredSheetDensity(bridge.distance, m.scattering[c], m.absorption[c], height);
    if (Number.isFinite(density)) cap = Math.min(cap, mul(area, I(density))[1]);
    extra.push(mul(I(target.color[c]), I(cap))[1]);
    total.push(Math.min(target.color[c], add(I(norm[c]), I(extra[c]))[1]));
  }
  return { ...bridge, extra, total };
}

export function airCrossing(bridge, straight, input) {
  if (!bridge || !straight || !input) return;
  const extra = bridge.extra.map((v, c) => (v && input[c] ? mul(I(v), I(input[c]))[1] : 0));
  return {
    preparedRange(cell, work) {
      const range = straight.preparedRange(cell, work);
      if (!range) return;
      return [
        range[0].map((v, c) => Math.max(v, low(mul(I(v), add(one, I(bridge.ratio[c])))))),
        range[1].map((v, c) => (extra[c] ? add(I(v), I(extra[c]))[1] : v)),
      ];
    },
  };
}

// E and D are the straight forward and reverse operators. Write F,G
// for the larger operators including air. The extra received field X
// obeys X=(F-E)U+((F-E)D+F(G-D))R+FGX, R the straight received field.
export function airSheetPair(f, g, drive, pair) {
  const A = f.airBridge,
    B = g.airBridge;
  if (!A || !B) return;
  const input = drive.preparedRange(f.source)?.[1];
  if (!input) return;
  const peak = pair.received.preparedRange(f.domain)[1];
  const received = [],
    returned = [];
  for (const c of axes) {
    if (!input[c] || (!A.extra[c] && !B.extra[c])) {
      received.push(0);
      returned.push(0);
      continue;
    }
    const q = mul(I(A.total[c]), I(B.total[c]));
    if (!(q[1] < 1)) return;
    const turn = add(mul(I(A.extra[c]), I(g.norm[c])), mul(I(A.total[c]), I(B.extra[c])));
    const rhs = add(mul(I(A.extra[c]), I(input[c])), mul(turn, I(peak[c])));
    const x = div(rhs, sub(one, q));
    received.push(x[1]);
    returned.push(add(mul(I(B.extra[c]), I(peak[c])), mul(I(B.total[c]), x))[1]);
  }
  const gain = A.ratio.map((v, c) => add(I(v), mul(add(one, I(v)), I(B.ratio[c]))));
  function field(straight, extra, back) {
    return {
      preparedRange(cell, work) {
        const old = straight.preparedRange(cell, work);
        if (!old) return;
        // Every received history has a forward crossing. Every return
        // also has a reverse crossing. Histories with an echo have at
        // least one more round trip. These factors apply pointwise.
        const echo = back ? undefined : pair.echo.preparedRange(cell, work)[0];
        const floor = axes.map((c) => {
          const r = I(old[0][c]);
          if (back) return Math.max(r[0], low(add(r, mul(gain[c], r))));
          const a = add(one, I(A.ratio[c]));
          return Math.max(r[0], low(mul(a, add(r, mul(gain[c], I(echo[c]))))));
        });
        return [floor, old[1].map((v, c) => (extra[c] ? add(I(v), I(extra[c]))[1] : v))];
      },
    };
  }
  return { received: field(pair.received, received, false), returned: field(pair.returned, returned, true) };
}

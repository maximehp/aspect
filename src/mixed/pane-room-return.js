// Complete internal plate reflection at a finite glazed boundary. The
// interior exterior-source drive is unchanged if no ballistic ray can
// visit this pane, the room mirror and this same pane in succession.
import { interval as I, add, mul, div, sqrt, angle, logRatio, pi } from '../elementary-interval.js';
import { addQ, subQ, absQ, dotQ, crossQ } from '../authored-scalar.js';
import { finitePupilMeasure } from './finite-pupil-measure.js';

const one = I(1),
  axes = [0, 1, 2];
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const sq = (x) => mul(x, x);
const dot = (a, b) => axes.reduce((v, j) => add(v, mul(a[j], b[j])), I(0));
const times = (a, b) => (a && b ? mul(I(a), I(b))[1] : 0);
const plus = (a, b) => (a && b ? add(I(a), I(b))[1] : a || b);
export function excludesPlateReturn(gate, relay) {
  if (!relay) return true;
  const n = crossQ(relay.axisU, relay.axisV);
  const shift = gate.center.map((v, j) => subQ(v, relay.center[j]));
  const edges = [gate.axisU, gate.axisV, relay.axisU, relay.axisV];
  // A specular return to a convex gate requires the mirror normal at
  // the hit to meet that gate. Its tangent projections must intersect.
  return edges.some((e) => {
    const axis = crossQ(n, e);
    const radii = edges.map((v) => absQ(dotQ(axis, v))).reduce(addQ);
    return subQ(absQ(dotQ(axis, shift)), radii).n > 0n;
  });
}
export function plateReflector(ior) {
  if (!Number.isFinite(ior) || ior < 1) return;
  if (ior === 1) return { moment: [0, 0], range: () => [0, 0], polarRanges:()=>[[0,0],[0,0]], ceiling: () => 0, pupil: () => 0 };
  const eta = I(ior),
    e2 = sq(eta),
    delta = sub(e2, one);
  // Put q=sqrt(1+(eta^2-1)/mu^2). For one polarization the plate
  // transmission is 2 a q/(q^2+a^2), with a=1 or a=eta^2.
  function integral(a) {
    const a2 = sq(a),
      den = add(one, a2);
    const B = div(a2, sq(den)),
      D = div(one, den);
    const qMinus = sub(eta, one);
    if (qMinus[0] <= 0 || delta[0] <= 0) return [0, 1];
    const L = mul(I(0.5), logRatio(qMinus, add(eta, one), I(2)));
    const atan = angle(div(a, eta));
    const J = add(
      sub(mul(sub(B, mul(I(0.5), D)), L), div(mul(B, atan), a)),
      mul(D, div(eta, mul(I(2), delta))),
    );
    return sub(one, mul(I(4), mul(a, mul(delta, J))));
  }
  const raw = mul(I(0.5), add(integral(one), integral(e2)));
  const moment =
    raw.every(Number.isFinite) && raw[0] <= raw[1] && raw[1] >= 0 && raw[0] <= 1
      ? [Math.max(0, raw[0]), Math.min(1, raw[1])]
      : [0, 1];
  function at(q, a) {
    const x = sub(q, a),
      v = [Math.max(0, x[0], -x[1]), Math.max(-x[0], x[1])];
    return div(sq(v), add(sq(q), sq(a)));
  }
  function polarRanges(cos) {
    if (delta[0] <= 0) return [[0,1],[0,1]];
    const q = (c) => sqrt(add(one, div(delta, sq(I(c)))));
    const low = cos[1] > 0 ? q(cos[1]) : null;
    const high = cos[0] > 0 ? q(cos[0]) : null;
    return [one, e2].map((a) => {
      const l = low ? at(low, a) : one,
        h = high ? at(high, a) : one;
      const crosses = (!low || low[0] <= a[1]) && (!high || high[1] >= a[0]);
      return [crosses ? 0 : Math.min(l[0], h[0]), Math.max(l[1], h[1])];
    });
  }
  function range(cos,polarized=false) {
    const values=polarRanges(cos);
    const v = polarized ? [Math.min(...values.map((a)=>a[0])),Math.max(...values.map((a)=>a[1]))] :
      mul(I(0.5), add(...values));
    return v.every(Number.isFinite) ? [Math.max(0, v[0]), Math.min(1, v[1])] : [0, 1];
  }
  function ceiling(gate, cell) {
    const plane = dot(
      gate.unit,
      gate.origin.map((v, j) => sub(v, cell[j])),
    );
    const far = sqrt(
      gate.box.reduce((v, b, j) => {
        const a = sub(b, cell[j]),
          x = Math.max(-a[0], a[1]);
        return add(v, sq(I(x)));
      }, I(0)),
    );
    const mu = far[0] > 0 ? Math.max(0, div(I(Math.max(0, plane[0], -plane[1])), far)[0]) : 0;
    return range([mu, 1])[1];
  }
  function pupil(gate, cell, normal, maximum = ceiling(gate, cell)) {
    const C = finitePupilMeasure(gate, cell, normal);
    if (!C) return 0;
    const V = times(C, maximum),
      m = moment[1];
    if (!normal) return Math.min(V, times(0.5, sqrt(I(m))[1]));
    const f = dot(normal, gate.unit),
      ca = Math.min(1, Math.max(-f[0], f[1]));
    const min = Math.min(1, Math.max(0, f[0], -f[1]));
    const transverse = sqrt([0, Math.max(0, sub(one, sq(I(min)))[1])]);
    const horizontal = div(mul(I(2), mul(transverse, sqrt(I(m)))), pi)[1];
    return Math.min(V, plus(times(ca, m), horizontal));
  }
  return { moment, range, polarRanges, pupil, ceiling };
}
export function preparePaneFeedback(
  gate,
  mirror,
  virtual,
  law,
  sides,
  volumeBox,
  orientations,
  scatteringAlbedo,
  volumeFlight,
  silver,
) {
  if (!excludesPlateReturn(gate.chart, mirror?.chart)) return;
  const atMirror = mirror ? law.ceiling(gate, mirror.box) : 0;
  function admission(cell, n, scale) {
    const directF = law.ceiling(gate, cell);
    const direct = law.pupil(gate, cell, n, directF);
    const imageF = mirror ? Math.min(atMirror, law.ceiling(virtual, cell)) : 0;
    const reflected = mirror
      ? Math.min(times(imageF, finitePupilMeasure(mirror, cell, n)), law.pupil(virtual, cell, n, imageF))
      : 0;
    return axes.map((c) => {
      // At a given departure the direct and mirrored terminal are mutually
      // exclusive. An admitted ray pays for the full window encounter,
      // including its transmitted fraction.
      const f = Math.max(direct ? directF : 0, reflected ? times(silver[c], imageF) : 0);
      return { f, q: Math.min(f, times(scale, plus(direct, times(silver[c], reflected)))) };
    });
  }
  const rows = sides.map((s) => {
    const bounds = admission(s.geom.box, s.unit, s.law?.top ?? 1);
    return { s, color: s.color, p: bounds.map((b) => b.q), bounds };
  });
  const volume = admission(volumeBox, undefined, 1);
  const peaks = axes.map((c) => {
    const root = (g, { q, f }) => {
      if (!q || !g) return g === 1 ? 1 : 0;
      const a = mul(I(g), I(q)),
        den = add(sub(one, I(g)), div(a, I(f)));
      return den[0] > 0 ? Math.min(1, div(a, den)[1]) : 1;
    };
    const initial = Math.max(
      root(scatteringAlbedo[c], volume[c]),
      ...rows.map((r) => root(r.color[c], r.bounds[c])),
    );
    return orientations.refine(
      rows,
      scatteringAlbedo[c],
      volumeFlight[c],
      volume[c].q,
      c,
      initial,
      silver[c],
    );
  });
  return {
    moment: law.moment,
    peaks: peaks.map((p) => p.common),
    hazard(i, cell, directionWeight) {
      const row = rows[i],
        local = admission(cell, row.s.unit, directionWeight);
      return axes.map((c) => {
        const M = peaks[c].common,
          f = Math.min(local[c].f, row.bounds[c].f);
        const q = Math.min(local[c].q, row.p[c]);
        const gain = f ? Math.max(0, sub(one, div(I(M), I(f)))[1]) : 0;
        return Math.min(peaks[c].sides[i], times(row.color[c], plus(M, times(q, gain))));
      });
    },
  };
}

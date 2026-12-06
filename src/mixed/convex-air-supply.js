// A common positive incident mean suffices throughout a clear volume.
// Keep every order of isotropic rescattering confined there. The final
// departure may continue to any observer on a certified open chord.
import { interval as I, add, mul, div, sqrt, beerEnclosure } from '../elementary-interval.js';
import { movingSourceResponse } from './common-source-opening.js';
import { airCorridor } from './air-corridor.js';
import { slidingBalls } from './ball-redistribution.js';
import { minimumBoxScatter, maximumBoxMean } from './box-flight-mass.js';
import { intersectRayHalfspaces } from './convex-flight-clearance.js';
const axes = [0, 1, 2],
  neg = (x) => [-x[1], -x[0]],
  sub = (a, b) => add(a, neg(b));
const times = (a, b) => (a && b ? Math.max(0, mul(I(a), I(b))[0]) : 0);
const norm = (v) =>
  sqrt(v.reduce((s, x) => add(s, mul(I(Math.max(-x[0], x[1])), I(Math.max(-x[0], x[1])))), I(0)));
const survive = (s, d) => beerEnclosure(mul(s, I(d))[1])[0];

// For each lamp the pane and every possible obstruction constrain the
// same endpoint pair. Use the pane's actual dual rows, including skew.
export function paneMean(box, gate, rows, k, sign, source, blocks, law, tint, sigma) {
  const depth = mul(I(sign), sub(gate.box[k], box[k]));
  const far = mul(I(sign), sub(source.box[k], gate.box[k]));
  if (!(depth[0] > 0 && far[0] > 0)) return;
  const fraction = (a, b) => div(I(a), add(I(a), I(b)));
  const span = [fraction(depth[0], far[1])[0], fraction(depth[1], far[0])[1]];
  const required = rows.flatMap((row) =>
    [row, row.map(neg)].map((row) => ({ row, origin: gate.origin, span, offset: I(1) })),
  );
  const points = Array.from({ length: 8 }, (_, i) => box.map((x, j) => I(x[(i >> j) & 1])));
  const opening = movingSourceResponse(source, points, undefined, box, blocks, required);
  if (!opening) return;
  const distance = (target) => norm(target.map((x, j) => sub(x, box[j])))[1];
  const toGate = distance(gate.box);
  const cosine = Math.min(
    1,
    Math.max(div(depth, I(toGate))[0], div(add(depth, far), I(distance(source.box)))[0]),
  );
  if (!(cosine > 0)) return;
  const path = Math.min(toGate, div(depth, I(cosine))[1]);
  const plate = Math.max(0, sub(I(1), law.range([cosine, 1]))[0]);
  return tint.map((v, c) => times(times(v, plate), times(opening.minimum, survive(sigma[c], path))));
}

// The volume kernel exp(-s*r)/(4*pi*r²) decreases in r. Integrating
// over each coordinate interval separately puts the minimum at a corner
// and maximum at the centre. The concave collision probability uses
// an upper mean length. These bounds iterate for every return.
export function confinedAir(box, mean, scatter, sigma, corridor) {
  const widths = box.map(([a, b]) => sub(I(b), I(a)));
  const minimum = minimumBoxScatter(widths, scatter, sigma),
    outer = Math.min(maximumBoxMean(widths), mul(I(0.5), norm(widths))[1]);
  const gain = scatter.map((s, c) => {
    if (!s) return [0, 0];
    const ratio = div(I(s), sigma[c]);
    const lower = minimum[c];
    const upper = Math.min(1, mul(ratio, sub(I(1), I(survive(sigma[c], outer))))[1]);
    return [lower, upper];
  });
  const first = mean.map((v, c) => (scatter[c] ? times(v, div(I(scatter[c]), sigma[c])[0]) : 0));
  const later = first.map((v, c) => times(v, div(I(gain[c][0]), sub(I(1), I(gain[c][0])))[0]));
  const balls = slidingBalls(box, scatter, sigma);
  function local(p, q, length) {
    const conditions = axes.flatMap((j) => {
      const d = sub(q[j], p[j]);
      return [
        [sub(p[j], I(box[j][0])), d],
        [sub(I(box[j][1]), p[j]), neg(d)],
      ];
    });
    const span = intersectRayHalfspaces([0, 1], conditions, false);
    if (!span || span[1] <= span[0]) return;
    const start = mul(I(span[0]), length)[1],
      width = mul(sub(I(span[1]), I(span[0])), length)[0];
    const weight = sigma.map((s) =>
      times(survive(s, start), Math.max(0, sub(I(1), beerEnclosure(Math.max(0, mul(s, I(width))[0])))[0])),
    );
    const returned = balls?.chord(p, q, span, length, first);
    return {
      first: first.map((v, c) => times(v, weight[c])),
      later: later.map((v, c) => Math.max(times(v, weight[c]), returned?.[c] ?? 0)),
    };
  }
  if (!corridor) return { mean, gain, first, later, balls, chord: local };
  const renewal = airCorridor(corridor, box, first, scatter, sigma);
  function chord(p, q, length) {
    const value = local(p, q, length) ?? { first: [0, 0, 0], later: [0, 0, 0] };
    return { first: value.first, later: renewal.chord(p, q, length, value.later) };
  }
  return { mean, gain, first, later, balls, chord, renewal };
}

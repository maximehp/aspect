// Recover individual quadrature weights only where the original physical
// chart moments determine them. Every positive chart term is a constraint
// sum B_j(p_t) w_t = K_ij. Endpoints in an unresolved nullspace stay unknown.
import { surfaceWeights } from '../../src/mixed/basis.js';
import { scanTerminalSites } from './terminal-directory.mjs';

export function recoverChartWeights(body, side, points, equation, samples, initial = new Map()) {
  const n = points.length,
    slots = new Map(),
    cols = points.map((p, i) => {
      const col = [];
      surfaceWeights(body, side, p, undefined, (j, b) => {
        if (!slots.has(j)) slots.set(j, { id: j, left: 0, sum: [0, 0, 0], err: [0, 0, 0], xor: 0 });
        const s = slots.get(j);
        s.left++;
        s.xor ^= i;
        col.push([s, b]);
      });
      return col;
    });
  const tau = (4 * samples + 32) * Number.EPSILON;
  for (let j = 0; j < equation.indices.length; j++) {
    const s = slots.get(equation.indices[j]);
    if (!s) continue;
    for (let k = 0; k < 3; k++) {
      s.sum[k] = equation.weights[3 * j + k];
      s.err[k] = tau * s.sum[k] + 1e-300;
    }
  }
  const queue = [],
    weights = new Map();
  function assign(i, w, radius) {
    const col = cols[i];
    weights.set(i, { w, radius });
    for (const [t, basis] of col) {
      t.xor ^= i;
      t.left--;
      for (let k = 0; k < 3; k++) {
        const term = w[k] * basis;
        t.err[k] += radius[k] * basis + 4 * Number.EPSILON * (Math.abs(t.sum[k]) + Math.abs(term)) + 1e-300;
        t.err[k] *= 1 + 4 * Number.EPSILON;
        t.sum[k] -= term;
      }
      if (t.left === 1) queue.push(t);
    }
  }
  for (const [i, { w, radius }] of initial) assign(i, w, radius);
  for (const s of slots.values()) if (s.left === 1) queue.push(s);
  for (let at = 0; at < queue.length; at++) {
    const s = queue[at];
    if (s.left !== 1) continue;
    const i = s.xor,
      col = cols[i],
      b = col.find(([t]) => t === s)[1];
    // Avoid amplifying a vanishing chart factor. Another independent hat
    // can still fix this point. Keep its uncertainty if no such hat exists.
    const w = s.sum.map((x) => x / b);
    const radius = s.err.map(
      (e, k) => (e / b + 4 * Number.EPSILON * Math.abs(w[k])) * (1 + 4 * Number.EPSILON) + 1e-300,
    );
    if (radius.some((e, k) => !(e < 1e-11 && w[k] >= -e))) continue;
    assign(i, w, radius);
  }
  return { weights, hats: slots.size, cells: cols.map((col) => Math.min(...col.map(([s]) => s.id))) };
}
export function collectChartWeights(archive, base, body, side, commission, straight) {
  if (body.fillet || !body.vertices || body.profile || body.nd !== 1)
    throw Error('Expected a matte planar chart');
  const key = (1 + body.index) * (side ? -1 : 1),
    terms = [],
    offsets = new Uint32Array(base.rows.length + 1),
    boxes = [],
    boxOffsets = new Uint32Array(base.rows.length + 1),
    unknown = new Uint16Array(base.rows.length),
    radius = new Float64Array(3 * base.rows.length);
  const counts = { noTerminal: 0, known: 0, full: 0, partial: 0, unresolved: 0, terms: 0, total: 0 };
  const audit = scanTerminalSites(archive.field, (i, keys, sites) => {
    const pts = [],
      ordinals = [];
    for (let j = 0; j < keys.length; j++)
      if (keys[j] === key) {
        pts.push(sites.subarray(6 * j, 6 * j + 3));
        ordinals.push(j);
      }
    if ((boxes.length + terms.length) * 8 > 16 * 1024 ** 2)
      throw RangeError('Chart drive exceeds its package budget');
    counts.total += pts.length;
    offsets[i] = terms.length / 6;
    boxOffsets[i] = boxes.length / 6;
    if (!pts.length) {
      counts.noTerminal++;
      return;
    }
    if (commission.has(i)) {
      counts.known++;
      return;
    }
    const evaluate = straight?.row(i),
      initial = new Map();
    if (evaluate)
      for (const [j, p] of pts.entries()) {
        const weight = evaluate(ordinals[j], p);
        if (weight) initial.set(j, weight);
      }
    const r = recoverChartWeights(body, side, pts, archive.equations[i], keys.length, initial);
    unknown[i] = pts.length - r.weights.size;
    counts[!unknown[i] ? 'full' : r.weights.size ? 'partial' : 'unresolved']++;
    const hulls = new Map();
    for (let j = 0; j < pts.length; j++)
      if (!r.weights.has(j)) {
        const cell = r.cells[j],
          p = pts[j];
        if (!hulls.has(cell)) hulls.set(cell, [...p, ...p]);
        const hull = hulls.get(cell);
        for (let k = 0; k < 3; k++) {
          hull[k] = Math.min(hull[k], p[k]);
          hull[3 + k] = Math.max(hull[3 + k], p[k]);
        }
      }
    for (const hull of hulls.values()) boxes.push(...hull);
    for (const [j, { w, radius: err }] of r.weights) {
      terms.push(...pts[j], ...w);
      for (let k = 0; k < 3; k++) radius[3 * i + k] += err[k];
    }
  });
  offsets[base.rows.length] = terms.length / 6;
  boxOffsets[base.rows.length] = boxes.length / 6;
  counts.hulls = boxes.length / 6;
  counts.terms = terms.length / 6;
  return {
    side: 2 * body.index + side,
    offsets,
    unknown,
    radius,
    boxOffsets,
    boxes: Float64Array.from(boxes),
    terms: Float64Array.from(terms),
    counts,
    audit,
  };
}

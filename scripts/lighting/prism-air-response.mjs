// Enclose changes to a quadratic volume source on a complete family of
// straight paths between opaque surfaces. The original affine donor masses
// integrate the same barycentric functions used by the known air supply.
import { restrictPrism, projectPrismEdges } from './prism-polynomial.mjs';
import { curvedEdges, reachableCurveBound } from './exterior-medium.mjs';
import { terminalDarkness } from './terminal-source-bounds.mjs';
const eps = Number.EPSILON;

export function prismMomentEnvelope(field) {
  const box = field.certificate.box;
  const length = 2 + Math.hypot(...box.high.map((h, k) => h - box.low[k]));
  const size = 1 + Math.max(...box.low.map(Math.abs), ...box.high.map(Math.abs));
  let slack = 0,
    cells = 0;
  const local = new Map();
  for (const r of field.g.regions.filter((r) => r.knownDirect)) {
    if (r.sigma.some((k) => !(k > 0 && length * k <= 2))) return;
    const scaleByCell = new Float64Array(r.tetra.length);
    local.set(r.index, scaleByCell);
    for (const [i, t] of r.tetra.entries()) {
      cells++;
      const slope = Math.max(...t.slopeScale);
      const faceError = (2e-13 + 2e-13 * length + 128 * eps * (size + length)) * slope;
      const partition =
        length * t.slopes[0].reduce((s, _, k) => s + Math.abs(t.slopes.reduce((a, v) => a + v[k], 0)), 0);
      scaleByCell[i] = 4 * faceError + partition + 128 * eps * (size + length) * slope;
      slack = Math.max(slack, scaleByCell[i]);
    }
  }
  // A clipped barycentric coordinate lies in [-slack,1+slack].
  // On x=sigma*length <= 2 the registrar's normalized exponential first
  // and second moments differ from the integrals by <1e-8 and <5e-7.
  // Six products of affine functions, including endpoint roundoff and
  // truncation of negative affine masses, cost < (80*slack+2e-5)*mass.
  if (!(slack < 0.001)) return;
  return { slack, cells, local };
}

export function preparePrismAir(archive, prisms, calibrations, envelope, classGain, sharedBudget) {
  if (!prisms || !envelope || !calibrations.size) return;
  const start = performance.now(),
    nom = archive.nominal,
    dark = terminalDarkness(nom);
  if (!dark) return;
  const inputs = [],
    rows = [],
    tetra = [];
  for (const r of nom.g.regions.filter((r) => r.knownDirect)) {
    for (const [j, t] of r.tetra.entries()) tetra.push({ r: r.index, j, t });
  }
  let highest = 0,
    terms = 0;
  const controls = new Map();
  for (const r of nom.g.regions.filter((r) => r.knownDirect)) {
    for (const [j, t] of r.tetra.entries())
      for (const [k, id] of t.indices.entries()) {
        if (controls.has(id)) continue;
        controls.set(id, inputs.length);
        inputs.push([r.index, j, k]);
        highest = Math.max(highest, id);
      }
  }
  for (const entry of prisms.rows) {
    if (!calibrations.has(entry.i) || !entry.entries.every(([key, b]) => dark(key, b))) continue;
    const eq = archive.equations[entry.i],
      indices = [],
      weights = [],
      mass = [0, 0, 0];
    for (const [j, id] of eq.indices.entries())
      if (controls.has(id)) {
        indices.push(id);
        for (let k = 0; k < 3; k++) {
          const w = eq.weights[3 * j + k];
          weights.push(w);
          mass[k] += w;
        }
      }
    terms += indices.length;
    const site = nom.rows[entry.i].p,
      bounds = entry.entries.map(([, b]) => b);
    const lo = site.map((x, k) => Math.min(x, ...bounds.map((b) => b.lo[k])) - 1e-6);
    const hi = site.map((x, k) => Math.max(x, ...bounds.map((b) => b.hi[k])) + 1e-6);
    const cells = [];
    for (const [idx, { t }] of tetra.entries())
      if (t.low.every((x, k) => x <= hi[k] && t.high[k] >= lo[k])) cells.push(idx);
    const row = {
      entry,
      cells: Uint32Array.from(cells),
      indices: Uint32Array.from(indices),
      weights: Float64Array.from(weights),
      mass,
    };
    row.polynomial = restrictPrism(row, site, cells, tetra, envelope);
    rows.push(row);
  }
  const bytes = rows.reduce(
    (n, r) =>
      n +
      r.indices.byteLength +
      r.weights.byteLength +
      r.cells.byteLength +
      Object.values(r.polynomial).reduce((t, a) => t + a.byteLength, 0) +
      24,
    0,
  );
  const { budgets, ...budgetStats } = sharedBudget ?? {};
  return {
    setup: {
      budgetStats,
      ms: performance.now() - start,
      rows: rows.length,
      terms,
      bytes,
      classGain,
      controls: inputs.length,
      slack: envelope.slack,
      cells: envelope.cells,
    },
    read(field, stable, feedback, stableErrors = new Map()) {
      const start = performance.now(),
        admitted = new Map(),
        test = terminalDarkness(field);
      const stats = {
        tested: 0,
        admitted: 0,
        notDark: 0,
        tooWide: 0,
        affineTerms: 0,
        edgeTerms: 0,
        projectedCells: 0,
        maximumRadius: 0,
        ms: 0,
      };
      if (!test || !feedback) return { admitted, stats };
      const edges = curvedEdges(field, nom);
      const changed = new Float64Array(18 * tetra.length);
      const losses = tetra.map(({ r, j, t }, index) => {
        const other = field.g.regions[r].tetra[j],
          slack = envelope.local.get(r)[j];
        for (let e = 0; e < 6; e++)
          for (let k = 0; k < 3; k++) changed[18 * index + 3 * e + k] = other.curve[e][k] - t.curve[e][k];
        return [0, 1, 2].map(
          (k) => Math.max(...t.curve.map((a, e) => Math.abs(a[k] - other.curve[e][k]))) * (80 * slack + 2e-5),
        );
      });
      const delta = new Float64Array(3 * (highest + 1));
      for (const [id, slot] of controls) {
        const [r, t, k] = inputs[slot];
        for (let c = 0; c < 3; c++)
          delta[3 * id + c] =
            field.g.regions[r].tetra[t].direct[k][c] - nom.g.regions[r].tetra[t].direct[k][c];
      }
      const uniformGain = classGain?.gain ?? feedback.maximumWeight / feedback.margin;
      const candidates = [],
        limit = 9.8e-7;
      function errorCost(i, radius, local) {
        return Math.max(
          ...radius.map((v, k) => (local ? v / (budgets[3 * i + k] || Number.MIN_VALUE) : v * uniformGain)),
        );
      }
      for (const row of rows) {
        const { entry, indices, weights, mass } = row;
        if (stable.has(entry.i)) continue;
        stats.tested++;
        if (!entry.entries.every(([key, b]) => test(key, b))) {
          stats.notDark++;
          continue;
        }
        const nominal = calibrations.get(entry.i),
          value = nominal.value.slice(),
          radius = nominal.radius.slice();
        const edge = reachableCurveBound(row, edges);
        const project = projectPrismEdges(row, changed);
        stats.projectedCells += row.polynomial.occupied.length;
        stats.edgeTerms += edge.shared;
        for (let k = 0; k < 3; k++) {
          let leak = 0;
          for (const ix of row.cells) leak = Math.max(leak, losses[ix][k]);
          let magnitude = Math.abs(value[k]);
          for (let j = 0; j < indices.length; j++) {
            const term = weights[3 * j + k] * delta[3 * indices[j] + k];
            value[k] += term;
            magnitude += Math.abs(term);
          }
          if (project.radius[k] < edge.assignedBound[k]) {
            value[k] += project.value[k];
            magnitude += Math.abs(project.value[k]);
          }
          radius[k] +=
            (1 + 8 * envelope.slack) * Math.min(project.radius[k], edge.assignedBound[k]) +
            mass[k] * leak +
            (magnitude + mass[k] * leak + 1) * (2 * indices.length + 16 * envelope.cells + 4096) * eps;
          radius[k] *= 1 + 16 * eps;
        }
        stats.affineTerms += indices.length;
        if (
          value.every((v, k) => Number.isFinite(v) && v > radius[k]) &&
          radius.every((v) => v >= 0 && Number.isFinite(v))
        )
          candidates.push({ i: entry.i, value, radius });
      }
      // Compare two independently certified simultaneous budgets. Mixing
      // their per-row choices would not certify the error of the union.
      let best;
      for (const local of budgets ? [false, true] : [false]) {
        let cost = 0;
        const selected = [];
        for (const [i, r] of stableErrors) cost = Math.max(cost, errorCost(i, r, local));
        if (local && cost > limit) continue;
        for (const c of candidates) {
          const next = errorCost(c.i, c.radius, local);
          if (next <= limit) {
            selected.push(c);
            cost = Math.max(cost, next);
          }
        }
        if (
          !best ||
          selected.length > best.selected.length ||
          (selected.length === best.selected.length && cost < best.cost)
        )
          best = { selected, cost, local };
      }
      for (const { i, value, radius } of best.selected) {
        admitted.set(i, { value, radius });
        stats.maximumRadius = Math.max(stats.maximumRadius, ...radius);
      }
      stats.admitted = admitted.size;
      stats.tooWide = stats.tested - stats.notDark - stats.admitted;
      stats.boundMethod = best.local ? 'spatial surplus' : 'uniform';
      stats.transportedRadius = best.cost;
      stats.ms = performance.now() - start;
      return { admitted, stats };
    },
  };
}

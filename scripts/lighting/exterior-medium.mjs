// The affine part of the known volume supply uses precisely the same
// attenuated barycentric chord weights as a volume coefficient. Bind by the
// one-sided physical site before using any nominal donor address.
export function mediumDriveControls(base, field, previous) {
  if (field.basis !== base || (previous && previous.basis !== base)) throw Error('Unrelated volume basis');
  const count = base.rows.length,
    affine = new Float64Array(3 * count),
    error = new Float64Array(3 * count);
  const sites = new Int32Array(count).fill(-1);
  let vertices = 0,
    cells = 0,
    edgeControls = 0;
  for (const region of field.g.regions) {
    if (!region.knownDirect) continue;
    const indices = region.supplyLayout.indices,
      old = previous?.g.regions[region.index];
    for (const [t, cell] of region.tetra.entries()) {
      const prior = old?.tetra[t];
      cells++;
      for (let j = 0; j < 4; j++) {
        const id = cell.indices[j],
          site = indices[10 * t + j];
        if (base.rows[id].r?.index !== region.index || (sites[id] >= 0 && sites[id] !== site))
          throw Error('One-sided supply cannot be represented by this volume coefficient');
        if (sites[id] === -1) vertices++;
        sites[id] = site;
        for (let k = 0; k < 3; k++) affine[3 * id + k] = cell.direct[j][k] - (prior?.direct[j][k] ?? 0);
      }
      let e = 0;
      for (let a = 0; a < 3; a++)
        for (let b = a + 1; b < 4; b++, e++) {
          for (let k = 0; k < 3; k++) {
            const v = Math.abs(cell.curve[e][k] - (prior?.curve[e][k] ?? 0)) * 0.5;
            for (const j of [a, b]) {
              const address = 3 * cell.indices[j] + k;
              error[address] = Math.max(error[address], v);
            }
          }
          edgeControls++;
        }
    }
  }
  return { affine, error, sites, vertices, cells, edgeControls };
}
export function mediumRow(row, controls) {
  const value = [0, 0, 0],
    radius = [0, 0, 0];
  let terms = 0;
  for (let j = 0; j < row.indices.length; j++) {
    const id = row.indices[j];
    if (controls.sites[id] < 0) continue;
    terms++;
    for (let k = 0; k < 3; k++) {
      value[k] += row.weights[3 * j + k] * controls.affine[3 * id + k];
      radius[k] += row.weights[3 * j + k] * controls.error[3 * id + k];
    }
  }
  return { value, radius, terms };
}

// A curved edge can contribute only if both barycentric functions have
// positive mass in this equation. Allocate each edge to its smaller donor
// mass. For edges assigned to i, sum_j lambda_j <= 1 bounds them together.
export function curvedEdges(field, previous) {
  const edges = new Map();
  for (const region of field.g.regions)
    if (region.knownDirect) {
      for (const [t, cell] of region.tetra.entries()) {
        let k = 0;
        for (let i = 0; i < 3; i++)
          for (let j = i + 1; j < 4; j++, k++) {
            const a = Math.min(cell.indices[i], cell.indices[j]),
              b = Math.max(cell.indices[i], cell.indices[j]);
            const key = a * field.rows.length + b;
            if (!edges.has(key)) edges.set(key, { a, b, weight: [0, 0, 0] });
            const { weight } = edges.get(key);
            for (let c = 0; c < 3; c++)
              weight[c] = Math.max(
                weight[c],
                Math.abs(cell.curve[k][c] - (previous?.g.regions[region.index].tetra[t].curve[k][c] ?? 0)),
              );
          }
      }
    }
  const byVertex = new Map();
  for (const e of edges.values())
    if (e.weight.some((v) => v !== 0)) {
      if (!byVertex.has(e.a)) byVertex.set(e.a, []);
      byVertex.get(e.a).push(e);
    }
  return byVertex;
}
export function reachableCurveBound(row, edges) {
  const ids = new Map();
  for (let j = 0; j < row.indices.length; j++) ids.set(row.indices[j], j);
  const assigned = new Map(),
    harmonic = [0, 0, 0];
  let shared = 0;
  for (const [id, j] of ids)
    for (const e of edges.get(id) ?? []) {
      const b = ids.get(e.b);
      if (b === undefined) continue;
      shared++;
      for (let k = 0; k < 3; k++) {
        const x = row.weights[3 * j + k],
          y = row.weights[3 * b + k],
          cost = e.weight[k];
        if (!x || !y || !cost) continue;
        const target = x < y ? j : b;
        if (!assigned.has(target)) assigned.set(target, [0, 0, 0]);
        const bound = assigned.get(target);
        bound[k] = Math.max(bound[k], cost);
        harmonic[k] += cost * (Math.min(x, y) / (1 + Math.min(x, y) / Math.max(x, y)));
      }
    }
  const bound = [0, 0, 0];
  for (const [j, v] of assigned) for (let k = 0; k < 3; k++) bound[k] += row.weights[3 * j + k] * v[k];
  return {
    bound: bound.map((v, k) => Math.min(v, harmonic[k]) * (1 + (shared + 4) * 4 * Number.EPSILON)),
    assignedBound: bound.map((v) => v * (1 + (shared + 4) * 4 * Number.EPSILON)),
    shared,
  };
}

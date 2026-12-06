// Share material expressions by physical side and air controls by one-sided
// vertex. Preserve the finite aperture evaluation at every retained terminal.
import { localDrive } from '../../src/mixed/transport.js';
import { firstHit } from '../../src/mixed/geometry.js';

export function compileSourceRecord(row, equation, base, members) {
  const slots = [],
    residual = [],
    affine = [],
    sides = [],
    endpoints = [];
  const inputs = new Map();
  for (let j = 0; j < row.medium.length; j += 4) {
    const slot = row.medium[j],
      [region, tet, corner] = members[slot];
    const id = corner < 4 ? base.g.regions[region].tetra[tet].indices[corner] : -1;
    if (id < 0) {
      slots.push(slot);
      residual.push(...row.medium.subarray(j + 1, j + 4));
      continue;
    }
    if (inputs.has(id)) return;
    inputs.set(id, [slot, row.medium.subarray(j + 1, j + 4)]);
  }
  for (let j = 0; j < equation.indices.length; j++) {
    const id = equation.indices[j],
      pair = inputs.get(id);
    if (!pair) continue;
    const [slot, w] = pair;
    inputs.delete(id);
    if (w.every((v, k) => v === equation.weights[3 * j + k])) affine.push(j);
    else {
      slots.push(slot);
      residual.push(...w);
    }
  }
  for (const [slot, w] of inputs.values()) {
    slots.push(slot);
    residual.push(...w);
  }
  for (let j = 0; j < row.sides.length; j += 6) {
    const [id, start, length] = row.sides.subarray(j, j + 3),
      gloss = !!base.g.shapes[id >> 1].profile;
    sides.push(id, endpoints.length, length / 9, ...row.sides.subarray(j + 3, j + 6));
    for (let i = start; i < start + length; i += 9) {
      endpoints.push(...row.surface.subarray(i, i + (gloss ? 6 : 3)), ...row.surface.subarray(i + 6, i + 9));
    }
  }
  const compact = {
    prior: row.prior,
    constant: row.constant,
    escape: row.escape,
    equation,
    sides: Float64Array.from(sides),
    surface: Float64Array.from(endpoints),
    slots: Uint32Array.from(slots),
    weights: Float64Array.from(residual),
    affine: Uint32Array.from(affine),
  };
  compact.bytes =
    24 +
    [compact.escape, compact.sides, compact.surface, compact.slots, compact.weights, compact.affine].reduce(
      (s, v) => s + v.byteLength,
      0,
    );
  return compact;
}

// Fetch the actual current combined (limited) supply for each distinct
// control once. Zero-brightness regions are unchanged by this representation.
export function bindSourceControls(field, members) {
  const values = new Float64Array(3 * members.length),
    vertices = new Float64Array(field.values.length);
  const sites = new Map();
  for (let i = 0; i < members.length; i++) {
    const [r, t, j] = members[i],
      cell = field.g.regions[r].tetra[t],
      a = j < 4 ? cell.direct[j] : cell.curve[j - 4];
    values.set(a, 3 * i);
    if (j < 4) {
      const id = cell.indices[j],
        other = sites.get(id);
      if (other !== undefined && other !== i) return;
      sites.set(id, i);
      vertices.set(a, 3 * id);
    }
  }
  return { values, vertices };
}

export function readCompiledSource(row, field, controls, capture, work, change, nominal, motion, escape) {
  const rgb = row.constant.slice(),
    stable = capture.stableSides(row.prior, field, work);
  for (let j = 0; j < row.sides.length; j += 6) {
    const [id, start, count] = row.sides.subarray(j, j + 3);
    if (stable.has(id)) {
      for (let k = 0; k < 3; k++) rgb[k] += row.sides[j + 3 + k];
      work.skippedMaterialReads = (work.skippedMaterialReads ?? 0) + count;
      continue;
    }
    const body = field.g.shapes[id >> 1],
      stride = body.profile ? 9 : 6;
    if (motion && body.vertices && count >= 16) {
      const correction = motion(row, id, start, count, stride);
      for (let k = 0; k < 3; k++) rgb[k] += row.sides[j + 3 + k] + correction[k];
      continue;
    }
    const affected = change?.(row.prior, body, id % 2, row.surface, start, count, stride, work);
    const delta = affected && 2 * affected.length < count;
    if (delta) for (let k = 0; k < 3; k++) rgb[k] += row.sides[j + 3 + k];
    const reads = delta ? affected.length : count;
    for (let index = 0; index < reads; index++) {
      const p = delta ? affected[index] : start + index * stride;
      const wo = body.profile ? row.surface.subarray(p + 3, p + 6) : undefined,
        point = row.surface.subarray(p, p + 3);
      const value = localDrive(field.g, field.paths, body, point, id % 2, wo);
      if (delta) {
        const old = localDrive(nominal.g, nominal.paths, nominal.g.shapes[body.index], point, id % 2, wo);
        for (let c = 0; c < 3; c++) value[c] -= old[c];
      }
      for (let c = 0; c < 3; c++) rgb[c] += value[c] * row.surface[p + stride - 3 + c];
    }
    if (delta) {
      work.provedUnchanged = (work.provedUnchanged ?? 0) + count - reads;
      work.nominalMaterialReads = (work.nominalMaterialReads ?? 0) + reads;
    }
    work.surfaceReads += reads * (delta ? 2 : 1);
  }
  const e = row.escape;
  const boundary = escape?.(row);
  if (boundary) for (let k = 0; k < 3; k++) rgb[k] += boundary[k];
  else
    for (let i = 0; i < e.length; i += 9) {
      const hit = firstHit(field.exterior, e.subarray(i, i + 3), e.subarray(i + 3, i + 6));
      if (hit && !hit.side) for (let c = 0; c < 3; c++) rgb[c] += e[i + 6 + c] * hit.shape.le[c];
    }
  if (!boundary) work.escapeTests += (e.length / 9) * field.exterior.shapes.length;
  for (let j = 0; j < row.slots.length; j++) {
    const p = 3 * row.slots[j];
    for (let k = 0; k < 3; k++) rgb[k] += row.weights[3 * j + k] * controls.values[p + k];
  }
  for (const j of row.affine) {
    const p = 3 * row.equation.indices[j];
    for (let k = 0; k < 3; k++) rgb[k] += row.equation.weights[3 * j + k] * controls.vertices[p + k];
  }
  work.mediumMoments += row.slots.length;
  work.donorVertexTerms = (work.donorVertexTerms ?? 0) + row.affine.length;
  return rgb;
}

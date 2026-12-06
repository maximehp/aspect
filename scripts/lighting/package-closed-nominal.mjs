// Publish a field from a read-only, authenticated exterior registration. The
// original scene packet remains the calibration input to subsequent edits.
import { createHash, randomUUID } from 'node:crypto';
import { gzipSync, gunzipSync } from 'node:zlib';
import { readFileSync, writeFileSync, renameSync } from 'node:fs';
import { geometry } from '../../src/mixed/geometry.js';
import { bindExteriorField } from '../../src/mixed/exterior-supply.js';
import { closedSide, closedEquation, opaqueEnclosures } from '../../src/mixed/opaque-domains.js';
import { closedDomainShader } from '../../src/mixed/opaque-domain-shader.js';
import { mixedDevice } from './mixed-program.mjs';
import { restoreExteriorDonors } from './exterior-nominal.mjs';
import { loadExteriorBasis } from './exterior-basis-file.mjs';
import { closedNominalResponse } from './region-feedback.mjs';
import { sceneHash } from '../studio-response-file.mjs';

export async function packageClosedNominal(room, samples, seed) {
  const start = performance.now(),
    scene = sceneHash(room);
  const assets = new URL('../../assets/lighting/', import.meta.url);
  const original = JSON.parse(gunzipSync(readFileSync(new URL(scene + '.json.gz', assets))));
  const words = (s) => new Float32Array(Uint8Array.from(Buffer.from(s, 'base64')).buffer);
  const hash = (bytes) => createHash('sha256').update(bytes).digest('hex');
  const bank = words(original.bank),
    geo = words(original.geo);
  const identity = (program) =>
    createHash('sha256')
      .update(program)
      .update(String(original.posedSource ?? 0))
      .update(new Uint8Array(geo.buffer))
      .update(new Uint8Array(bank.buffer))
      .digest('hex');
  if (
    original.scene !== scene ||
    original.program !== hash(original.shader) ||
    identity(original.program) !== original.field
  )
    throw Error('Original field differs from declared identity');
  const basis = loadExteriorBasis(room, geometry(room), samples, seed);
  if (!basis) throw Error('No authenticated physical basis for this scene');
  const { base, commission } = basis;
  const archived = await restoreExteriorDonors(
    room,
    { ...original, bank, geo },
    { commissioned: commission, bind: (next) => bindExteriorField(base, room, next) },
    mixedDevice,
    samples,
  );
  if (!archived) throw Error('Original registration failed authentication');
  const f = archived.nominal,
    boxes = opaqueEnclosures(f.g),
    rows = archived.equations.slice(),
    fixed = new Set();
  for (const [i, r] of f.rows.entries())
    if (closedSide(boxes, r.p, r.n, r.s) >= 0) {
      rows[i] = closedEquation();
      fixed.add(i);
    }
  const response = closedNominalResponse(rows, f.values, fixed, 2e-9);
  if (!response) throw Error('Could not certify closed-component response');
  const { delta, ...solve } = response,
    packing = [0, 0, 0];
  let exteriorChanged = 0;
  for (const i of f.rows.keys()) {
    let changed = false;
    for (let k = 0; k < 3; k++) {
      const j = 3 * i + k,
        v = f.values[j] + delta[j];
      bank[4 * i + k] = v;
      if (fixed.has(i) && bank[4 * i + k] !== 0) throw Error('Nonzero cavity');
      packing[k] = Math.max(
        packing[k],
        Math.abs(bank[4 * i + k] - v) + Number.EPSILON * (Math.abs(f.values[j]) + Math.abs(delta[j])),
      );
      changed ||= bank[4 * i + k] !== f.values[j];
    }
    if (changed && !fixed.has(i)) exteriorChanged++;
  }
  const bound = solve.bound.map((x, k) => (x + packing[k]) * (1 + 4 * Number.EPSILON));
  if (Math.max(...bound) > 1e-6) throw Error('Packed correction failed the whole-operator error budget');
  const shader = closedDomainShader(original.shader, boxes),
    program = hash(shader),
    field = identity(program);
  const proof = {
    registrationField: original.field,
    boxes,
    closedRows: fixed.size,
    exteriorChanged,
    packing,
    bound,
  };
  const output = {
    ...original,
    field,
    shader,
    program,
    bank: Buffer.from(bank.buffer).toString('base64'),
    stats: { ...original.stats, closedNominal: proof },
  };
  const bytes = gzipSync(JSON.stringify(output));
  const packetPath = new URL(field + '.json.gz', assets);
  const packetTemp = new URL(field + '.' + randomUUID() + '.tmp', assets);
  writeFileSync(packetTemp, bytes);
  renameSync(packetTemp, packetPath);
  const path = new URL('published.json', assets),
    temp = new URL('published.' + randomUUID() + '.tmp', assets);
  const catalog = JSON.parse(readFileSync(path));
  catalog[scene] = field;
  writeFileSync(temp, JSON.stringify(catalog, null, 2) + '\n');
  renameSync(temp, path);
  return { scene, field, program, proof, solve, bytes: bytes.length, ms: performance.now() - start };
}

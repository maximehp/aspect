// Admission is by nominal field, physical basis and registrar version. This
// binds the archive only on the exterior certificate's fixed donor rule.
import { createHash } from 'node:crypto';
import { readFileSync } from 'node:fs';
import { readNominalDonors, readTerminalRoster } from './nominal-donors.mjs';
import { registrationSourceLayout } from '../../src/mixed/registration-source-reuse.js';

// The legacy writer audited all rows against the same solved nominal packet.
// The reader below verifies both rosters, the packed geometry/coefficients
// and the current capture where they overlap. Pin the unchanged registration
// code separately, since packing the same chart is insufficient on its own.
function registrarIdentity() {
  const hash = createHash('sha256');
  for (const path of [
    '../../src/mixed/geometry.js',
    '../../src/mixed/basis.js',
    '../../src/mixed/transport.js',
    '../../src/cpu-geometry.js',
    '../../src/mixed/rounded-field.js',
    '../../src/mixed/exterior-supply.js',
  ]) {
    hash.update(readFileSync(new URL(path, import.meta.url)));
  }
  return hash.digest('hex');
}
function equalBytes(a, b) {
  return (
    a.byteLength === b.byteLength &&
    Buffer.from(a.buffer, a.byteOffset, a.byteLength).equals(
      Buffer.from(b.buffer, b.byteOffset, b.byteLength),
    )
  );
}
export async function restoreExteriorDonors(room, nominal, session, pack, samples, published) {
  if (
    !nominal ||
    !session.commissioned ||
    registrarIdentity() !== 'b3e56ce71b7b7e1807fc57bda8ea2c73ed06f03c7aabe39444cd6aad4729d98d'
  )
    return;
  const field = session.bind(room),
    count = field?.rows.length;
  if (!count || nominal.stats.coordinates !== count || nominal.stats.oneLegIntegrations !== count * samples)
    return;
  for (let i = 0; i < count; i++)
    for (let k = 0; k < 3; k++) field.values[3 * i + k] = nominal.bank[4 * i + k];
  // The original broad phase read the authored box bounds. Require the
  // restored nominal solids to have exactly those same lower/upper faces.
  if (
    field.g.shapes.some(
      (s) =>
        s.fillet &&
        ['min', 'max'].some(
          (k) => !s.box.bounds?.[k] || s.bounds[k].some((v, j) => v !== s.box.bounds[k][j]),
        ),
    )
  )
    return;
  const current = pack(field);
  if (!equalBytes(current.bank, nominal.bank) || !equalBytes(current.geo, nominal.geo)) return;
  const data = await readNominalDonors(nominal.field, count, nominal.stats.terms);
  if (!data || data.format !== '90b40fdc4d857dc2b758ea967f39fe579d5de8feee93952155cea549ffdf0615') return;
  for (const [i, row] of session.commissioned) {
    const stored = data.equations[i];
    if (!equalBytes(row.indices, stored.indices) || !equalBytes(row.weights, stored.weights)) return;
  }
  const roster = await readTerminalRoster(
    nominal.field,
    data.equations,
    samples,
    registrationSourceLayout(room, field),
  );
  if (!roster || roster.format !== '03775a4e972009702026f413a9ec342d7da07a44eee894400d7ec6bec1960664') return;
  const { equations, ...receipt } = data,
    { covered, ...sourceReceipt } = roster;
  // The corrected display packet can seed the static response only on the
  // authenticated physical registration. The edit solver checks its complete
  // residual on the amended rows, including each exterior recipient.
  const reusable = published?.stats?.closedNominal?.registrationField === nominal.field &&
    nominal.scene === published.scene && equalBytes(nominal.geo, published.geo) &&
    equalBytes(nominal.bank.subarray(4*count), published.bank.subarray(4*count));
  const closedGuess = reusable ? Float64Array.from(field.values,(v,i)=>
    published.bank[4*Math.floor(i/3)+i%3]-v) : undefined;
  return {
    closedGuess,
    equations,
    covered,
    nominal: field,
    receipt: {
      ...receipt,
      sourceReceipt,
      coordinates: count,
      terms: nominal.stats.terms,
      geoWords: current.geo.length,
      bankWords: current.bank.length,
      packedNominalMedium: true,
      checkedRows: session.commissioned.length,
      terminalComplete: covered.reduce((n, v) => n + Number(v === samples), 0),
      nominalBindMs: field.bindMs,
    },
  };
}

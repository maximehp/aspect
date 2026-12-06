// Register the continuous material elements once. A coating edit changes the
// original source and receiving rows and reuses the same geometric transport.
import { spawnSync } from 'node:child_process';
import { readFileSync, writeFileSync, rmSync } from 'node:fs';
import { join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { flight, registerTransport } from './backend.mjs';
import { bind } from './field.mjs';
import { enrich } from './enrich.mjs';
import { prepareDrive } from './drive.mjs';
import { conformingElements } from './conforming-elements.mjs';
import { settledContacts } from './settled-contact.mjs';
import { authoredContact } from './authored-contact.mjs';
import { contactSegments } from './contact-charts.mjs';
import { world } from './charts.mjs';
import { litEdgeElements } from './lit-edge-elements.mjs';
import { gapElements } from './gap-elements.mjs';

export function sharedElementsSupported(seed) {
  return seed.charts.every(
    (c) =>
      c.dead ||
      (c.axes && [1, 2].includes(c.degree)) ||
      (c.degree === 2 &&
        c.bounds &&
        !c.uvQuad &&
        !c.polarSheet &&
        c.cornerParent === undefined &&
        c.overlapId === undefined),
  );
}

export function sharedMatteSession(seed, { materialOwner = null, saveOperator = null } = {}) {
  if (!sharedElementsSupported(seed)) throw Error('Unsupported continuous sheet coordinates');
  const start = performance.now(),
    room = seed.room,
    geometry = world(room);
  const pilot = bind(seed),
    directions = 256;
  const drive = prepareDrive(geometry, seed, directions, seed.options.flatPairDrive);
  let sheets = seed.charts.filter((c) => !c.axes),
    probes = 0;
  for (const fraction of [0.65, 0.45]) {
    const refined = enrich(
      geometry,
      { ...seed, charts: sheets },
      pilot,
      flight,
      fraction,
      directions,
      drive,
    );
    sheets = refined.charts;
    probes += refined.probes;
  }
  const refined = { ...seed, charts: [...sheets, ...seed.charts.filter((c) => c.axes)] };
  const graded = conformingElements(geometry, litEdgeElements(geometry, gapElements(geometry, refined)));
  const registration = { reuseChartSelection: true },
    donor = [];
  if (materialOwner !== null) {
    if (!room.rectangles[materialOwner]?.color.every((v) => v > 0))
      throw Error('Missing positive donor coordinates');
    registration.sourceOwner = materialOwner;
    registration.donorRow = (_, supply) => donor.push(...supply);
  }
  const { dir, packet, stats } = registerTransport(room, seed.options, registration, graded);
  const close = () => rmSync(dir, { recursive: true, force: true });
  try {
    const compiled = authoredContact(packet);
    if (compiled.contactSupport?.unresolved.length) throw Error('Incomplete shared contact support');
    writeFileSync(
      join(dir, 'geometry.json'),
      JSON.stringify({ charts: packet.charts, contacts: contactSegments(geometry) }),
    );
    if (materialOwner !== null) {
      writeFileSync(join(dir, 'source-donor'), Buffer.from(Float64Array.from(donor).buffer));
      writeFileSync(join(dir, 'material-owner.json'), JSON.stringify(materialOwner));
    }
    function settle(target, color = null) {
      const begin = performance.now();
      const args = [
        fileURLToPath(new URL('./shared-matte.py', import.meta.url)),
        dir,
        join(dir, 'geometry.json'),
        join(dir, 'coefficients'),
      ];
      if (color) args.push(JSON.stringify(color));
      const cpu = spawnSync(process.env.ASPECT_RESEARCH_PYTHON ?? 'python3', args, {
        encoding: 'utf8',
        env: { ...process.env, OPENBLAS_NUM_THREADS: '1', VECLIB_MAXIMUM_THREADS: '1' },
      });
      if (cpu.status !== 0)
        throw Error(cpu.stderr || cpu.error?.message || 'Conforming equilibrium failed');
      const solver = JSON.parse(cpu.stdout),
        data = readFileSync(join(dir, 'coefficients'));
      const coeff = Array.from(
        new Float64Array(data.buffer.slice(data.byteOffset, data.byteOffset + data.byteLength)),
      );
      if (
        coeff.length !== 3 * stats.unknownsPerChannel ||
        !coeff.every((v) => Number.isFinite(v) && v >= 0)
      )
        throw Error('Incomplete nonnegative material solution');
      const result = settledContacts({
        ...compiled,
        room: target,
        coeff,
        kind: 'positive-bernstein-matte',
        stats: {
          ...stats,
          solver,
          rank: coeff.length / 3,
          coefficientBytes: data.byteLength,
          oneLegIntegrations: color ? 0 : coeff.length / 3 + probes,
          residualProbes: color ? 0 : probes,
          collectiveSolves: solver.bands.reduce((n, b) => n + b.rounds, 0),
          geometryRegistrations: color ? 0 : 1,
          newGeometryFactors: 0,
          newMaterialFactors: solver.bands.reduce((n, b) => n + b.rounds, 0),
          preparationMs: performance.now() - (color ? begin : start),
        },
      });
      result.stats.oneLegIntegrations += result.stats.contactIntegrations ?? 0;
      result.stats.preparationMs = performance.now() - (color ? begin : start);
      return result;
    }
    const initial = settle(room);
    if (saveOperator) saveOperator(dir);
    function material(target) {
      if (materialOwner === null) throw Error('Unregistered donor');
      const color = target.rectangles[materialOwner].color;
      const restored = {
        ...target,
        rectangles: target.rectangles.map((s, i) =>
          i === materialOwner ? { ...s, color: room.rectangles[i].color } : s,
        ),
      };
      if (JSON.stringify(restored) !== JSON.stringify(room))
        throw Error('Coating edit changed the source or geometry');
      return color.every((v, k) => v === room.rectangles[materialOwner].color[k])
        ? initial
        : settle(target, color);
    }
    return { initial, material, close };
  } catch (error) {
    close();
    throw error;
  }
}

export function prepareSharedMatte(seed, options) {
  const session = sharedMatteSession(seed, options);
  try {
    return session.initial;
  } finally {
    session.close();
  }
}

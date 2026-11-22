// Exact direct terms of the original room equations for offline Schur evaluation.
// The production compiler and this adapter use the same physical incidence laws.
import { readFileSync } from 'node:fs';
import { buildRoom } from '../../src/room.js';
import { sceneGeometry } from '../../src/cpu-geometry.js';
import { exact } from '../../src/authored-scalar.js';
import { compileIncidence, bindIncidence, obstructed } from '../../src/optical-incidence.js';
import { emissionAt, emissionExpression } from '../../src/spatial-emission.js';
import { commonField, quadraticField, rationalField } from '../../src/quadratic-scalar.js';
import { squaredCosineDensity, squaredLamp } from '../../src/transfer-density.js';
import { studioStudies, sceneHash } from '../../scripts/studio-response-file.mjs';

const job = JSON.parse(readFileSync(0));
const study = studioStudies.find(([name]) => name === job.name);
if (!study) throw Error('Unknown studio configuration');
const scene = buildRoom(study[1]);
if (sceneHash(scene) !== job.sceneHash) throw Error('Input belongs to a different physical scene');
const pose = sceneGeometry(scene),
  g = compileIncidence(pose.shapes);
const light = bindIncidence(g, pose.lightPosition);
const dark = [0, 0, 0].map(exact),
  indices = new Map(pose.shapes.map((s, i) => [s.id, i]));
const emission = pose.shapes.map(emissionExpression);
function scalar(x) {
  return x?.a === undefined ? exact(x) : { a: exact(x.a), b: exact(x.b) };
}
// Each exact outgoing scalar names the radicals the shared kernel introduced.
function terms(x, roots) {
  if (!roots.length) return x;
  return { a: terms(x.a, roots.slice(1)), b: terms(x.b, roots.slice(1)), root: String(roots[0]) };
}
const points = job.points.map(({ owner: [name, side], p, normal, radical }) => {
  const extension = radical ? quadraticField(BigInt(radical)) : undefined,
    real = extension ?? rationalField;
  if (extension && real.h < 2n) throw Error('Expected an irrational native chart');
  const i = indices.get(name);
  if (i === undefined || ![-1, 1].includes(side)) throw Error('Unknown oriented endpoint');
  const n = g[i].sheet
    ? g[i].sheet.support.slice(0, 3).map((v) => exact({ n: v * BigInt(side), d: 1n }))
    : normal.map(scalar);
  const pos = p.map(scalar).map(real.from);
  if (!emission[i]) throw Error('Unresolved emission');
  const lamp =
    pose.lampRGB.some(Boolean) && !obstructed(light, pos, i, extension)
      ? squaredLamp(pos, n, null, pose.lightPosition, pose.shapes[i].color, pose.lampRGB, real)
      : null;
  return {
    i,
    pos,
    n: n.map(real.from),
    extension,
    lampSquared: (lamp ?? dark.map(real.from)).map((x) => terms(x, extension ? [extension.h] : [])),
    emission: emissionAt(emission[i], pos, real).map((x) => terms(x, extension ? [extension.h] : [])),
    rho: pose.shapes[i].color.map(exact),
  };
});
const kernels = job.pairs.map(([a, b]) => {
  const x = points[a],
    y = points[b];
  const c = commonField(x.extension, y.extension),
    real = c.field ?? rationalField;
  const squared = squaredCosineDensity(
    g,
    x.i,
    x.pos.map(c.left),
    x.n.map(c.left),
    y.i,
    y.pos.map(c.right),
    y.n.map(c.right),
    c.field,
  );
  const roots = !c.field
    ? []
    : c.field === x.extension || c.field === y.extension
      ? [c.field.h]
      : [y.extension.h, x.extension.h];
  return squared
    ? x.rho.map((v) => terms(real.mul(real.from(v), real.mul(real.from(v), squared)), roots))
    : dark;
});
console.log(
  JSON.stringify(
    { supplied: points.map(({ lampSquared, emission }) => ({ lampSquared, emission })), kernels },
    (_, v) => (v?.n !== undefined && v?.d !== undefined ? v.n + '/' + v.d : v),
  ),
);

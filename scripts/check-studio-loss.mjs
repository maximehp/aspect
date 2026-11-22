// Independent angular launches verify the geometric loss test. Each full-room
// candidate uses the same finite cavity coefficients as its image/paper records.
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { buildRoom } from '../src/room.js';
import { sceneGeometry } from '../src/cpu-geometry.js';
import { exact, subQ, roundedNumber } from '../src/authored-scalar.js';
import { compileSurfaceLight } from '../research/lighting/compile-surface-light.js';
import { coefficientMasses } from '../research/lighting/coefficient-bound.js';
import { angularLossGeometry, lossCertificate, discDeficit } from '../research/lighting/adjoint-loss.js';
import { referenceGeometry } from './reference-geometry.mjs';
import { studioStudies, sceneHash, loadCavityResponse, studioResponsePath } from './studio-response-file.mjs';
const signed = JSON.parse(readFileSync('benchmarks/studio-residual.json'));
const endpoints = JSON.parse(readFileSync('benchmarks/studio-lamp-endpoints.json')).studies;
const studies = [];
for (const [index, [study, edits]] of studioStudies.entries()) {
  const room = buildRoom(edits),
    pose = sceneGeometry(room),
    geometry = angularLossGeometry(pose);
  const prepared = loadCavityResponse(studioResponsePath(study), room);
  const field = compileSurfaceLight(pose, null, prepared);
  const old = signed[index].certificate.coefficientBound;
  assert.equal(signed[index].paper.referenceSceneHash, sceneHash(room));
  assert(
    field.certificate.coefficientBound.every((c, k) =>
      Object.keys(c).every((key) => BigInt(c[key]) <= BigInt(old[k][key])),
    ),
  );
  const masses = coefficientMasses(pose, field.surfaces, field.cavity);
  const proof = lossCertificate(pose, geometry, masses);
  assert(proof.every((c, k) => Number(c.errorCeiling) < Number(old[k].supplyAndCorrectionErrorCeiling)));
  const ref = referenceGeometry(room);
  let seed = 0x68fc1a;
  function random() {
    seed ^= seed << 13;
    seed ^= seed >>> 17;
    seed ^= seed << 5;
    return ((seed >>> 0) + 0.5) / 4294967296;
  }
  const audit = [];
  // Include off-centre positions outside each edge of the room's transverse band.
  const wall = room.rectangles.findIndex((s) => s.id === 'exterior-wall'),
    s = room.rectangles[wall];
  const id = geometry.faces.findIndex((t) => t.owner === pose.authoredToSurface[wall] && t.sign === 1);
  const cap = roundedNumber(geometry.available[id]);
  assert(cap <= 0.5);
  for (const [u, v] of [
    [0, 0],
    [-0.8, 0],
    [0.8, 0],
    [0, -0.8],
    [0, 0.8],
    [0.7, -0.8],
    [-0.7, 0.8],
  ]) {
    const p = s.center.map((c, k) => c + u * s.axisU[k] + v * s.axisV[k]);
    const N = 32768;
    let hits = 0;
    for (let j = 0; j < N; j++) {
      const a = random(),
        t = 2 * Math.PI * random(),
        r = Math.sqrt(a);
      if (ref.trace(p, [Math.sqrt(1 - a), r * Math.cos(t), r * Math.sin(t)], wall)[0] >= 0) hits++;
    }
    const rate = hits / N,
      se = Math.sqrt((rate * (1 - rate)) / N);
    assert(rate < cap + 5 * se);
    audit.push({ uv: [u, v], directions: N, intercepted: hits, fraction: rate, standardError: se });
  }
  const previousImage = JSON.parse(readFileSync('benchmarks/' + study + '-response.json'));
  const input = endpoints[index];
  assert.equal(input.sceneHash, sceneHash(room));
  const discs = input.completeProducts
    .filter((p) => room.lampRGB.some(Boolean))
    .map((p) => discDeficit(pose, field, p));
  assert.equal(new Set(discs.map((d) => d.target + '/' + d.side)).size, discs.length);
  const fullFaceDeficits = [];
  const lower = proof.map(() => 0n),
    imbalanceLower = proof.map(() => 0n);
  for (const d of discs) {
    const p = input.completeProducts.find((p) => p.receiver === d.target);
    const node = 2 * pose.shapes.findIndex((s) => s.id === d.target) + d.side;
    const actual = p.completeFacePower.powers.find((row) => row.event === 'arrived').integratedRGB;
    const gaps = actual.map(([lo], k) => subQ(exact(lo), masses.correction[node][k]));
    const convert = (x) => (x.n > 0n ? (x.n * 1000000000n) / x.d : 0n);
    const best = gaps.map((v, k) => (convert(v) > convert(d.best[k]) ? convert(v) : convert(d.best[k])));
    for (let k = 0; k < 3; k++) lower[k] += best[k];
    // r = TB + TH - H. Reciprocity restricts TH here to these oriented
    // traces. Verify the sign of their actual stored correction expressions.
    const index = geometry.faces.findIndex((t) => 2 * t.owner + t.side === node);
    const inputs = geometry.faces.filter((_, j) => geometry.caps[index][j].n);
    const positive = inputs.every((t) => {
      if (field.cavity && [field.cavity.wallNode, field.cavity.paperNode].includes(2 * t.owner + t.side))
        return false;
      const side = field.surfaces[t.owner].sides[t.side];
      return (
        [side.region, ...side.cuts.map((c) => c.region)].every((r) => !r.constant) &&
        side.groups.every((g) =>
          g.terms.every((term) => term[3] > 0 && term.slice(4, 8).every((x) => x >= 0)),
        )
      );
    });
    if (positive) for (let k = 0; k < 3; k++) imbalanceLower[k] += best[k];
    fullFaceDeficits.push({
      target: d.target,
      side: d.side,
      possibleInputs: inputs.map((t) => pose.shapes[t.owner].id + '/' + t.side),
      nonnegativeIncomingCorrection: positive,
      reflectedPowerLower: actual.map((a) => a[0]),
      candidateCorrectionMass: masses.correction[node].map((q) => q.n + '/' + q.d),
      areaErrorLowerBillionths: gaps.map((v) => String(convert(v))),
    });
  }
  if (study === 'studio') assert(lower.every((x) => x > 0n));
  studies.push({
    study,
    sceneHash: sceneHash(room),
    orientedTraces: geometry.faces.length,
    horizonExcludedPairs: geometry.exclusions,
    mandatoryInterceptions: geometry.required.flatMap((row, i) =>
      row.map(([j, m]) => ({
        source: pose.shapes[geometry.faces[i].owner].id,
        sourceSide: geometry.faces[i].side,
        receiver: pose.shapes[geometry.faces[j].owner].id,
        receiverSide: geometry.faces[j].side,
        fractionLower: m.n + '/' + m.d,
      })),
    ),
    exteriorCaptureUpper: cap,
    independentCosineLaunches: audit,
    physicalSignedResidual: signed[index].signedIntegratedResidual,
    paper: signed[index].paper,
    comparisonImage: study + '-response.json',
    imageResolution: [previousImage.width, previousImage.height],
    comparisonMeanReflected: previousImage.meanReflected,
    independentMeanReflected: previousImage.referenceReflected,
    fullFaceDeficits,
    coefficientCertificate: field.certificate.coefficientBound,
    certifiedDeficitDiscs: discs.map(({ best, ...row }) => row),
    areaErrorLowerBillionths: lower.map(String),
    absoluteResidualLowerBillionths: imbalanceLower.map(String),
    perChannel: proof,
  });
}
console.log(
  JSON.stringify(
    {
      scope:
        'Signed physical imbalance and absolute whole-boundary L1 error of the offline candidate with exact physical supplied term. Escape and lifetime weights bound transport only. The studio field remains unresolved.',
      studies,
    },
    null,
    2,
  ),
);

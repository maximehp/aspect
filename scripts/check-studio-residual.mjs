// Independent one-transfer physical imbalance on every oriented part of the
// studio, including curved slats and hidden surfaces. Samples only verify.
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { execFileSync } from 'node:child_process';
import { buildRoom } from '../src/room.js';
import { sceneGeometry, dot, cross, unit, sub } from '../src/cpu-geometry.js';
import { at } from '../src/angular-aperture.js';
import { compileSurfaceLight } from '../research/lighting/compile-surface-light.js';
import { surfaceLight } from '../research/lighting/surface-light.js';
import { solveComparison } from '../research/lighting/room-response.js';
import { referenceGeometry } from './reference-geometry.mjs';
import { loadCavityResponse, studioStudies, sceneHash, studioResponsePath } from './studio-response-file.mjs';
import { cavityLight } from '../research/lighting/cavity-response.js';
let seed = 0x38de61b1;
function random() {
  seed ^= seed << 13;
  seed ^= seed >>> 17;
  seed ^= seed << 5;
  return (seed >>> 0) / 4294967296;
}
const add = (p, n, x) => p.map((v, k) => v + x * n[k]),
  flip = (n) => n.map((v) => -v);
function boundary(room) {
  const patches = [];
  function push(owner, area, sample) {
    if (area > 0) patches.push({ owner, area, sample });
  }
  room.rectangles.forEach((s, i) => {
    const c = cross(s.axisU, s.axisV);
    for (const sign of [-1, 1])
      push(i, 4 * Math.hypot(...c), () => ({
        p: at(s, 2 * random() - 1, 2 * random() - 1),
        n: unit(c).map((v) => v * sign),
      }));
  });
  room.roundedBoxes.forEach((s, i) => {
    const owner = room.rectangles.length + i,
      r = s.radius,
      a = s.halfSize.map((v) => v - r);
    const point = (local, n) => ({
      p: s.axes.reduce((p, axis, k) => add(p, axis, local[k] + r * n[k]), s.center),
      n: s.axes.reduce((p, axis, k) => add(p, axis, n[k]), [0, 0, 0]),
    });
    for (let k = 0; k < 3; k++) {
      const u = (k + 1) % 3,
        v = (k + 2) % 3;
      for (const sign of [-1, 1]) {
        push(owner, 4 * a[u] * a[v], () => {
          const x = [0, 0, 0],
            n = [0, 0, 0];
          n[k] = sign;
          x[k] = sign * a[k];
          x[u] = (2 * random() - 1) * a[u];
          x[v] = (2 * random() - 1) * a[v];
          return point(x, n);
        });
        for (const t of [-1, 1])
          push(owner, Math.PI * r * a[k], () => {
            const angle = (random() * Math.PI) / 2,
              x = [0, 0, 0],
              n = [0, 0, 0];
            n[u] = sign * Math.cos(angle);
            n[v] = t * Math.sin(angle);
            x[u] = sign * a[u];
            x[v] = t * a[v];
            x[k] = (2 * random() - 1) * a[k];
            return point(x, n);
          });
      }
    }
    for (let j = 0; j < 8; j++)
      push(owner, (Math.PI * r * r) / 2, () => {
        const signs = a.map((_, k) => (j & (1 << k) ? 1 : -1)),
          z = random(),
          rxy = Math.sqrt(1 - z * z),
          t = (random() * Math.PI) / 2;
        return point(
          a.map((v, k) => v * signs[k]),
          [rxy * Math.cos(t), rxy * Math.sin(t), z].map((v, k) => v * signs[k]),
        );
      });
  });
  const total = patches.reduce((z, s) => z + s.area, 0);
  return {
    total,
    draw() {
      let x = random() * total,
        j = 0;
      while (j + 1 < patches.length && x >= patches[j].area) x -= patches[j++].area;
      return { owner: patches[j].owner, ...patches[j].sample() };
    },
  };
}
function estimate(samples, draw) {
  const mean = [0, 0, 0],
    variance = [0, 0, 0];
  for (let s = 1; s <= samples; s++) {
    const x = draw();
    for (let k = 0; k < 3; k++) {
      const d = x[k] - mean[k];
      mean[k] += d / s;
      variance[k] += d * (x[k] - mean[k]);
    }
  }
  return { samples, mean, se: variance.map((x) => Math.sqrt(x / (samples * (samples - 1)))) };
}
const poses = studioStudies.map(([, edits]) => edits);
if (process.argv.includes('--paper-points')) {
  const references = poses.map((edits, index) => {
    const room = buildRoom(edits),
      angle = edits.angle ?? (24 * Math.PI) / 180;
    const ref = JSON.parse(
      execFileSync(process.execPath, [
        'scripts/probe-light.mjs',
        'print-paper',
        '0',
        '0',
        'back',
        angle.toString() + 'rad',
        String(index === 0 ? 4194304 : 1048576),
        JSON.stringify(edits),
        JSON.stringify({ pointUV: [0.5, 0.5], orders: true }),
      ]),
    );
    assert.equal(ref.sceneHash, sceneHash(room));
    return ref;
  });
  console.log(JSON.stringify(references, null, 2));
  process.exit(0);
}
const refs = JSON.parse(readFileSync('benchmarks/studio-paper-points.json'));
const fixedInputs = JSON.parse(readFileSync('benchmarks/studio-curved-paper.json')).studies;
const files =
  process.argv.length > 2 ? process.argv.slice(2) : studioStudies.map(([name]) => studioResponsePath(name));
if (files.length !== poses.length)
  throw Error('Supply one prepared response per studio pose or use the recorded defaults');
const results = [];
for (const edits of poses) {
  const room = buildRoom(edits),
    pose = sceneGeometry(room),
    ref = referenceGeometry(room),
    measure = boundary(room);
  const shapes = [...room.rectangles, ...room.roundedBoxes];
  const target = files[results.length];
  const resolved = target && target !== '-' ? loadCavityResponse(target, room) : undefined;
  let cavity;
  const field = compileSurfaceLight(
    pose,
    (f, r) => {
      const i = r.ports.findIndex(
        (e) => e.source.face.id === 'north-wall' && e.target.face.id === 'print-paper',
      );
      if (r.cavity) {
        const c = r.cavity,
          [fixed, ...driven] = c.responses,
          paper = r.ports[i].target.face;
        const change = Array.from(r.solved[0], (v, j) => v - c.baseline[0][j]);
        const j = change.indexOf(Math.max(...change)),
          paperContribution = cavityLight(c, c.paperNode, paper.center, 0, 0);
        const noFeedback = cavityLight(
          { ...c, drive: c.drive.map(() => [0, 0, 0]) },
          c.paperNode,
          paper.center,
          0,
          0,
        );
        cavity = {
          kind: 'Finite paper and wall elimination with spatially weighted aperture feedback',
          wallForcingTerms: r.inputs.length,
          exteriorReadouts: c.tests.filter((row) => row.some((x) => x > 0)).length,
          schurInfinityNorm: [0, 1, 2].map((k) =>
            Math.max(...c.vertices.map((_, j) => driven.reduce((s, f) => s + f.momentLow[k][j], 0))),
          ),
          returnedPaperMoments: c.drive,
          returnedPaperMass: [0, 1, 2].map((k) => c.drive.reduce((a, m) => a + m[k], 0)),
          fixedPaperMass: fixed.massLow,
          largestExteriorCoefficientChange: change[j],
          exteriorTarget: r.ports[j].target.face.id,
          paperContribution,
          noFeedback,
          momentResidual: c.drive.map((rgb, j) =>
            rgb.map((v, k) =>
              Math.abs(
                v -
                  fixed.momentLow[k][j] -
                  driven.reduce((a, f, l) => a + f.momentLow[k][j] * c.drive[l][k], 0),
              ),
            ),
          ),
        };
        assert(
          change[j] > 0 &&
            paperContribution[0] >= noFeedback[0] &&
            c.drive.some((v, j) => v[0] > fixed.momentLow[0][j]) &&
            Math.max(...cavity.momentResidual.flat()) < 1e-13,
        );
        return;
      }
      const j = i ^ 1,
        inside = (k) => k === i || k === j;
      const cutIn = solveComparison(r.ports, r.terms, r.sources, 0, (a, b) => !inside(a) || inside(b));
      const cutOut = solveComparison(r.ports, r.terms, r.sources, 0, (a, b) => inside(a) || !inside(b));
      const full = r.solved[0],
        G = r.terms[i].find(([k]) => k === j)[1];
      const gains =
        r.terms[i].find(([k]) => k === j)[1] *
        r.terms[j].find(([k]) => k === i)[1] *
        r.ports[i].source.face.color[0] *
        r.ports[j].source.face.color[0];
      const impact = Array.from(full, (v, k) =>
        inside(k) ? 0 : (v - cutOut[k]) * r.ports[k].target.face.color[0],
      );
      const k = impact.indexOf(Math.max(...impact));
      cavity = {
        physicalFiniteWallDiagonal: G,
        finiteComparisonRoundTripRed: gains,
        redIncomingWithFeedback: full[i],
        redIncomingCutExterior: cutIn[i],
        strongestExteriorCoefficientChange: impact[k],
        exteriorTarget: r.ports[k].target.face.id,
        exteriorSource: r.ports[k].source.face.id,
        reducedPaperRowError: Math.abs(
          full[i] -
            r.sources[i][0] -
            r.terms[i].reduce((s, [k, m]) => s + m * full[k] * r.ports[i].source.face.color[0], 0),
        ),
      };
      assert(
        cavity.redIncomingWithFeedback > cavity.redIncomingCutExterior &&
          impact[k] > 0 &&
          cavity.reducedPaperRowError < 1e-10,
      );
    },
    resolved,
  );
  function supplied(owner, p, n) {
    const s = shapes[owner],
      d = sub(room.lightPosition, p),
      h = dot(n, d);
    const lamp =
      h > 0 && room.lampRGB.some((v) => v > 0) && !ref.trace(p, d, owner, true) ? h / dot(d, d) ** 1.5 : 0;
    return s.color.map(
      (rho, k) =>
        rho * lamp * room.lampRGB[k] +
        (s.emission ?? []).reduce(
          (v, t) => v + t.rgb[k] * t.powers.reduce((a, degree, j) => a * (p[j] - s.center[j]) ** degree, 1),
          0,
        ),
    );
  }
  function residual({ p, n, owner }, prepared, account, removeSupplied = false) {
    const i = pose.authoredToSurface[owner],
      s = shapes[owner];
    const t = unit(cross(Math.abs(n[0]) < 0.8 ? [1, 0, 0] : [0, 1, 0], n)),
      b = cross(n, t);
    const a = random(),
      theta = 2 * Math.PI * random(),
      d = add(
        add(
          n.map((x) => x * Math.sqrt(1 - a)),
          t,
          Math.sqrt(a) * Math.cos(theta),
        ),
        b,
        Math.sqrt(a) * Math.sin(theta),
      );
    const [j, dist, face] = ref.trace(p, d, owner);
    let incident = [0, 0, 0];
    if (j >= 0) {
      const q = add(p, d, dist),
        m = dot(face.normal, d) < 0 ? face.normal : flip(face.normal);
      incident = surfaceLight(field, pose.authoredToSurface[j], q, m).color;
      if (removeSupplied) incident = sub(incident, supplied(j, q, m));
    }
    if (account && j >= 0)
      account(
        pose.authoredToSurface[j],
        incident.map((v, k) => v * s.color[k]),
      );
    const value =
      prepared ??
      surfaceLight(
        field,
        i,
        p,
        n,
        'total',
        account &&
          ((id, v) =>
            account(
              id,
              v.map((x) => -x),
            )),
      ).color;
    const B = supplied(owner, p, n);
    return value.map((v, k) => s.color[k] * incident[k] - v + B[k]);
  }
  const paper = room.rectangles.findIndex((s) => s.id === 'print-paper'),
    p = room.rectangles[paper].center;
  const paperBack = { owner: paper, p, n: [0, 0, -1] },
    source = surfaceLight(field, pose.authoredToSurface[paper], p, paperBack.n);
  const paperRef = refs.find((ref) => ref.sceneHash === sceneHash(room));
  assert(
    paperRef?.paths &&
      paperRef.id === 'print-paper' &&
      paperRef.side === 'back' &&
      paperRef.pointUV.every((v) => v === 0.5),
  );
  const paperResidual = estimate(65536, () => residual(paperBack, source.color));
  const accum = shapes.map(() => ({ hits: 0, sum: [0, 0, 0], squares: [0, 0, 0] }));
  const exchanges = new Map();
  const signed = estimate(131072, () => {
    const sample = measure.draw(),
      transfers = new Map();
    const value = residual(sample, undefined, (id, v) => {
      if (!transfers.has(id)) transfers.set(id, [0, 0, 0]);
      const rgb = transfers.get(id);
      for (let k = 0; k < 3; k++) rgb[k] += v[k] * measure.total;
    }).map((x) => x * measure.total);
    for (const [id, rgb] of transfers) {
      const key = id + ':' + sample.owner;
      if (!exchanges.has(key))
        exchanges.set(key, {
          source: pose.shapes[id].id,
          receiver: shapes[sample.owner].id,
          sum: [0, 0, 0],
          squares: [0, 0, 0],
        });
      const pair = exchanges.get(key);
      for (let k = 0; k < 3; k++) {
        pair.sum[k] += rgb[k];
        pair.squares[k] += rgb[k] * rgb[k];
      }
    }
    const row = accum[sample.owner];
    row.hits++;
    for (let k = 0; k < 3; k++) {
      row.sum[k] += value[k];
      row.squares[k] += value[k] * value[k];
    }
    return value;
  });
  const owners = accum.map(({ sum, squares, hits }, i) => {
    const mean = sum.map((x) => x / signed.samples);
    return {
      id: shapes[i].id,
      hits,
      mean,
      se: mean.map((v, k) =>
        Math.sqrt(Math.max(0, squares[k] / signed.samples - v * v) / (signed.samples - 1)),
      ),
    };
  });
  for (let k = 0; k < 3; k++)
    assert(Math.abs(signed.mean[k] - owners.reduce((a, o) => a + o.mean[k], 0)) < 1e-9);

  assert(signed.mean.every((v, k) => Math.abs(v) <= field.certificate.residualUpper[k] + 5 * signed.se[k]));
  const fixed = fixedInputs.find((s) => s.sceneHash === paperRef.sceneHash);
  assert(
    fixed?.firstReflectedRGB &&
      fixed.p.every((v, k) => v === p[k]) &&
      fixed.normal.every((v, k) => v === paperBack.n[k]),
  );
  const savedSeed = seed;
  const remainder = estimate(262144, () => residual(paperBack, source.color, undefined, true));
  seed = savedSeed;
  const corrected = {
    samples: remainder.samples,
    meanEnclosure: fixed.firstReflectedRGB.map((range, k) =>
      range.map((v, side) => {
        const sum = v + remainder.mean[k],
          pad = Math.abs(sum) * Number.EPSILON + Number.MIN_VALUE;
        return side ? sum + pad : sum - pad;
      }),
    ),
    se: remainder.se,
    scope:
      'The interval propagates the certified supplied term. Sampling error for the remaining candidate return is reported separately.',
  };
  results.push({
    edits,
    area: measure.total,
    certificate: field.certificate,
    signedIntegratedResidual: signed,
    integratedResidualByOwner: owners,
    largestExchangeDefects: [...exchanges.values()]
      .map(({ source, receiver, sum, squares }) => {
        const mean = sum.map((x) => x / signed.samples);
        return {
          source,
          receiver,
          mean,
          se: mean.map((v, k) =>
            Math.sqrt(Math.max(0, squares[k] / signed.samples - v * v) / (signed.samples - 1)),
          ),
        };
      })
      .sort((a, b) => Math.abs(b.mean[0]) - Math.abs(a.mean[0]))
      .slice(0, 12),
    paper: {
      p,
      value: source.color,
      pointResidual: paperResidual,
      residualWithKnownSupply: corrected,
      settledReference: paperRef.reference,
      standardError: paperRef.standardError,
      paths: paperRef.paths,
      referenceSceneHash: paperRef.sceneHash,
      pointUV: paperRef.pointUV,
    },
    cavity,
  });
}
console.log(JSON.stringify(results, null, 2));

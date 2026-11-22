// Existence proof for positive irradiance, never a representation of radiance.
// A clear open product of two finite sheet neighborhoods has a positive kernel
// in both directions. Connectivity transports strict positivity through the
// integral equation. The disjoint sets store no spatial brightness values.
import { entireSheetFrom } from '../research/lighting/positive-domain.js';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { buildRoom } from '../src/room.js';
import { sceneGeometry } from '../src/cpu-geometry.js';
import {
  compileIncidence,
  materialSide,
  mutuallyObstructed,
  bindIncidence,
  obstructed,
} from '../src/optical-incidence.js';
import { dot, point } from '../src/projective-geometry.js';
import { studioStudies, sceneHash } from './studio-response-file.mjs';
import { roundedNumber } from '../src/authored-scalar.js';
import { emissionExpression, emissionAt } from '../src/spatial-emission.js';
const refs = JSON.parse(readFileSync('benchmarks/studio-paper-points.json'));
const studies = studioStudies.map(([name, edits]) => {
  const room = buildRoom(edits),
    pose = sceneGeometry(room),
    g = compileIncidence(pose.shapes);
  const shadows = bindIncidence(g, pose.lightPosition),
    eye = point(pose.lightPosition);
  assert(g.every((body) => materialSide(body, pose.lightPosition) > 0));
  const witnesses = [];
  for (const [i, s] of pose.shapes.entries()) {
    if (!g[i].sheet) continue;
    const emission = emissionExpression(s);
    for (const [u, v] of [
      [0, 0],
      [0.5, 0.5],
      [-0.5, -0.5],
    ]) {
      const p = s.center.map((x, k) => x + u * s.axisU[k] + v * s.axisV[k]),
        q = point(p),
        f = g[i].sheet;
      if (dot(f.support, q) || f.sides.some((l) => dot(l, q) <= 0n)) continue;
      if (g.some((body) => body.owner !== i && materialSide(body, p) <= 0)) continue;
      witnesses.push({
        i,
        p,
        q,
        normal: f.support,
        uv: [u, v],
        emitted: emissionAt(emission, p).map(roundedNumber),
      });
    }
  }
  const nodes = witnesses.length * 2;
  const parent = Array.from({ length: nodes }, (_, i) => i);
  const root = (a) => (parent[a] === a ? a : (parent[a] = root(parent[a])));
  const powered = new Set(),
    degree = Array(nodes).fill(0);
  let edges = 0;
  for (const [a, A] of witnesses.entries()) {
    // All three channels are strictly positive for the actual studio materials.
    assert(pose.shapes[A.i].color.every((x) => x > 0));
    if (A.emitted.every((x) => x > 0)) {
      powered.add(2 * a);
      powered.add(2 * a + 1);
    }
    const h = dot(A.normal, eye);
    if (pose.lampRGB.every((x) => x > 0) && h && !obstructed(shadows, A.p, A.i))
      powered.add(2 * a + Number(h < 0n));
    for (let b = 0; b < a; b++) {
      const B = witnesses[b],
        u = dot(A.normal, B.q),
        v = dot(B.normal, A.q);
      if (!u || !v || A.i === B.i || mutuallyObstructed(g, A.i, A.p, B.i, B.p)) continue;
      const l = 2 * a + Number(u < 0n),
        r = 2 * b + Number(v < 0n);
      parent[root(l)] = root(r);
      edges++;
      degree[l]++;
      degree[r]++;
    }
  }
  const lit = new Set([...powered].map(root)),
    paper = witnesses.findIndex((w) => pose.shapes[w.i].id === 'print-paper' && w.uv.every((x) => !x));
  assert(paper >= 0);
  const back = 2 * paper + 1;
  assert(!powered.has(back) && lit.has(root(back)) && degree[back] > 0);
  const ref = refs.find((r) => r.sceneHash === sceneHash(room));
  assert(ref && ref.reference.every((v, k) => v > 5 * ref.standardError[k]));
  const covered = witnesses.flatMap((w, k) =>
    [2 * k, 2 * k + 1]
      .filter((j) => lit.has(root(j)) && degree[j] > 0)
      .map((j) => ({ surface: pose.shapes[w.i].id, side: j % 2 ? 'back' : 'front', uv: w.uv })),
  );
  const whole = new Map();
  for (const [i, A] of witnesses.entries())
    for (const side of [0, 1]) {
      const node = 2 * i + side;
      if (!degree[node] || !lit.has(root(node))) continue;
      for (const [j, s] of pose.shapes.entries()) {
        if (s.axes || j === A.i) continue;
        const receiving = dot(g[j].sheet.support, A.q) < 0n ? 'back' : 'front';
        const key = s.id + ' ' + receiving;
        if (whole.has(key)) continue;
        if (entireSheetFrom(g, A, side, j))
          whole.set(key, {
            receiver: s.id,
            side: receiving,
            source: pose.shapes[A.i].id,
            sourceSide: side ? 'back' : 'front',
            sourcePosition: A.p,
          });
      }
    }
  assert(whole.has('print-paper back'));
  return {
    name,
    sceneHash: ref.sceneHash,
    nodes,
    clearProducts: edges,
    positiveRecurrentWitnesses: covered.length,
    orientedOwnersWithPositiveReturn: [...new Set(covered.map((v) => v.surface + ' ' + v.side))],
    entireRegularSheetInteriors: [...whole.values()],
    paperBack: {
      p: witnesses[paper].p,
      supplied: false,
      positiveSettled: true,
      positiveFeedback: true,
      reference: ref.reference,
      standardError: ref.standardError,
    },
  };
});
console.log(JSON.stringify(studies, null, 2));

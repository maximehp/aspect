// Select a convex intermediate from geometry, then measure its forcing and
// its full bidirectional response into the retained room equations.
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { buildRoom } from '../src/room.js';
import { sceneGeometry } from '../src/cpu-geometry.js';
import { compileIncidence, bindIncidence, obstructed } from '../src/optical-incidence.js';
import { exactBoxGeometry } from '../src/rounded-box.js';
import { point, plane, dot } from '../src/projective-geometry.js';
import { planeExtrema } from '../src/shape-support.js';
import { sheetCones } from '../research/lighting/native-aperture.js';
import { independentSheets } from '../research/lighting/independent-sheets.js';
import { studioStudies, sceneHash } from './studio-response-file.mjs';
const [file, name = 'studio'] = process.argv.slice(2);
const g0 = JSON.parse(readFileSync(file)).find((x) => x.name === name);
const room = buildRoom(studioStudies.find(([x]) => x === name)[1]),
  pose = sceneGeometry(room),
  g = compileIncidence(pose.shapes);
assert.equal(sceneHash(room), g0.sceneHash);
const ids = new Map(pose.shapes.map((s, i) => [s.id, i])),
  bodies = g.filter((z) => z.solid),
  cases = [];
for (const body of bodies) {
  const s = pose.shapes[body.owner],
    group = independentSheets(g0.traces, s.id),
    ports = [],
    blockedByFacing = [];
  for (const t of group.remaining) {
    const i = ids.get(t.receiver),
      P = point(t.center),
      N = point(t.normal).slice(0, 3);
    if (
      planeExtrema(body.support, plane(N, P))[1] <= 0 ||
      t.rows.find((r) => r.source === s.id).status === 'zero'
    ) {
      blockedByFacing.push([t.receiver, t.side]);
      continue;
    }
    const seen = bindIncidence(g, t.center);
    ports.push({
      p: t.center,
      n: t.normal,
      owner: t.receiver,
      side: t.side,
      i,
      seen,
      cones: sheetCones(seen, body, i),
      blockers:bodies.filter(b=>{
        if(b===body||planeExtrema(b.support,plane(N,P))[1]<=0)return false;
        // A whole convex fan is clear when it lies outside any support slab.
        for(const [axis,row] of b.solid.rows.entries())for(const sign of [-1n,1n]){
          const h=row.map(x=>sign*x);h[3]-=b.solid.core[axis]+b.solid.radius;
          if(dot(h,P)>=0n&&planeExtrema(body.support,h)[0]>0)return false;
        }
        return true;
      }).map(b=>b.owner),
    });
  }
  const pairs = [];
  for (const [a, x] of ports.entries())
    for (const [b, y] of ports.slice(0, a + 1).entries()) {
      const zero = obstructed({ groups: [x.seen.groups[body.owner]] }, y.p, -1);
      // The two independently authored endpoints may coincide. This is a
      // diagonal Green value, and a zero-length chord between them is harmless.
      pairs.push({
        a,
        b,
        status: zero
          ? 'zero by convexity'
          : !x.blockers.length&&!y.blockers.length
            ? 'natural charts'
            : 'mutual native visibility required',
      });
    }
  cases.push({
    source: s.id,
    body: { ...exactBoxGeometry(s), dual: body.support.dual },
    retainedPlanes: group.remaining.length,
    eliminatedPlanes: group.eliminated.length,
    blockedByFacing,
    ports: ports.map(({ seen, i, ...v }) => v),
    pairs,
    remainingNative: bodies.length - 1,
  });
}
console.log(
  JSON.stringify({ study: name, sceneHash: g0.sceneHash, solids:g.map(b=>b.solid??null), cases }, (_, v) =>
    typeof v === 'bigint' ? v.toString() : v?.n !== undefined && v.d !== undefined ? v.n + '/' + v.d : v,
  ),
);

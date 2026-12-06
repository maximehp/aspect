import { buildRoom } from '../src/room.js';
import { sceneGeometry } from '../src/cpu-geometry.js';
import { compileIncidence, zeroExchange } from '../src/optical-incidence.js';
import { chordBlockers } from '../src/optical-reachability.js';
import { cross, dot } from '../src/projective-geometry.js';

function inventory(edits) {
  const pose = sceneGeometry(buildRoom(edits)),
    g = compileIncidence(pose.shapes);
  const records = [],
    start = performance.now();
  for (let i = 0; i < g.length; i++)
    for (let j = 0; j < i; j++) {
      const a = g[i],
        b = g[j],
        ids = [pose.shapes[i].id, pose.shapes[j].id];
      if (zeroExchange(g, i, j)) {
        records.push({ ids, type: 'zero' });
        continue;
      }
      if (!a.sheet || !b.sheet) {
        records.push({ ids, type: 'rounded endpoint' });
        continue;
      }
      const fixedSide = (a, b) =>
        [1n, -1n].some((s) => b.vertices.every((p) => s * dot(a.sheet.support, p) > 0n));
      const strict = fixedSide(a, b) && fixedSide(b, a);
      const parallel = cross(a.sheet.support.slice(0, 3), b.sheet.support.slice(0, 3)).every((x) => !x);
      const blockers = chordBlockers(g, i, j).map((k) => pose.shapes[k].id);
      const type =
        (strict ? 'separated ' : 'contact or horizon ') +
        (parallel ? 'parallel ' : 'skew ') +
        (blockers.length ? 'possible blockers' : 'clear');
      records.push({ ids, type, blockers });
    }
  const counts = {};
  for (const r of records) counts[r.type] = (counts[r.type] ?? 0) + 1;
  return { edits, owners: g.length, ms: performance.now() - start, counts, records };
}
const poses = [{ slats: 1 }, { slats: 1, angle: 0.61 }, { slats: 9 }].map(inventory);
const differences = poses[1].records.filter(
  (r, i) => JSON.stringify(r) !== JSON.stringify(poses[0].records[i]),
);
console.log(
  JSON.stringify(
    {
      poses: poses.map(({ records, ...r }) => r),
      baseline: poses[0].records,
      slatMoveChangedInventory: differences,
    },
    null,
    2,
  ),
);

import { buildRoom } from '../src/room.js';
import { sceneGeometry, cross, unit, sub, dot } from '../src/cpu-geometry.js';
import { compileIncidence } from '../src/optical-incidence.js';
import { referenceGeometry } from './reference-geometry.mjs';
import { studioStudies, sceneHash } from './studio-response-file.mjs';
import { lampAreaDomains } from '../research/lighting/lamp-area.js';
const studies = [];
const geometryOnly = process.argv.includes('--curved-domains');
const surfaceSupply = process.argv.includes('--surface-supply');
let state = 78116731;
function random() {
  state ^= state << 13;
  state ^= state >>> 17;
  state ^= state << 5;
  return ((state >>> 0) + 0.5) / 4294967296;
}
function areaReference(ref, pose, i, j, p, n, axis) {
  const source = pose.shapes[i],
    area = 4 * Math.hypot(...cross(source.axisU, source.axisV)),
    N = 16384;
  let sum = 0,
    sum2 = 0,
    hits = 0;
  for (let k = 0; k < N; k++) {
    const u = 2 * random() - 1,
      v = 2 * random() - 1,
      y = source.center.map((c, k) => c + u * source.axisU[k] + v * source.axisV[k]);
    const a = sub(pose.lightPosition, y),
      b = sub(y, p),
      h = dot(n, b);
    if (h <= 0 || ref.trace(y, a, i, true) || ref.trace(p, b, j, true)) continue;
    const x = (area * Math.abs(a[axis] * b[axis]) * h) / (Math.PI * dot(a, a) ** 1.5 * dot(b, b) ** 2);
    sum += x;
    sum2 += x * x;
    hits++;
  }
  const mean = sum / N;
  return {
    samples: N,
    hits,
    visibleArea: (area * hits) / N,
    sheetArea: area,
    mean,
    se: Math.sqrt(Math.max(0, sum2 / N - mean ** 2) / (N - 1)),
  };
}
for (const [name, edits] of studioStudies) {
  const room = buildRoom(edits),
    pose = sceneGeometry(room),
    g = compileIncidence(pose.shapes);
  const ref = referenceGeometry(room);
  const domains = lampAreaDomains(g, surfaceSupply ? null : pose.lightPosition),
    receivers = [];
  for (const [j, s] of pose.shapes.entries()) {
    if (name !== 'studio' && !['print-paper', 'floor', 'exterior-wall'].includes(s.id)) continue;
    for (const side of [-1, 1]) {
      const n = s.axes ? [0, 0, side] : unit(cross(s.axisU, s.axisV)).map((x) => x * side);
      const p = s.axes ? s.center.map((v, k) => v + (k === 2 ? side * s.halfSize[2] : 0)) : s.center;
      const active = surfaceSupply ? pose.shapes.some((x) => x.emission) : pose.lampRGB.some((x) => x);
      const rows = active ? domains(p, n, j) : g.map(() => ({ status: 'zero' }));
      receivers.push({
        id: s.id,
        p,
        n,
        color: s.color,
        rows: rows.map((r, i) => {
          const source = pose.shapes[i],
            normalAxis = g[i].sheet?.support.slice(0, 3).findIndex((x) => x !== 0n);
          if (surfaceSupply)
            return source.emission
              ? {
                  source: source.id,
                  center: source.center,
                  emission: source.emission,
                  normalAxis,
                  status: r.status,
                  cells: r.cells,
                  curvedCells: r.curvedCells,
                }
              : { source: source.id, status: 'zero' };
          return {
            source: source.id,
            albedo: source.color,
            normalAxis,
            status: r.status,
            ...(geometryOnly && r.pending
              ? {
                  curvedCells: r.curvedCells,
                  cells: r.cells,
                  ...(process.argv.includes('--full-reference')
                    ? { reference: areaReference(ref, pose, i, j, p, n, normalAxis) }
                    : {}),
                }
              : {}),
            ...(!geometryOnly && r.status === 'clear'
              ? { cells: r.cells, reference: areaReference(ref, pose, i, j, p, n, normalAxis) }
              : {}),
            ...(r.pending ? { unresolvedCells: r.pending } : {}),
          };
        }),
      });
    }
  }
  studies.push({
    name,
    sceneHash: sceneHash(room),
    lamp: pose.lightPosition,
    intensity: pose.lampRGB,
    ...(geometryOnly
      ? {
          solids: g.map((x) =>
            x.solid ? { rows: x.solid.rows, core: x.solid.core, radius: x.solid.radius } : null,
          ),
        }
      : {}),
    receivers,
  });
}
console.log(JSON.stringify(studies, (_, v) => (typeof v === 'bigint' ? String(v) : v)));

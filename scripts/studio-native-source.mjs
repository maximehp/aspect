// Physical inputs for the native-source measurement and the coupled comparison.
import { buildRoom } from '../src/room.js';
import { sceneGeometry } from '../src/cpu-geometry.js';
import { bindIncidence, compileIncidence, obstructed } from '../src/optical-incidence.js';
import { exactBoxGeometry } from '../src/rounded-box.js';
import { planeExtrema } from '../src/shape-support.js';
import { sheetCones } from '../research/lighting/native-aperture.js';
import { point, plane } from '../src/projective-geometry.js';
import { compileSurfaceLight } from '../research/lighting/compile-surface-light.js';
import { surfaceLight } from '../research/lighting/surface-light.js';
import { readFileSync } from 'node:fs';
import assert from 'node:assert/strict';
import { studioStudies, sceneHash, loadCavityResponse, studioResponsePath } from './studio-response-file.mjs';

const fixtures = JSON.parse(readFileSync(process.argv[2]));
const studies = studioStudies.map(([study, edits], index) => {
  const room = buildRoom(edits),
    pose = sceneGeometry(room),
    geometry = compileIncidence(pose.shapes);
  assert.equal(fixtures[index].sceneHash, sceneHash(room));
  const field = compileSurfaceLight(pose, null, loadCavityResponse(studioResponsePath(study), room));
  const direct = bindIncidence(geometry, pose.lightPosition);
  const sources = geometry.flatMap((g, i) =>
    g.solid
      ? [
          {
            i,
            id: pose.shapes[i].id,
            albedo: pose.shapes[i].color,
            ...exactBoxGeometry(pose.shapes[i]),
            dual: g.support.dual,
          },
        ]
      : [],
  );
  const receivers = fixtures[index].receivers.map(({ id, p, n, color, rows: owners }) => {
    const i = pose.shapes.findIndex((s) => s.id === id),
      seen = bindIncidence(geometry, p);
    const horizon = plane(point(n).slice(0, 3), point(p));
    const rows = sources.map(({ i: owner, id: source }) => {
      const g = geometry[owner];
      if (owner === i || !room.lampRGB.some(Boolean) || planeExtrema(g.support, horizon)[1] <= 0)
        return { source, status: 'zero' };
      // A strictly front-facing point of a convex reflector separates both
      // endpoints from the body. An intercepted lamp-receiver segment precludes it.
      if (obstructed({ groups: [direct.groups[owner]] }, p, -1))
        return { source, status: 'zero by common support' };
      if (sources.length > 1) return { source, status: 'mutual native blockers unresolved' };
      return {
        source,
        status: 'natural charts',
        cones: [...sheetCones(direct, g, -1), ...sheetCones(seen, g, i)],
      };
    });
    const contributingPlanes = owners
      .filter((x) => x.status === 'clear' || x.status === 'missing curved aperture')
      .map((x) => x.source);
    return {
      id,
      p,
      n,
      color,
      contributingPlanes,
      comparison: surfaceLight(field, i, p, n, 'indirect').color,
      rows,
    };
  });
  return {
    name: study,
    sceneHash: sceneHash(room),
    lamp: room.lightPosition,
    intensity: room.lampRGB,
    sources,
    receivers,
  };
});
console.log(
  JSON.stringify(studies, (_k, v) =>
    v?.n !== undefined && v?.d !== undefined ? v.n + '/' + v.d : typeof v === 'bigint' ? String(v) : v,
  ),
);

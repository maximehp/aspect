// Verify whole wall neighborhoods of the two projected left paper corners.
import assert from 'node:assert/strict';
import { buildRoom } from '../../src/room.js';
import { sceneGeometry } from '../../src/cpu-geometry.js';
import { bindIncidence, compileIncidence } from '../../src/optical-incidence.js';
import { dot, point } from '../../src/projective-geometry.js';
import { nativeCut } from './lamp-area.js';

const scene = sceneGeometry(buildRoom({ slats: 1, angle: 24 * Math.PI / 180 }));
const geometry = compileIncidence(scene.shapes);
const wall = scene.shapes.findIndex(shape => shape.id === 'north-wall');
const paper = scene.shapes.findIndex(shape => shape.id === 'print-paper');
const eye = point(scene.lightPosition);
const wallPlane = geometry[wall].sheet.support;
const domain = bindIncidence(geometry, scene.lightPosition);
const projected = geometry[paper].vertices.map(vertex => {
  const a = dot(wallPlane, eye), b = dot(wallPlane, vertex);
  const hit = vertex.map((v, i) => a * v - b * eye[i]);
  return hit[3] > 0n ? hit : hit.map(v => -v);
});
const below = (p, r, axis) => p[axis] * r[3] < r[axis] * p[3];

for (const [bottom, top, expected] of [[.935, .942, []], [2.909, 2.916, ['window-above']]]) {
  const polygon = [[-.578, bottom], [-.571, bottom], [-.571, top], [-.578, top]]
    .map(([x, y]) => point([x, y, scene.shapes[wall].center[2]]));
  const corners = projected.filter(p => [0, 1].every(axis =>
    below(polygon[0], p, axis) && below(p, polygon[2], axis)));
  assert.equal(corners.length, 1);
  assert.ok(projected.every(p => !below(p, corners[0], 0)));
  assert.ok(projected.every(p => expected.length
    ? !below(corners[0], p, 1) : !below(p, corners[0], 1)));
  const blockers = [];
  for (const group of domain.groups) {
    if (group.owner === paper || group.owner === wall) continue;
    const id = scene.shapes[group.owner].id;
    if (group.solid) {
      assert.equal(nativeCut(group, eye, polygon, wallPlane), 'clear', id);
      continue;
    }
    assert.ok(!group.bound.onPlane, id);
    const forms = [group.bound.behind, ...group.bound.sides];
    if (forms.some(form => polygon.every(p => dot(form, p) < 0n))) continue;
    assert.ok(forms.every(form => polygon.every(p => dot(form, p) > 0n)), id);
    blockers.push(id);
  }
  assert.deepEqual(blockers, expected);
  console.log('Wall height interval', [bottom, top], 'blockers other than paper', blockers);
}

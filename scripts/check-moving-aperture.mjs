// Compare a free-receiver endpoint expression with independently clipped
// rational polygons and native blockers. No camera or image resolution enters.
import assert from 'node:assert/strict';
import { buildRoom } from '../src/room.js';
import { sceneGeometry, cross, unit } from '../src/cpu-geometry.js';
import { compileIncidence, bindIncidence } from '../src/optical-incidence.js';
import { point } from '../src/projective-geometry.js';
import { sheetChart } from '../src/sheet-geometry.js';
import { exact as q, addQ, subQ, mulQ, divQ, crossQ, absQ } from '../src/authored-scalar.js';
import { lampAreaDomains, nativeCut } from '../research/lighting/lamp-area.js';
import { prepareMovingAperture } from '../research/lighting/moving-aperture.js';
import { studioStudies, sceneHash } from './studio-response-file.mjs';
const areaWorld = (s, poly) => {
  const chart = sheetChart(s),
    jac = crossQ(chart.axisU, chart.axisV),
    k = jac.findIndex((v) => v.n),
    i = (k + 1) % 3,
    j = (k + 2) % 3;
  let area = q(0);
  for (const [n, p] of poly.entries()) {
    const r = poly[(n + 1) % poly.length];
    area = addQ(area, q({ n: p[i] * r[j] - p[j] * r[i], d: p[3] * r[3] }));
  }
  return absQ(divQ(area, mulQ(q(2), jac[k])));
};
const nativeData = process.argv.includes('--native-data'),
  chosen = process.argv[process.argv.indexOf('--native-data') + 1];
const cases = [];
for (const [study, edits] of studioStudies) {
  if (nativeData && chosen && study !== chosen) continue;
  const room = buildRoom(edits),
    pose = sceneGeometry(room),
    g = compileIncidence(pose.shapes);
  const full = lampAreaDomains(g, null),
    curvedRows = [];
  const planar = pose.shapes.filter((s) => !s.axes),
    ref = lampAreaDomains(compileIncidence(planar), null);
  let pairs = 0,
    predicates = 0,
    tests = 0,
    nonempty = 0,
    partial = 0,
    corners = 0,
    maxVertices = 0,
    terms = 0,
    cutTriangles = 0,
    sharedChecks = 0;
  let compileMs = 0,
    evalMs = 0,
    bytes = 0,
    activePairs = 0;
  for (const [i, s] of pose.shapes.entries()) {
    let now = performance.now();
    const laws = planar.map((_, j) => prepareMovingAperture(pose.shapes, g, i, j));
    compileMs += performance.now() - now;
    pairs += laws.length;
    bytes += laws.reduce((n, z) => n + z.programBytes, 0);
    predicates += laws.reduce((n, z) => n + z.pairInstructions, 0);
    const queries = [-1, 1].map((side) => {
      const n = s.axes ? [0, 0, side] : unit(cross(s.axisU, s.axisV)).map((v) => side * v);
      return [s.axes ? s.center.map((v, k) => v + n[k] * s.halfSize[2]) : s.center, n];
    });
    for (const [p, n] of queries) {
      const nativeRows = nativeData ? full(p, n, i) : null;
      const rows = ref(p, n, s.axes ? -1 : i),
        seen = bindIncidence(g, p),
        eye = point(p);
      for (const [j, law] of laws.entries()) {
        now = performance.now();
        const d = law.evaluate(p, n);
        evalMs += performance.now() - now;
        tests++;
        activePairs += d.activePairs ?? 0;
        const physical = (rows[j].cells ?? []).reduce((v, cell) => addQ(v, areaWorld(planar[j], cell)), q(0));
        assert.equal(subQ(d.planarArea, physical).n, 0n, `${study} ${s.id} to ${planar[j].id}`);
        let total = q(0);
        for (const tri of d.triangles) {
          total = addQ(total, mulQ(q(tri.weight), areaWorld(planar[j], tri.poly)));
          if (
            g.some(
              (b) =>
                b.solid &&
                b.owner !== i &&
                nativeCut(seen.groups[b.owner], eye, tri.poly, g[j].sheet.support) === 'unresolved',
            )
          )
            cutTriangles++;
        }
        assert.equal(subQ(total, physical).n, 0n);
        if (nativeData) {
          const cells = law.visibleCells(p, n),
            ref = nativeRows[j];
          if (ref.curvedCells?.length || cells.some((z) => z.cuts.length)) {
            const axis = g[j].sheet.support.slice(0, 3).findIndex((v) => v);
            curvedRows.push({
              source: planar[j].id,
              receiver: s.id,
              p,
              n,
              axis,
              cells,
              reference: [
                ...(ref.cells ?? []).map((poly) => ({ poly, cuts: [] })),
                ...(ref.curvedCells ?? []),
              ],
            });
          }
        }
        if (physical.n) nonempty++;
        if (physical.n && physical.n < 4n * physical.d) partial++;
        if (d.vertices.some((v) => v.weight > 1 || v.weight < -1)) sharedChecks++;
        corners += d.vertices.length;
        maxVertices = Math.max(maxVertices, d.vertices.length);
        terms += d.triangles.length;
      }
    }
  }
  cases.push(
    nativeData
      ? { study, solids: g.map((z) => z.solid ?? null), curvedRows }
      : {
          study,
          programBytes: bytes,
          activePairs,
          sceneHash: sceneHash(room),
          pairs,
          pairInstructions: predicates,
          tests,
          nonempty,
          partial,
          signedEndpoints: corners,
          maxEndpoints: maxVertices,
          signedTriangles: terms,
          requiresNativeCurves: cutTriangles,
          coincidentSignChanges: sharedChecks,
          compileMs,
          evalMs,
        },
  );
}
console.log(JSON.stringify(cases, (_, v) => (typeof v === 'bigint' ? v.toString() : v), nativeData ? 0 : 2));

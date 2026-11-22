// The row parameter and receiver positions below select verification queries.
// All finite source and visibility intervals are obtained from scene geometry.
import { buildRoom } from '../src/room.js';
import { sceneGeometry, sub, cross, unit, dot as dot3 } from '../src/cpu-geometry.js';
import { compileIncidence, bindIncidence } from '../src/optical-incidence.js';
import { sheetChart } from '../src/sheet-geometry.js';
import { dot, plane, point } from '../src/projective-geometry.js';
import { exact, addQ, mulQ, roundedNumber } from '../src/authored-scalar.js';
import { studioStudies } from './studio-response-file.mjs';
import { referenceGeometry } from './reference-geometry.mjs';
import { firstBlocker } from './reference-segment.mjs';
import { visibleLine } from '../research/lighting/visible-line.js';
const rows = [];
for (const [name, edits] of studioStudies) {
  const scene = buildRoom(edits),
    pose = sceneGeometry(scene),
    ref = referenceGeometry(scene);
  const geometry = compileIncidence(pose.shapes),
    lamp = pose.lightPosition,
    fromLamp = bindIncidence(geometry, lamp);
  const targets = [
    { id: 'floor', p: [-1.8809564113417876, 0, -2.914904366654522], n: [0, 1, 0] },
    { id: 'print-paper', n: [0, 0, -1] },
    { id: 'exterior-wall', n: [1, 0, 0] },
  ];
  for (const target of [...targets]) targets.push({ ...target, v: '-2/3' });
  if (name === 'studio') {
    for (const s of pose.shapes) {
      if (s.axes) {
        if (s.axes[2].some((x, k) => x !== Number(k === 2)))
          throw Error('Expected a studio slat aligned with z');
        for (const side of [-1, 1])
          targets.push({
            id: s.id,
            n: [0, 0, side],
            p: s.center.map((x, k) => (k === 2 ? x + side * s.halfSize[2] : x)),
          });
      } else {
        const outward = unit(cross(s.axisU, s.axisV));
        for (const side of [-1, 1]) targets.push({ id: s.id, n: outward.map((x) => Math.sign(x) * side) });
      }
    }
  }
  const results = [];
  for (const target of targets) {
    const j = pose.shapes.findIndex((s) => s.id === target.id),
      p = target.p ?? pose.shapes[j].center,
      n = target.n;
    const dest = bindIncidence(geometry, p);
    dest.groups = dest.groups.filter((g) => g.owner !== j);
    const horizon = plane(point(n).slice(0, 3), point(p)),
      lines = [];
    for (const [i, s] of pose.shapes.entries()) {
      if (i === j || !geometry[i].sheet) continue;
      const chart = sheetChart(s),
        support = geometry[i].sheet.support;
      const lampSide = dot(support, point(lamp)),
        recvSide = dot(support, point(p));
      if (lampSide * recvSide <= 0n || !pose.lampRGB.some(Boolean)) {
        lines.push({ source: s.id, zero: true });
        continue;
      }
      const v = exact(target.v ?? '1/7'),
        row = visibleLine(chart, v, i, j, fromLamp, dest, horizon);
      let oracleChecks = 0,
        mismatches = 0;
      const differences = [];
      for (const { u, lit } of row.segments) {
        const endpoint = row.center.map((x, k) => addQ(x, mulQ(u, row.along[k]))),
          q = endpoint.map(roundedNumber);
        const a = sub(lamp, q),
          d = sub(q, p);
        const check = dot3(n, d) > 0 && !ref.trace(q, a, i, true) && !ref.trace(p, d, j, true);
        const facing = dot(horizon, point(endpoint)) > 0n;
        const lampHit = facing ? firstBlocker(geometry, lamp, endpoint, -1, i) : -1;
        const destHit = facing && lampHit < 0 ? firstBlocker(geometry, p, endpoint, j, i) : -1;
        if ((facing && lampHit < 0 && destHit < 0) !== lit)
          throw Error(JSON.stringify({ name, source: s.id, p, q, lit, lampHit, destHit }));
        oracleChecks++;
        if (check !== lit) {
          mismatches++;
          const hit = (o, d, owner) => {
            if (!ref.trace(o, d, owner, true)) return null;
            const [id, t] = ref.trace(o, d, owner);
            return { owner: pose.shapes[id]?.id, t };
          };
          differences.push({
            u: roundedNumber(u),
            lit,
            exactLampHit: pose.shapes[lampHit]?.id,
            exactReceiverHit: pose.shapes[destHit]?.id,
            roundedPointLampHit: pose.shapes[firstBlocker(geometry, lamp, q, -1, i)]?.id,
            floatLampHit: hit(q, a, i),
            floatReceiverHit: hit(p, d, j),
          });
        }
      }
      lines.push({
        source: s.id,
        center: row.center,
        U: row.along,
        planeAxis: s.axisU.findIndex((x, k) => !x && !s.axisV[k]),
        color: s.color,
        intervals: row.out,
        oracleChecks,
        mismatches,
        differences,
      });
    }
    results.push({ receiver: target.id, v: target.v ?? '1/7', p, n, color: pose.shapes[j].color, lines });
  }
  rows.push({ name, lamp, lampRGB: pose.lampRGB, results });
}
console.log(JSON.stringify(rows, (_, v) => (typeof v === 'bigint' ? String(v) : v)));

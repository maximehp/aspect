// All room owners plus independent finite-emitter visibility and jump witnesses.
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { exact as q, addQ, subQ, mulQ, divQ, absQ, roundedNumber as num } from '../src/authored-scalar.js';
import { sceneGeometry } from '../src/cpu-geometry.js';
import { compileIncidence, bindIncidence, obstructed } from '../src/optical-incidence.js';
import { supportForm } from '../src/shape-support.js';
import { sheetChart } from '../src/sheet-geometry.js';
import { buildRoom } from '../src/room.js';
import { variationCertificate } from '../research/lighting/visibility-variation.js';
import { studioStudies, sceneHash } from './studio-response-file.mjs';
const jumps = JSON.parse(readFileSync(new URL('../benchmarks/studio-jumps.json', import.meta.url)));
function outward(v) {
  if (v == null) return null;
  const f = num(v);
  if (subQ(q(f), v).n >= 0n) return f;
  const bits = new DataView(new ArrayBuffer(8));
  bits.setFloat64(0, f);
  bits.setBigUint64(0, bits.getBigUint64(0) + 1n);
  return bits.getFloat64(0);
}
const studies = studioStudies.map(([name, edits], j) => {
  const room = buildRoom(edits),
    pose = sceneGeometry(room),
    cert = variationCertificate(pose);
  const domain = bindIncidence(compileIncidence(pose.shapes), pose.lightPosition);
  const check = (s, i, center, axis, width) => {
    const a = center.map((v, k) => subQ(q(v), mulQ(axis[k], width))),
      b = center.map((v, k) => addQ(q(v), mulQ(axis[k], width)));
    const bound = cert.reflected(i, a, b);
    const blocked = [obstructed(domain, a, i), obstructed(domain, b, i)];
    const delta = a.map((v, k) => absQ(subQ(v, b[k]))).reduce(addQ, q(0));
    const gap = a.reduce((h, v, k) => {
      const x = subQ(v, q(pose.lightPosition[k])),
        y = subQ(b[k], q(pose.lightPosition[k]));
      if (x.n * y.n <= 0n) return h;
      const d = subQ(absQ(x), absQ(y)).n < 0n ? absQ(x) : absQ(y);
      return subQ(h, d).n < 0n ? d : h;
    }, q(0));
    const emission = (point, k) =>
      (s.emission ?? []).reduce(
        (v, t) =>
          addQ(
            v,
            t.powers.reduce((z, e, j) => {
              for (let n = 0; n < e; n++) z = mulQ(z, subQ(point[j], q(s.center[j])));
              return z;
            }, q(t.rgb[k])),
          ),
        q(0),
      );
    const total =
      bound?.map((v, k) => {
        if (!v) return null;
        const I = mulQ(q(pose.lampRGB[k]), q(s.color[k]));
        if (I.n && !gap.n && (!blocked[0] || !blocked[1])) return null;
        const direct =
          !I.n || (blocked[0] && blocked[1])
            ? q(0)
            : divQ(mulQ(I, blocked[0] === blocked[1] ? divQ(mulQ(q(4), delta), gap) : q(1)), mulQ(gap, gap));
        return outward(addQ(v, addQ(direct, absQ(subQ(emission(a, k), emission(b, k))))));
      }) ?? null;
    return {
      redBound: outward(bound?.[0]),
      totalRGBUpper: total,
      displacementUpper: outward(delta),
      lampBlocked: blocked,
    };
  };
  const owners = pose.shapes.map((s, i) => {
    let center, axis;
    if (s.axes) {
      // The z cap is flat inside its physical planar chart; its normal is fixed.
      const f = supportForm(s);
      center = f.center.map((x, k) => addQ(x, mulQ(addQ(f.core[2], f.radius), f.dual[2][k])));
      axis = f.dual[0];
    } else {
      const f = sheetChart(s);
      center = f.center;
      axis = f.axisU;
    }
    return { owner: s.id, ...check(s, i, center, axis, q('1/1099511627776')) };
  });
  const geometry = jumps.find(
    (s) =>
      Object.entries(s.edits).every(([k, v]) => edits[k] === v) &&
      Object.keys(s.edits).length === Object.keys(edits).length,
  );
  const witnesses = (geometry?.witnesses ?? []).map((w) => {
    const i = pose.shapes.findIndex((s) => s.id === w.surface),
      s = pose.shapes[i];
    // Rebuild the exact historical witness from its stored dual chart.
    const axes = [s.axisU, s.axisV];
    const center = s.center.map((x, k) =>
      axes.reduce((v, row, m) => {
        if (!row[k]) return v;
        // check-studio-jumps.mjs formed its dual chart in IEEE arithmetic.
        const norm = row.reduce((h, z) => h + z * z, 0);
        return addQ(v, divQ(q(w.chart[m]), q(row[k] / norm)));
      }, q(x)),
    );
    const axis = axes[0].map(q);
    assert(center.every((x, k) => Math.abs(num(x) - w.point[k]) < 2e-14));
    const result = check(s, i, center, axis, q('1/1099511627776'));
    return { surface: s.id, point: center.map(num), priorJumpLower: w.redJumpLower, ...result };
  });
  return { name, sceneHash: sceneHash(room), sup: cert.sup.map(outward), owners, witnesses };
});
const floor = studies[0].witnesses.find((w) => w.surface === 'floor');
assert(floor.redBound > 0 && floor.redBound < floor.priorJumpLower / 1000);
assert.equal(floor.lampBlocked[0], floor.lampBlocked[1]);
console.log(
  JSON.stringify(
    {
      meaning:
        'upper bounds for the change of the full globally reflected term across the segment; null means the chosen separation or source bound is unproved',
      studies,
    },
    null,
    2,
  ),
);

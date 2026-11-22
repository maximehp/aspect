// A room-wide Schur reduction. The positive-polygon reference clips the two
// beams independently. The candidate uses a shared signed endpoint expression.
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { buildRoom } from '../src/room.js';
import { sceneGeometry } from '../src/cpu-geometry.js';
import { compileIncidence, bindIncidence } from '../src/optical-incidence.js';
import { dot, point, plane } from '../src/projective-geometry.js';
import { exact as q, addQ, absQ, mulQ, subQ } from '../src/authored-scalar.js';
import { cut, removeShadow } from '../research/lighting/lamp-solid-angle.js';
import { nativeCut } from '../research/lighting/lamp-area.js';
import { prepareApertureLeg, combineApertureLegs } from '../research/lighting/moving-aperture.js';
import { independentSheets } from '../research/lighting/independent-sheets.js';
import { studioStudies, sceneHash } from './studio-response-file.mjs';
const [graphFile, name = 'studio', mode = 'inventory'] = process.argv.slice(2);
const graph = JSON.parse(readFileSync(graphFile)).find((s) => s.name === name);
const room = buildRoom(studioStudies.find(([n]) => n === name)[1]),
  pose = sceneGeometry(room),
  g = compileIncidence(pose.shapes);
assert.equal(graph.sceneHash, sceneHash(room));
const sel = independentSheets(graph.traces),
  ids = new Map(pose.shapes.map((s, i) => [s.id, i]));
const angles = sel.remaining.map((t) => ({ i: ids.get(t.receiver), n: t.normal, p: t.center, side: t.side }));
for (const [i, s] of pose.shapes.entries())
  if (s.axes)
    for (const side of [-1, 1]) {
      const n = s.axes[2].map((v) => v * side),
        p = s.center.map((v, k) => v + n[k] * s.halfSize[2]);
      angles.push({ i, p, n, side });
    }
const geometry = angles.map((v) => ({
  ...v,
  P: point(v.p),
  inc: bindIncidence(g, v.p),
  H: plane(point(v.n).slice(0, 3), point(v.p)),
}));
const lamp = {
  i: -1,
  p: pose.lightPosition,
  n: null,
  P: point(pose.lightPosition),
  inc: bindIncidence(g, pose.lightPosition),
  H: null,
};
const empty = () => q(0);
function area(poly, axis) {
  let r = q(0);
  const k = (axis + 1) % 3,
    l = (k + 1) % 3;
  for (const [i, p] of poly.entries()) {
    const z = poly[(i + 1) % poly.length];
    r = addQ(r, q({ n: p[k] * z[l] - p[l] * z[k], d: p[3] * z[3] }));
  }
  return absQ(r);
}
function positiveCells(j, eyes, axis, withCurves) {
  const g0 = g[j];
  let sets = [g0.vertices];
  for (const eye of eyes) {
    if (eye.H)
      sets = sets
        .map((poly) => {
          const h = poly.map((p) => dot(eye.H, p));
          return h.some((x) => x > 0n) ? cut(poly, h)[0] : [];
        })
        .filter((z) => area(z, axis).n);
    for (const b of eye.inc.groups)
      if (b.owner !== j && b.owner !== eye.i && b.sheet && !b.bound.onPlane) {
        sets = sets
          .flatMap((poly) => removeShadow(poly, [b.bound.behind, ...b.bound.sides]))
          .filter((z) => area(z, axis).n);
      }
  }
  const cells = [];
  for (const poly of sets) {
    const cuts = [];
    let visible = true;
    if (withCurves)
      for (const eye of eyes)
        for (const b of eye.inc.groups)
          if (b.solid && b.owner !== eye.i) {
            const state = nativeCut(b, eye.P, poly, g0.sheet.support);
            if (state === 'blocked') visible = false;
            if (state === 'unresolved') cuts.push({ owner: b.owner, eye: eye.P });
          }
    if (visible) cells.push({ poly, cuts });
  }
  return cells;
}
const counts = {
  sheets: sel.eliminated.length,
  retainedPlanar: sel.remaining.length,
  possibleSheetExchangePairs: sel.pairs,
  endpointPairs: 0,
  zeroFacing: 0,
  zeroAperture: 0,
  nonempty: 0,
  partial: 0,
  nativeRows: 0,
  sourceSupplyPairs: 0,
  storedLegs: 0,
  coefficientBytes: 0,
  evaluatedPairs: 0,
};
const bySheet = [],
  curvedRows = [],
  kernelRows = [];
const start = performance.now();
for (const t of sel.eliminated) {
  const j = ids.get(t.receiver),
    sup = g[j].sheet.support,
    axis = sup.slice(0, 3).findIndex((x) => x);
  const full = area(g[j].vertices, axis);
  const ports = geometry.filter(
    (eye) =>
      eye.i !== j &&
      dot(sup, eye.P) * BigInt(t.side) > 0n &&
      eye.H &&
      g[j].vertices.some((p) => dot(eye.H, p) > 0n),
  );
  const legs = new Map();
  for (const e of [...ports, lamp])
    if (!legs.has(e.i)) legs.set(e.i, prepareApertureLeg(pose.shapes, g, e.i, j));
  counts.storedLegs += legs.size;
  counts.coefficientBytes += [...legs.values()].reduce((n, l) => n + l.programBytes, 0);
  const pairs = (ports.length * (ports.length + 1)) / 2,
    all = (geometry.length * (geometry.length + 1)) / 2;
  counts.endpointPairs += all;
  counts.zeroFacing += all - pairs;
  const row = {
    owner: t.receiver,
    side: t.side,
    ports: ports.length,
    pairs,
    nonempty: 0,
    partial: 0,
    supplyNonempty: 0,
  };
  bySheet.push(row);
  for (const [ia, a] of ports.entries())
    for (const b of [...ports.slice(0, ia + 1), ...(dot(sup, lamp.P) * BigInt(t.side) > 0n ? [lamp] : [])]) {
      if (b === lamp) counts.sourceSupplyPairs++;
      const joint = combineApertureLegs([legs.get(a.i), legs.get(b.i)]),
        eyes = [a, b],
        positions = eyes.map((e) => e.p),
        normals = eyes.map((e) => e.n);
      const law = joint.evaluate(positions, normals);
      counts.evaluatedPairs += law.activePairs;
      const signed = law.triangles.reduce((s, v) => addQ(s, mulQ(q(v.weight), area(v.poly, axis))), empty());
      const pos = positiveCells(j, eyes, axis, false),
        ref = pos.reduce((s, c) => addQ(s, area(c.poly, axis)), empty());
      assert.equal(subQ(signed, ref).n, 0n, `${name} ${j} ${a.i} ${b.i}`);
      assert.equal(subQ(mulQ(full, law.planarArea), mulQ(q(4), ref)).n, 0n);
      if (!ref.n) {
        counts.zeroAperture++;
        continue;
      }
      if (b === lamp) row.supplyNonempty++;
      else row.nonempty++;
      counts.nonempty++;
      const partial = subQ(ref, full).n !== 0n;
      if (partial) {
        counts.partial++;
        row.partial++;
      }
      if (mode === 'inventory') continue;
      const cells = joint.visibleCells(positions, normals),
        reference = positiveCells(j, eyes, axis, true);
      const native = cells.some((c) => c.cuts.length) || reference.some((c) => c.cuts.length);
      if (native) counts.nativeRows++;
      const rec = {
        source: t.receiver,
        receiver: pose.shapes[a.i].id,
        other: b === lamp ? 'point lamp' : pose.shapes[b.i].id,
        p: a.p,
        n: a.n,
        q: b.p,
        m: b.n,
        axis,
        center: t.center,
        sheetNormal: t.normal,
        cells,
        reference,
      };
      if (native && mode === 'native') curvedRows.push(rec);
      if (
        mode === 'kernels' &&
        b !== lamp &&
        partial &&
        a.i !== b.i &&
        !kernelRows.some((v) => v.source === t.receiver && v.side === t.side && v.native === native)
      )
        kernelRows.push({ ...rec, side: t.side, native });
    }
}
const out =
  mode === 'native'
    ? [{ study: name, solids: g.map((z) => z.solid ?? null), curvedRows }]
    : {
        name,
        sceneHash: graph.sceneHash,
        counts,
        bySheet,
        solids: mode === 'kernels' ? g.map((z) => z.solid ?? null) : undefined,
        remaining: sel.remaining.map((t) => [t.receiver, t.side]),
        kernelRows,
        milliseconds: performance.now() - start,
      };
console.log(
  JSON.stringify(out, (_, v) => (typeof v === 'bigint' ? v.toString() : v), mode === 'inventory' ? 2 : 0),
);

// The sign of the returned light and its magnitude are separate observables.
import assert from 'node:assert/strict';
import { serialize } from 'node:v8';
import { buildRoom } from '../src/room.js';
import { sceneGeometry } from '../src/cpu-geometry.js';
import { prepareSettledField, settledRadiance, settledTransferDensity } from '../src/settled-field.js';
import { regularExchangeSupport, regularSupportAt } from '../src/optical-reachability.js';
import { studioStudies, sceneHash } from './studio-response-file.mjs';
const black = [0, 0, 0],
  white = [1, 1, 1],
  grey = [0.5, 0.5, 0.5],
  axes = [
    [1, 0, 0],
    [0, 1, 0],
    [0, 0, 1],
  ];
const emit = (rgb, powers = black) => [{ powers, rgb }];
const sheet = (z, u = 1, v = 1, x = 0, y = 0, color = grey) => ({
  center: [x, y, z],
  axisU: [u, 0, 0],
  axisV: [0, v, 0],
  color,
});
const scene = (shapes, lampRGB = black, lightPosition = [0, 0, -2]) => ({ shapes, lampRGB, lightPosition });
function summary(f) {
  const p = f.support.pieces;
  return {
    patches: p.length,
    positiveRGB: p.filter((x) => x.positiveReturn === 7).length,
    darkRGB: p.filter((x) => x.dark === 7).length,
    positiveClasses: [0, 1, 2].map(
      (k) => new Set(p.filter((x) => x.positiveReturn & (1 << k)).map((x) => x.connected[k])).size,
    ),
    chordTests: f.support.tests,
    openProducts: f.support.witnesses,
    supportBytes: serialize(f.support).length,
    unresolvedSides: f.unresolvedSides,
    published: f.published,
  };
}
const studies = studioStudies.map(([name, edits]) => {
  const room = buildRoom(edits),
    pose = sceneGeometry(room),
    t = performance.now(),
    f = prepareSettledField(pose),
    ms = performance.now() - t;
  assert(!f.published);
  const s = summary(f),
    a = f.support.pieces;
  if (['studio', 'rotated', 'ceiling'].includes(name)) {
    assert.equal(s.positiveRGB + s.darkRGB, s.patches);
    assert.deepEqual(s.positiveClasses, [1, 1, 1]);
    for (const id of ['print-paper', 'window-slat-0']) {
      const owner = pose.shapes.findIndex((o) => o.id === id);
      assert(a.filter((x) => x.owner === owner).every((x) => x.positiveReturn === 7));
    }
  }
  return { name, sceneHash: sceneHash(room), compileMs: ms, ...s };
});
const stack = scene([sheet(0), sheet(1)], white);
const shadow = prepareSettledField(stack);
assert(shadow.published);
const front = settledRadiance(shadow, 0, [0, 0, 0], [0, 0, -1]),
  inside = settledRadiance(shadow, 1, [0, 0, 1], [0, 0, -1]);
assert.deepEqual(front, [0.125, 0.125, 0.125]);
assert.deepEqual(inside, black);
function cube() {
  return axes.flatMap((n, k) =>
    [-1, 1].map((sign) => ({
      center: n.map((x) => x * sign),
      axisU: axes[(k + 1) % 3],
      axisV: axes[(k + 2) % 3],
      color: white,
    })),
  );
}
const walls = cube(),
  radiance = [0.125, 0.5, 0.75];
walls[0] = { ...walls[0], color: black, emission: emit(radiance) };
const chamber = prepareSettledField(scene(walls));
assert(chamber.published);
const source = { owner: 1, p: [1, 0, 0], n: [-1, 0, 0], side: 1 },
  receiver = { owner: 2, p: [0, -1, 0], n: [0, 1, 0], side: 0 };
for (const [i, w] of walls.entries())
  assert.deepEqual(
    settledRadiance(
      chamber,
      i,
      w.center,
      w.center.map((x) => -x),
    ),
    radiance,
  );
const density = settledTransferDensity(chamber, receiver, source);
assert(density.every((x, k) => Math.abs(x - radiance[k] / (4 * Math.PI)) < 1e-15));
assert(!prepareSettledField(scene(cube())).published);
const altered = walls.map((w, i) => (i === 1 ? { ...w, color: black, emission: emit(white) } : w));
assert(!prepareSettledField(scene(altered)).published);
const breached = walls.map((w, i) => (i === 0 ? { ...w, axisU: w.axisU.map((x) => x * (1 - 2 ** -53)) } : w));
assert(!prepareSettledField(scene(breached)).published);
const gates = [];
for (const width of [1 / 64, 1 / 256, 1 / 1024, 2 ** -30, 0]) {
  const bottom = sheet(-0.5),
    top = sheet(0.5);
  // Emission vanishes at the chord between face centres. Its restriction
  // is nonzero on every open subregion in red, identically zero in blue.
  bottom.emission = [...emit([1, 0, 0], [2, 0, 0]), ...emit([0, 0, 1], [0, 0, 2])];
  const r = (1 - width) / 2,
    c = (1 + width) / 2;
  const mask = width
    ? [
        sheet(0, r, 1, -c, 0, black),
        sheet(0, r, 1, c, 0, black),
        sheet(0, width, r, 0, -c, black),
        sheet(0, width, r, 0, c, black),
      ]
    : [sheet(0, 1, 1, 0, 0, black)];
  const f = prepareSettledField(scene([bottom, top, ...mask]));
  if (width) {
    assert(!f.published);
    const faces = [
      [0, 0, -0.5],
      [1, 1, 0.5],
    ].map(([i, side, z]) => regularSupportAt(f.support, i, side, [0.5, 0, z]));
    assert(faces.every((x) => x.positiveReturn === 1 && x.dark === 6 && x.zeroReturn === 6));
    assert.equal(faces[0].connected[0], faces[1].connected[0]);
    gates.push({ width, redReturned: true, greenBlueDark: true, openProducts: f.support.witnesses });
  } else {
    assert(f.published);
    const value = settledRadiance(f, 1, [0.5, 0, 0.5], [0, 0, -1]);
    assert.deepEqual(value, black);
    gates.push({ width, upper: value });
  }
}
// A narrow strip is the only authored source. For a midpoint aperture
// each reflection changes the unfolded x coordinate by strictly less than
// 2w. Coplanar source boundaries carry no area.
const strip = (z, l, h, color) => sheet(z, (h - l) / 2, 1, (l + h) / 2, 0, color);
const delayed = [];
for (const w of [1 / 64, 1 / 256, 1 / 1024]) {
  const shapes = [
    strip(-0.5, -1, -9 / 16, grey),
    strip(-0.5, -9 / 16, -7 / 16, grey),
    strip(-0.5, -7 / 16, 1, grey),
    sheet(0.5),
    strip(0, -1, -w, black),
    strip(0, w, 1, black),
    sheet(0, w, (1 - w) / 2, 0, -(1 + w) / 2, black),
    sheet(0, w, (1 - w) / 2, 0, (1 + w) / 2, black),
  ];
  shapes[1].emission = emit([1, 0, 0]);
  const f = prepareSettledField(scene(shapes));
  const x = regularSupportAt(f.support, 2, 0, [0.5, 0, -0.5]);
  assert.equal(f.support.exhaustive, 7);
  assert.equal(x.positiveReturn, 1);
  assert.equal(x.dark, 6);
  const n = 2 * (Math.floor(15 / 16 / (4 * w)) + 1);
  assert(2 * w * n > 15 / 16 && 2 * w * (n - 2) <= 15 / 16);
  delayed.push({
    halfWidth: w,
    firstPositiveOrder: n,
    query: x,
    projectedPieces: f.support.projections.length,
  });
}
function slots(z, dx = 0) {
  const w = 1 / 16;
  return [
    [-1.5, -1 - w + dx],
    [-1 + w + dx, 1 - w + dx],
    [1 + w + dx, 1.5],
  ].map(([lo, hi]) => strip(z, lo, hi, black));
}
const windows = [];
for (const dx of [0, 1 / 16]) {
  const shapes = [
    strip(0, -1.5, -0.5, grey),
    strip(0, -0.5, 1.5, grey),
    strip(1, -1.5, 1.5, grey),
    ...slots(0.25),
    ...slots(0.75, dx),
  ];
  shapes[0].emission = emit([1, 0, 0]);
  const f = prepareSettledField(scene(shapes));
  assert.equal(f.support.exhaustive, 7);
  const values = [-1, 0, 1].map((x) => regularSupportAt(f.support, 2, 1, [x, 0, 1]));
  assert.equal(values[0].positiveReturn, 1);
  assert.equal(values[1].dark, 7);
  assert.equal(values[2].dark, 7);
  assert(
    values[0].connected[0] >= 0 &&
      values[2].connected[0] >= 0 &&
      values[0].connected[0] !== values[2].connected[0],
  );
  const cut = -1 + 1 / 8 + 1.5 * dx;
  const boundary = [cut - 2 ** -50, cut, cut + 2 ** -50].map((x) =>
    regularSupportAt(f.support, 2, 1, [x, 0, 1]),
  );
  assert.deepEqual(
    boundary.map((s) => s.positiveReturn),
    [1, 0, 0],
  );
  assert.deepEqual(
    boundary.map((s) => s.dark),
    [6, 7, 7],
  );
  const at = (x) => ({ owner: 2, side: 1, position: [x, 0, 1] });
  const connects = regularExchangeSupport(f.support, at(-1), at(1));
  const darkReturns = regularExchangeSupport(f.support, at(1), at(1));
  assert.deepEqual(connects, { positive: 0, zero: 7 });
  assert.deepEqual(darkReturns, { positive: 7, zero: 0 });
  windows.push({
    motion: dx,
    threeQueries: values,
    cut,
    boundary,
    connects,
    darkReturns,
    projectedPieces: f.support.projections.length,
  });
}
const bench = [];
for (const gap of [0, 1e-8]) {
  const room = structuredClone(buildRoom({ slats: 1 })),
    panel = room.rectangles.find((s) => s.id === 'bench-left-leg-front');
  panel.center[1] += gap / 2;
  panel.axisV = panel.axisV.slice();
  panel.axisV[1] -= gap / 2;
  const f = prepareSettledField(sceneGeometry(room));
  const signs = [-1.25, -0.4, 0.45].map((x) => regularSupportAt(f.support, 0, 1, [x, 0, -1.62]));
  assert.deepEqual(
    signs.map((x) => x.positiveReturn),
    gap ? [7, 7, 0] : [0, 7, 0],
  );
  assert.deepEqual(
    signs.map((x) => x.dark),
    gap ? [0, 0, 7] : [7, 0, 7],
  );
  const edge = room.rectangles.find((s) => s.id === 'bench-left-leg-left').center;
  assert.equal(regularSupportAt(f.support, 0, 1, [edge[0], 0, -1.62]), null);
  bench.push({
    gap,
    positiveRGB: signs.map((x) => x.positiveReturn),
    darkRGB: signs.map((x) => x.dark),
    contact: 'exceptional',
  });
}
const original = sceneGeometry(buildRoom({ slats: 1 }));
const reverse = prepareSettledField({
  ...original,
  shapes: original.shapes.toReversed().map((s, i) => ({ ...s, id: 'part-' + i })),
});
const rs = summary(reverse);
assert.deepEqual(
  [rs.positiveRGB, rs.darkRGB, rs.positiveClasses],
  [studies[0].positiveRGB, studies[0].darkRGB, studies[0].positiveClasses],
);
console.log(
  JSON.stringify(
    {
      scope:
        'Regular oriented open patches. Contacts and values on unresolved illuminated regions require separate proofs.',
      studies,
      permutation: rs,
      stack: { front, inside },
      balancedChamber: { radiance, density },
      gates,
      delayed,
      windows,
      bench,
    },
    null,
    2,
  ),
);

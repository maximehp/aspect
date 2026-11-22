// Independent audit witnesses and reciprocal visibility on every owner pair.
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { relative } from 'node:path';
import { fileURLToPath } from 'node:url';
import { buildRoom } from '../src/room.js';
import { roundedBox } from '../src/rounded-box.js';
import { sceneGeometry, sub, dot, cross, unit } from '../src/cpu-geometry.js';
import { prepareSettledField, settledRadiance, settledTransferDensity } from '../src/settled-field.js';
import {
  bindIncidence,
  compileIncidence,
  mutuallyObstructed,
  obstructed,
  zeroExchange,
  materialSide,
} from '../src/optical-incidence.js';
import { visibleKernel } from '../src/transfer-density.js';
import { rasterize, encode } from '../src/field-raster.js';
import { projectSurfaces } from '../src/projected-surfaces.js';
import { referenceGeometry } from './reference-geometry.mjs';
import { presentation, lightWork } from '../src/light-work.js';
const imports = new Set();
function inspect(file) {
  if (imports.has(file.href)) return;
  imports.add(file.href);
  const source = readFileSync(file, 'utf8');
  for (const [, path] of source.matchAll(/(?:from\s+|new URL\(\s*)['"](\.[^'"]+\.js)['"]/g))
    inspect(new URL(path, file));
}
inspect(new URL('../src/room-display.js', import.meta.url));
const productionModules = [...imports].map((href) => relative(process.cwd(), fileURLToPath(href))).sort();
assert(
  ['physical-worker', 'settled-field', 'projected-surfaces', 'solid-projection'].every((name) =>
    productionModules.includes('src/' + name + '.js'),
  ),
);
assert(
  productionModules.every(
    (s) =>
      s.startsWith('src/') &&
      s !== 'src/visibility.js' &&
      !/conic-aperture|joint-aperture|equilibrium-comparison|rounded-intersection/.test(s),
  ),
);
const black = [0, 0, 0],
  white = [1, 1, 1],
  grey = [0.5, 0.5, 0.5],
  axes = [
    [1, 0, 0],
    [0, 1, 0],
    [0, 0, 1],
  ];
const sheet = (center, axisU, axisV, color) => ({ center, axisU, axisV, color });
const screen = sheet([2, 0, 0], axes[1], axes[2], grey),
  eye = [0, 0, 0];
const blocker = sheet([1, 0, 0], [0.5, 2 ** -55, 0], [0, 0, 0.5], black);
function scene(shapes, lampRGB = black) {
  return { shapes, lightPosition: eye, lampRGB };
}
const shallow = prepareSettledField(scene([screen, blocker], white));
const query = (f, p) => settledRadiance(f, 0, p, [-1, 0, 0]);
assert.deepEqual(query(shallow, screen.center), black);
assert.deepEqual(query(prepareSettledField(scene([screen], white)), screen.center), [0.125, 0.125, 0.125]);
assert(query(shallow, [2, 2 ** -52, 0])[0] > 0);
assert.throws(() => rasterize({ published: true, lower: grey }, null, 3840, 2160), /compiled scene/);
assert.throws(() => settledRadiance({ ...shallow }, 0, screen.center, axes[1]), /compiled scene/);
screen.color[0] = 0;
assert(query(shallow, [2, 2 ** -52, 0])[0] > 0);
screen.color[0] = 0.5;
// Both true intersections are just beyond an opaque shadow boundary. Rounding
// the world coordinate first moves them onto the closed blocker.
function projectedLight(scene, eye, direction) {
  const f = prepareSettledField(scene);
  assert(f.published);
  const view = projectSurfaces(f.incidence, eye, direction, [0, 0, 0], [0, 0, 0], 1, 1);
  const h = view.surfaceAt(0, 0, 0, true);
  const radiance = settledRadiance(f, 0, h.p, h.n, h.side, h.extension);
  const display = rasterize(f, { ...view, runs: [0, 1, 0, 0] }, 1, 1).data[0];
  return { radiance: radiance[0], display, quadratic: !!h.extension };
}
const sheetEdge = projectedLight(
  scene(
    [sheet([0, 0, 2], [2, 0, 0], [0, 2, 0], grey), sheet([0, 0, 1], [0.5, 0, 0], [0, 0.75, 0], black)],
    white,
  ),
  [1, 0, 1.5],
  [2 ** -54, 0, 1],
);
assert.deepEqual(sheetEdge, { radiance: 0.08944271909999159, display: 81, quadratic: false });
const sphereEdge = projectedLight(
  {
    shapes: [
      roundedBox('curved receiver', [10, 0, 3], axes, [1, 1, 1], 1, grey),
      sheet([9.5, 0, 1], [0.5, 0, 0], [0, 0.1, 0], black),
    ],
    lampRGB: white,
    lightPosition: [10, 0, 0],
  },
  [10, 0.5, 0],
  [2 ** -55, -0.25, 1],
);
assert(sphereEdge.quadratic && sphereEdge.display > 0 && sphereEdge.radiance === 0.125);
const sourceBall = roundedBox('source', [0, 0, 4], axes, [1, 1, 1], 1, black);
sourceBall.emission = [
  { powers: [0, 0, 0], rgb: white },
  { powers: [1, 0, 0], rgb: [0.25, 0.25, 0.25] },
];
const ballPair = prepareSettledField(
  scene([roundedBox('target', eye, axes, [1, 1, 1], 1, black), sourceBall]),
);
assert(ballPair.published);
const endpoints = [
  [0.125, 0, -1],
  [0, 0.1875, 1],
].map((direction, i) => {
  const surface = projectSurfaces(ballPair.incidence, [0, 0, 2], direction, [0, 0, 0], [0, 0, 0], 1, 1);
  return { physical: { owner: i, ...surface.surfaceAt(0, 0, i, true) }, numeric: surface.surfaceAt(0, 0, i) };
});
assert(endpoints.every((e) => e.physical.extension));
const [firstBall, secondBall] = endpoints.map((e) => e.numeric);
const dBall = sub(secondBall.p, firstBall.p),
  d2Ball = dot(dBall, dBall);
const expectedDensity =
  ((1 + 0.25 * secondBall.p[0]) * dot(firstBall.n, dBall) * -dot(secondBall.n, dBall)) /
  (Math.PI * d2Ball * d2Ball);
const exactPairDensity = settledTransferDensity(ballPair, ...endpoints.map((e) => e.physical))[0];
assert(Math.abs(exactPairDensity - expectedDensity) < 1e-15);
const fractionalLamp = sheet([1, 0, 0], axes[1], axes[2], Array(3).fill(2 ** -54));
fractionalLamp.emission = [1, 2 ** -53].map((x) => ({ powers: [0, 0, 0], rgb: Array(3).fill(x) }));
const combined = prepareSettledField(scene([fractionalLamp], white));
const combinedValue = settledRadiance(combined, 0, fractionalLamp.center, [-1, 0, 0])[0];
assert.equal(combinedValue, 1 + 2 ** -52);
const face = sheet([0, 0, 0], axes[0], axes[2], black);
const ball = roundedBox('sphere', eye, axes, [1, 1, 1], 1, black);
function incidences(shape, cases) {
  const g = compileIncidence([shape]);
  for (const [a, b, expected] of cases) {
    assert.equal(obstructed(bindIncidence(g, a), b, -1), expected);
    assert.equal(mutuallyObstructed(g, -1, a, -1, b), expected);
    assert.equal(mutuallyObstructed(g, -1, b, -1, a), expected);
  }
  return cases.length;
}
const planarCases = incidences(face, [
  [[-2, 0, 0], [-1, 0, 0], false],
  [[-2, 0, 0], [1, 0, 0], true],
  [[0, 1, 0], [0, 0, 0], false],
  [[0, 1, 0], [0, -1, 0], true],
  [[2, 0, 0], [0, 0, 2], true],
  [[2, 0, 0], [0, 0, 2 + 2 ** -50], false],
]);
const sphereCases = incidences(ball, [
  [[-2, 1, 0], [2, 1, 0], true],
  [[-2, 1 + 2 ** -52, 0], [2, 1 + 2 ** -52, 0], false],
  [[-2, 1 - 2 ** -53, 0], [2, 1 - 2 ** -53, 0], true],
  [[-2, 0, 0], [-1, 0, 0], false],
  [[-1, 0, 0], [1, 0, 0], true],
  [[0, 0, 0], [0.5, 0.5, 0.5], true],
]);
const lamp = { ...ball, center: [0, 2, 0], emission: [{ powers: black, rgb: white }] };
const plane = sheet(eye, axes[0], axes[2], grey);
const field = prepareSettledField(scene([plane, lamp]));
assert(field.published && Object.isFrozen(field.sides[0][0]));
const before = { ...lightWork };
const rgb = presentation(() => settledRadiance(field, 0, eye, axes[1]));
assert.deepEqual(rgb, [0.125, 0.125, 0.125]);
const source = { owner: 0, p: eye, n: axes[1] },
  target = { owner: 1, p: [0, 1, 0], n: [0, -1, 0] };
assert.deepEqual(
  presentation(() => settledTransferDensity(field, target, source)),
  rgb.map((x) => x / Math.PI),
);
assert.deepEqual(lightWork, before);
// Integrate on the true angular cap about its own axis, with azimuth clipped
// independently at each polar angle. This integral is confined to the oracle.
function capOracle(center, r, sign) {
  const d = Math.hypot(...center),
    c = (sign * center[1]) / d,
    t = Math.sqrt(1 - c * c);
  const alpha = Math.asin(r / d),
    count = 32768;
  let sum = 0;
  for (let i = 0; i < count; i++) {
    const a = (alpha * (i + 0.5)) / count,
      A = c * Math.cos(a),
      B = t * Math.sin(a);
    const phi = A >= B ? Math.PI : A <= -B ? 0 : Math.acos(-A / B);
    sum += 2 * (A * phi + B * Math.sin(phi)) * Math.sin(a);
  }
  return (0.5 * sum * alpha) / (count * Math.PI);
}
const horizon = [-0.8, -0.2, 0, 0.6, 0.99].map((h) => {
  const center = [3, h, 0],
    s = { ...lamp, center };
  const f = prepareSettledField(scene([plane, s]));
  assert(f.published);
  const value = settledRadiance(f, 0, eye, axes[1])[0],
    expected = capOracle(center, 1, 1);
  assert(Math.abs(value - expected) < 2e-10);
  return { h, value, expected };
});
// At a one-ulp grazing departure the three unprotected double terms can
// sum to a negative value. Verify the positive scale against its limit:
// C ~ 8 sqrt(2R) (R+h)^(5/2) / (15 pi (d²-R²)^(3/2)) for unit albedo.
const grazing = 1 - 2 ** -53,
  near = prepareSettledField(scene([plane, { ...lamp, center: [3, -grazing, 0] }]));
const grazingValue = settledRadiance(near, 0, eye, axes[1])[0];
assert.equal(grazingValue, 5.774251126850791e-43); // Independent 100-decimal evaluation.
assert(!prepareSettledField(scene([plane, lamp, sheet([0, 1, 0], axes[0], axes[2], black)])).published);
// The exact aperture is one binary64 position beyond a physical shadow
// event. Independent 85-decimal integration over the exposed strip gives
// 5.01446729972395549090799720672387374e-18 for this reflectance.
const narrow = (y, w, color) => sheet([0, y, 0], [w, 0, 0], axes[2], color);
const narrowLamp = { ...narrow(1, 0.125, black), emission: [{ powers: black, rgb: white }] };
const penumbra = prepareSettledField(scene([narrow(0, 4, grey), narrowLamp, narrow(0.5, 1.125, black)]));
const edgeValue = settledRadiance(penumbra, 0, [2.125, 0, 0], axes[1])[0];
const slitValue = settledRadiance(penumbra, 0, [2.125 + 2 ** -51, 0, 0], axes[1])[0];
for (let k = 0; k < 65; k++) {
  const p = [-4 + k / 8, 0, ((k % 7) - 3) / 4];
  const rgb = settledRadiance(penumbra, 0, p, axes[1]);
  assert.deepEqual(settledRadiance(penumbra, 0, p, axes[1], undefined, undefined, encode), rgb.map(encode));
}

assert.equal(edgeValue, 0);
assert.equal(slitValue, 5.014467299723956e-18);
// Two reflecting owners and a two-sided source. The screen covers their
// entire mutual aperture, so the scene operator has zero reflected feedback.
const upper = sheet([0, 4, 0], axes[0], axes[2], grey);
const separator = { ...sheet([0, 2, 0], axes[0], axes[2], black), emission: [{ powers: black, rgb: white }] };
const isolated = prepareSettledField(scene([plane, upper, separator]));
assert(isolated.published);
const nearSide = settledRadiance(isolated, 0, eye, axes[1]),
  farSide = settledRadiance(isolated, 1, upper.center, [0, -1, 0]);
assert(nearSide[0] > 0);
assert.deepEqual(nearSide, farSide);
const openSeparator = { ...separator, axisU: [1 - 2 ** -53, 0, 0] };
assert(!prepareSettledField(scene([plane, upper, openSeparator])).published);
assert(
  !prepareSettledField(scene([plane, { ...plane, color: black, emission: [{ powers: black, rgb: white }] }]))
    .published,
);
const cube = axes.flatMap((n, i) =>
  [-1, 1].map((sign) => ({
    ...sheet(
      n.map((v) => 2 + v * sign),
      axes[(i + 1) % 3].slice(),
      axes[(i + 2) % 3].slice(),
      grey,
    ),
    emission: [{ powers: black, rgb: grey }],
  })),
);
const sealed = prepareSettledField(scene(cube));
assert(sealed.published);
assert.deepEqual(settledRadiance(sealed, 0, cube[0].center, axes[0]), white);
const brightCube = cube.map((s) => ({
  ...s,
  emission: [...s.emission, { powers: black, rgb: white.map(() => 2 ** -56) }],
}));
const retained = prepareSettledField(scene(brightCube));
assert(retained.published);
assert.deepEqual(retained.sides[0][0].exactConstant[0], { n: 2n ** 55n + 1n, d: 2n ** 55n });
const oblique = sheet([0, 0, 0], [1, -1, 0], [0, 1, -1], white),
  distant = [2 ** 60, 1, -(2 ** 60)];
const obliqueField = prepareSettledField({ shapes: [oblique], lightPosition: distant, lampRGB: white });
assert(obliqueField.published);
const obliqueValue = settledRadiance(obliqueField, 0, oblique.center, white)[0];
assert.equal(obliqueValue, 1.3319721969083024e-55);
const grazingDensity = visibleKernel([], 0, oblique.center, white, 1, distant, [-1, 0, 0]);
assert(grazingDensity > 0);
cube[0].axisU[1] = 1 - 2 ** -53;
assert(!prepareSettledField(scene(cube)).published);
function position(s, u, v) {
  if (!s.axes) return s.center.map((x, k) => x + u * s.axisU[k] + v * s.axisV[k]);
  const n = [u, v, 0.7],
    len = Math.hypot(...n);
  return s.center.map((x, k) =>
    s.axes.reduce(
      (y, axis, j) => y + axis[k] * (Math.sign(n[j]) * (s.halfSize[j] - s.radius) + (s.radius * n[j]) / len),
      x,
    ),
  );
}
const signed = { ...plane, color: black, emission: [{ powers: [1, 0, 0], rgb: white }] };
assert(!prepareSettledField(scene([signed])).published);
signed.emission.push({ powers: black, rgb: white });
const positive = prepareSettledField(scene([signed]));
assert.deepEqual(settledRadiance(positive, 0, [-1, 0, 0], axes[1]), black);
assert.deepEqual(settledRadiance(positive, 0, [0.5, 0, 0], axes[1]), [1.5, 1.5, 1.5]);
const rooms = [];
for (const edits of [
  { slats: 1 },
  { slats: 1, angle: (-46 * Math.PI) / 180 },
  { slats: 9, secondBlind: true },
]) {
  const room = buildRoom(edits),
    pose = sceneGeometry(room),
    g = compileIncidence(pose.shapes);
  const shadows = bindIncidence(g, room.lightPosition);
  let cycle;
  let pairs = 0,
    certifiedZero = 0,
    checks = 0,
    clear = 0,
    tangential = 0;
  for (const [i, s] of pose.shapes.entries())
    for (let j = i + 1; j < g.length; j++) {
      const t = pose.shapes[j],
        others = pose.shapes.filter((_, k) => k !== i && k !== j);
      const ref = referenceGeometry({
        rectangles: others.filter((s) => !s.axes),
        roundedBoxes: others.filter((s) => s.axes),
      });
      const zero = zeroExchange(g, i, j);
      certifiedZero += Number(zero);
      pairs++;
      for (const k of [-1, 1]) {
        const a = position(s, k * 0.231, 0.379),
          b = position(t, -0.313, k * 0.217);
        const value = mutuallyObstructed(g, i, a, j, b);
        assert.equal(value, mutuallyObstructed(g, j, b, i, a), s.id + ' / ' + t.id + ' reciprocity');
        const d = sub(b, a),
          n = s.axes ? null : unit(cross(s.axisU, s.axisV)),
          m = t.axes ? null : unit(cross(t.axisU, t.axisV));
        if ((n && dot(n, d) === 0) || (m && dot(m, d) === 0)) {
          assert.equal(visibleKernel(g, i, a, n ?? d, j, b, m ?? d), 0);
          tangential++;
          continue;
        }
        if (zero) assert(value);
        assert.equal(value, ref.trace(a, d, -1, true), s.id + ' / ' + t.id + ' oracle');
        if (
          !cycle &&
          !value &&
          n &&
          m &&
          dot(n, sub(room.lightPosition, a)) * dot(n, d) > 0 &&
          !obstructed(shadows, a, i) &&
          g.every(
            (body) =>
              (body.owner === i || materialSide(body, a) > 0) &&
              (body.owner === j || materialSide(body, b) > 0),
          )
        ) {
          // Positive incidence and clearance persist on open subdomains of
          // both supports. Reciprocity carries the lit source back to itself.
          cycle = { from: s.id, to: t.id, a, b };
        }
        checks++;
        clear += Number(!value);
      }
    }
  assert(cycle);
  rooms.push({ edits, cycle, owners: g.length, pairs, certifiedZero, checks, clear, tangential });
}
console.log(
  JSON.stringify(
    {
      productionModules,
      combinedEmissionAndLamp: combinedValue,
      projectedShadowEdge: { sheet: sheetEdge, sphere: sphereEdge, curvedPairDensity: exactPairDensity },
      shallow: { clear: 0.125, blocked: query(shallow, screen.center) },
      penumbra: { edgeValue, slitValue, outputRoundingChecks: 65 },
      planarCases,
      sphereCases,
      emittingSphere: {
        value: rgb,
        grazingValue,
        expression: field.sides[0][0].laws[0].kind,
        density: rgb.map((x) => x / Math.PI),
        horizon,
      },
      separatedReflectors: { nearSide, farSide },
      pointLampHorizon: { obliqueValue, grazingDensity },
      contact: { sealed: sealed.published, subUlpOpeningPublished: false },
      rooms,
    },
    null,
    2,
  ),
);

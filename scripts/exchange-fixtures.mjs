// Unrelated open authored layouts, including a rigidly rotated exchange,
// a moving curved occluder and an independently translated emitting sheet.
import { compileIncidence } from '../src/optical-incidence.js';
import { roundedBox } from '../src/rounded-box.js';
import { horizonProducts } from '../research/lighting/horizon-products.js';
import { prepareSettledField } from '../src/settled-field.js';

const grey = [0.375, 0.5, 0.625],
  axes = [
    [1, 0, 0],
    [0, 1, 0],
    [0, 0, 1],
  ];
const sheet = (id, center, axisU, axisV) => ({ id, center, axisU, axisV, color: grey });
function layout(count, options = {}) {
  const { tilted, spatial, move, block, shuffle } = options;
  const sheets = [sheet('base', [0, 0, 0], [0, 5, 0], [0, 0, 5])];
  for (let k = 0; k < count; k++) {
    const y = 5 * (2 * k - count + 1);
    const s = sheet('tile-' + k, [10, y + (move && k === 0 ? 5 : 0), 0], [0, -2.5, 0], [0, 0, 2.5]);
    if (spatial)
      s.emission = [
        { powers: [0, 0, 0], rgb: [0.5, 0.25, 0.125] },
        { powers: [0, 0, 2], rgb: [0.015625, 0.03125, 0.0625] },
      ];
    sheets.push(s);
  }
  // The input numbers are dyadic after this rotation. No rounded trigonometry.
  const rotate = ([x, y, z]) => [(3 * x - 4 * y) / 5, (4 * x + 3 * y) / 5, z];
  if (tilted) for (const s of sheets) for (const k of ['center', 'axisU', 'axisV']) s[k] = rotate(s[k]);
  if (block)
    sheets.push(
      roundedBox('moving body', [5, block === 'inside' ? 0 : 100, 0], axes, [1, 1, 1], 1, [0, 0, 0]),
    );
  if (shuffle) {
    sheets.reverse();
    sheets.forEach((s, i) => (s.id = 'arbitrary-' + (17 * i + 3)));
  }
  const pose = {
    shapes: sheets,
    lightPosition: tilted ? rotate([5, 0, 5]) : [5, 0, 5],
    lampRGB: spatial ? [0, 0, 0] : [5, 3, 2],
  };
  const g = compileIncidence(sheets);
  const traces = g.flatMap((s, i) => (s.sheet ? horizonProducts(pose, g, i) : []));
  const published = prepareSettledField(pose).published;
  return {
    lamp: pose.lightPosition,
    intensity: pose.lampRGB,
    traces,
    published,
    solids: sheets.filter((s) => s.axes).length,
  };
}
const fixtures = [
  ['two', 1, {}],
  ['three-tiles', 3, {}],
  ['rename-reorder', 3, { shuffle: true }],
  ['tilt-source', 3, { tilted: true, spatial: true }],
  ['moved-tile', 3, { move: true }],
  ['body-outside', 2, { block: 'outside' }],
  ['body-inside', 2, { block: 'inside' }],
  ['five-tiles', 5, {}],
].map(([name, n, options]) => ({ name, ...layout(n, options) }));
console.log(JSON.stringify(fixtures, (_, v) => (typeof v === 'bigint' ? String(v) : v)));

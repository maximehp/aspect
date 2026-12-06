// Authored optical controls. Lengths are metres and material coefficients are per metre.
import { cross, sub, unit } from '../cpu-geometry.js';

const add = (a, b) => a.map((v, k) => v + b[k]);
const scale = (a, s) => a.map((v) => v * s);
const panel = (id, center, axisU, axisV, color, extra = {}) => ({
  id,
  center,
  axisU,
  axisV,
  color,
  ...extra,
});
const aligned = [
  [1, 0, 0],
  [0, 1, 0],
  [0, 0, 1],
];
export const materialCamera = { position: [2.45, 1.67, 3.65], yaw: -0.51, pitch: -0.235, fov: Math.PI / 3 };

export function wedge(center, halfWidth, depth, leftHeight, rightHeight, material) {
  const vertices = [];
  for (const z of [-depth, depth])
    vertices.push(
      ...[
        [-halfWidth, 0, z],
        [halfWidth, 0, z],
        [halfWidth, rightHeight, z],
        [-halfWidth, leftHeight, z],
      ].map((v) => add(v, center)),
    );
  return {
    id: 'wedge',
    vertices,
    faces: [
      [3, 2, 1, 0],
      [4, 5, 6, 7],
      [0, 1, 5, 4],
      [1, 2, 6, 5],
      [2, 3, 7, 6],
      [3, 0, 4, 7],
    ],
    material,
  };
}
export function materialRoom({
  material = 'mixed',
  layout = 'studio',
  lampMove = 0,
  roughness = 0.22,
  density = 1,
  cloudMove = 0,
  deformed = false,
  intensity = 1,
  angle = 0,
  fixture = material,
  blackTable = false,
  wallScale = 1,
  scatteringScale = 1,
} = {}) {
  const held = layout === 'alternate';
  const wedgeTest = ['putty', 'gel', 'wax'].includes(fixture);
  const lamp = add(wedgeTest ? [-0.24, 1.12, 0.49] : held ? [0.88, 2.16, 0.38] : [-0.55, 2.05, 0.15], [
    lampMove,
    0.15 * lampMove,
    0,
  ]);
  const table = held ? [0.2, 0.57, -0.08] : [0, 0.55, 0];
  const target = add(table, wedgeTest ? [-0.2, 0.044, 0.32] : [held ? 0.1 : -0.22, 0, 0]);
  const forward = unit(sub(target, lamp)),
    u = unit(cross(forward, [0, 0, 1])),
    v = unit(cross(forward, u));
  const stone = [0.57, 0.54, 0.48],
    oak = [0.57, 0.35, 0.18];
  const rectangles = [
    panel('floor', [0, 0, 0], [2.3, 0, 0], [0, 0, -2.0], [0.43, 0.44, 0.4]),
    panel('back wall', [0, 1.35, -1.48], [2.3, 0, 0], [0, 1.35, 0], [0.63, 0.67, 0.65]),
    panel('side wall', [-2.15, 1.35, 0], [0, 0, -1.48], [0, 1.35, 0], [0.52, 0.41, 0.34]),
    panel('table', table, [1.08, 0, 0], [0, 0, -0.64], stone),
    ...[-0.8, 0.8].map((x, i) =>
      panel('table end ' + i, add(table, [x, -table[1] / 2, 0]), [0, 0, -0.48], [0, table[1] / 2, 0], oak),
    ),
    panel(
      'shelf',
      held ? [-0.78, 1.18, -0.67] : [0.82, 1.1, -0.62],
      [0.5, 0, held ? 0.16 : 0],
      [0, 0, -0.36],
      [0.53, 0.38, 0.25],
    ),
    panel(
      'receiver',
      held ? [0.87, 0.8, -0.26] : [-0.82, 0.77, -0.48],
      [0.18, 0, 0.055],
      [0, 0.2, 0],
      [0.75, 0.7, 0.55],
    ),
    panel('lamp', lamp, scale(u, wedgeTest ? 0.055 : 0.19), scale(v, wedgeTest ? 0.045 : 0.15), [0, 0, 0], {
      emission: [{ powers: [0, 0, 0], rgb: scale([19, 16, 12.5], intensity) }],
    }),
  ];
  if (held)
    rectangles.push(panel('divider', [1.23, 0.73, -0.5], [0.11, 0, -0.36], [0, 0.73, 0], [0.35, 0.51, 0.48]));
  if (wedgeTest) {
    // Four shutters leave a finite opening above the thin end of the specimen.
    const c = add(lamp, scale(forward, 0.24)),
      gap = 0.036;
    for (const sign of [-1, 1]) {
      rectangles.push(
        panel(
          'horizontal shutter ' + sign,
          add(c, scale(v, sign * (0.3 + gap))),
          scale(u, 0.65),
          scale(v, 0.3),
          [0.02, 0.02, 0.02],
        ),
      );
      rectangles.push(
        panel(
          'vertical shutter ' + sign,
          add(c, scale(u, sign * (0.3 + gap))),
          scale(u, 0.3),
          scale(v, gap),
          [0.02, 0.02, 0.02],
        ),
      );
    }
    rectangles.push(
      panel('wedge card', add(table, [0.03, 0.13, 0.51]), [0.21, 0, 0], [0, 0.12, 0], [0.7, 0.69, 0.66]),
    );
  }
  const room = {
    transport: 'mixed',
    rectangles,
    roundedBoxes: [],
    solids: [],
    media: [],
    lightPosition: lamp,
    lampRGB: [0, 0, 0],
  };
  const glass = { kind: 'dielectric', ior: 1.5, absorption: [0.018, 0.014, 0.008] };
  if (['glass', 'mixed'].includes(material)) {
    const radius = 0.243;
    room.roundedBoxes.push({
      id: 'glass',
      center: add(target, [0, radius, 0]),
      axes: aligned,
      halfSize: [radius, radius, radius],
      radius,
      color: [0, 0, 0],
      material: glass,
    });
  }
  if (material === 'pane') {
    const center = add(table, [-0.18, 0.34, 0.05]);
    room.solids.push(wedge(add(center, [0, -0.02, 0]), 0.31, 0.23, 0.045, 0.045, glass));
  }
  if (['mirror', 'gloss', 'mixed'].includes(material)) {
    const center = add(table, [held ? -0.49 : 0.51, 0.255, -0.09]);
    const aim = add(table, [0.18, 0.35, -1.48]);
    const n = unit(add(unit(sub(lamp, center)), unit(sub(aim, center))));
    const u = unit(cross([0, 1, 0], n)),
      v = cross(n, u);
    rectangles.push(
      panel('reflector', center, scale(u, 0.29), scale(v, 0.23), [0, 0, 0], {
        material: {
          kind: material === 'mirror' ? 'mirror' : 'glossy',
          reflectance: [0.88, 0.84, 0.78],
          roughness,
        },
      }),
    );
  }
  if (['putty', 'gel', 'wax', 'mixed'].includes(material)) {
    const m =
      material === 'putty'
        ? { kind: 'diffuse', color: [0.7, 0.51, 0.38] }
        : {
            kind: 'dielectric',
            ior: 1.36,
            absorption: material === 'gel' ? [0.48, 1.65, 3.7] : [0.2, 0.65, 1.65],
            scattering: material === 'gel' ? [0, 0, 0] : [9, 10, 12],
          };
    room.solids.push(
      wedge(
        add(table, [material === 'mixed' ? 0.53 : 0.03, 0.002, 0.32]),
        deformed ? 0.34 : 0.29,
        0.12,
        0.036,
        deformed ? 0.15 : 0.29,
        m,
      ),
    );
  }
  if (['absorbing air', 'dust', 'mixed'].includes(fixture)) {
    const center = [-0.22 + cloudMove, 1.48, -0.08],
      half = [0.66, 0.32, 0.38];
    if (material !== 'matte')
      room.media.push({
        center,
        half,
        absorption: scale([0.15, 0.2, 0.26], density),
        scattering: scale(material === 'absorbing air' ? [0, 0, 0] : [0.74, 0.66, 0.54], density),
      });
    rectangles.push(
      panel('shielded card', [-0.68, 1.31, -0.35], [0.095, 0, 0], [0, 0.09, 0], [0.76, 0.71, 0.65]),
    );
    rectangles.push(
      panel('card shade', [-0.67, 1.44, -0.29], [0.16, 0, 0], [0, 0, -0.13], [0.07, 0.07, 0.07]),
    );
    // Store the authored rotation at a stable precision across JavaScript math
    // libraries. Scene signatures include the exact authored vertex coordinates.
    const cosine = Number(Math.cos(angle).toPrecision(14));
    const sine = Number(Math.sin(angle).toPrecision(14));
    for (let i = -1; i <= 1; i++) {
      const c = add(lamp, add(scale(forward, 0.3), scale(u, i * 0.14)));
      rectangles.push(
        panel(
          'blade ' + i,
          c,
          scale(add(scale(u, cosine), scale(forward, sine)), 0.041),
          scale(v, 0.3),
          [0.19, 0.2, 0.19],
        ),
      );
    }
  }
  if (blackTable) rectangles.find((s) => s.id === 'table').color = [0, 0, 0];
  if (wallScale !== 1)
    for (const s of rectangles.filter((s) =>
      ['table', 'table end 0', 'table end 1', 'back wall', 'side wall', 'floor', 'shelf'].includes(s.id),
    ))
      s.color = scale(s.color, wallScale);
  for (const m of room.media) {
    m.absorption = m.absorption.map((x, k) => x + (1 - scatteringScale) * m.scattering[k]);
    m.scattering = scale(m.scattering, scatteringScale);
  }
  return room;
}

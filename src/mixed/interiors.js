// Two authored interiors for the ordinary room. Positions and sizes are in metres.
import { cross, unit } from '../cpu-geometry.js';
import { buildRoom, STUDIO_WINDOW } from '../room.js';
import { roundedBox } from '../rounded-box.js';
import { wedge } from './room.js';

const glass = { kind: 'dielectric', ior: 1.5, absorption: [0.12, 0.035, 0.014] };
const wax = { kind: 'dielectric', ior: 1.38, absorption: [0.17, 1.55, 3.4], scattering: [8, 9, 10] };

const mirror = { kind: 'mirror', reflectance: [0.9, 0.93, 0.95] };
const darkBronze = [0.16, 0.09, 0.047];
const axes = [
  [1, 0, 0],
  [0, 1, 0],
  [0, 0, 1],
];
const face = (id, center, axisU, axisV, color, material) => ({
  id,
  center,
  axisU,
  axisV,
  color,
  ...(material && { material }),
});
const lamp = (id, center, u, v, rgb) => ({
  ...face(id, center, u, v, [0, 0, 0]),
  emission: [{ powers: [0, 0, 0], rgb }],
});
const sphere = (id, x, bottom, z, radius) => ({
  id,
  center: [x, bottom + radius, z],
  axes,
  halfSize: [radius, radius, radius],
  radius,
  color: [0, 0, 0],
  material: glass,
});
const prism = (id, center, w, d, l, r, material) => ({ ...wedge(center, w, d, l, r, material), id });
const mul = (a, s) => a.map((x) => x * s);
const stone = [0.76, 0.67, 0.51];

export const windowCamera = { position: [-2.53, 1.69, -2.38], yaw: -1.04, pitch: 0.22, fov: 0.77 };

export const interiorCameras = {
  limestone: { position: [1.18, 1.33, 1.33], yaw: -0.39, pitch: -0.065, fov: 0.87 },
  courtyard: { position: [1.95, 1.6, 3.65], yaw: -0.32, pitch: -0.09, fov: 0.91 },
};

export function limestoneStudio({
  material = 'mixed',
  intensity = 1,
  density = 1,
  roughness = 0.24,
  deformed = false,
} = {}) {
  const original = buildRoom({ slats: 1 });
  const room = {
    ...original,
    transport: 'mixed',
    rectangles: original.rectangles.filter((r) => r.id !== 'exterior-wall'),
    roundedBoxes: [],
    solids: [],
    media: [],
    lampRGB: [0, 0, 0],
  };
  const has = (kind) => material === 'mixed' || material === kind;
  const { x, sill, head, rear, front } = STUDIO_WINDOW;
  const windowCenter = [x, (sill + head) / 2, (rear + front) / 2];
  const windowU = [0, 0, (front - rear) / 2],
    windowV = [0, (head - sill) / 2, 0];
  const transmission = material === 'gel' ? [0.53, 0.9, 0.83] : [0.94, 0.985, 0.975];
  room.rectangles.push(
    face('west window glass', windowCenter, windowU, windowV, [0, 0, 0], {
      kind: 'thinGlass',
      ior: 1.52,
      transmittance: transmission,
    }),
  );
  // Use the original solid nine-blade blind, mounted on the exterior of the pane.
  for (const blade of buildRoom({ slats: 9 }).roundedBoxes) {
    const center = [x - 0.15, blade.center[1], blade.center[2]];
    room.roundedBoxes.push(
      roundedBox(blade.id, center, blade.axes, blade.halfSize, blade.radius, blade.color),
    );
  }
  // A small angular source keeps the louver shadows nearly parallel across the room.
  // A much dimmer, cool exterior sky supplies fill through the same glazing.
  const direction = unit([1, -0.7, -0.55]);
  const distance = 400,
    halfWidth = distance * Math.tan((0.265 * Math.PI) / 180);
  const right = unit(cross([0, 1, 0], direction));
  const sunCenter = windowCenter.map((v, k) => v - distance * direction[k]);
  room.rectangles.push(
    lamp(
      'afternoon sun',
      sunCenter,
      mul(right, halfWidth),
      mul(cross(direction, right), halfWidth),
      mul([54000, 43200, 30900], intensity),
    ),
    lamp('western sky', [-510, 2, -1.25], [0, 0, -1000], [0, 700, 0], mul([0.54, 0.72, 1.0], intensity)),
  );
  const top = 0.62;
  if (has('glass')) room.roundedBoxes.push(sphere('optical glass', -0.9, top, -1.62, 0.29));
  if (has('wax') || material === 'putty')
    room.solids.push(
      prism(
        'amber maquette',
        [0.3, top + 0.0005, -1.59],
        0.25,
        0.2,
        0.17,
        deformed ? 0.22 : 0.42,
        material === 'putty' ? { kind: 'diffuse', color: [0.76, 0.41, 0.12] } : wax,
      ),
    );
  if (has('mirror')) {
    // The left edge is hinged to the north wall. The face turns toward
    // the window so its reflection reads from the bench's opening view.
    const along = [0.824, 0, 0.566575678],
      normal = [-along[2], 0, along[0]];
    const mount = [1.92, 1.6, -4.075];
    room.rectangles.push(face('mirror frame', mount, mul(along, 0.55), [0, 0.87, 0], darkBronze));
    room.rectangles.push(
      face(
        'silver mirror',
        mount.map((v, k) => v + 0.016 * normal[k]),
        mul(along, 0.525),
        [0, 0.845, 0],
        [0, 0, 0],
        mirror,
      ),
    );
  }
  if (has('gloss')) {
    const index = room.rectangles.findIndex((r) => r.id === 'print-clay');
    room.rectangles[index] = {
      ...room.rectangles[index],
      material: { kind: 'glossy', roughness, reflectance: [0.72, 0.29, 0.13] },
    };
  }
  if (has('dust') || material === 'absorbing air')
    room.media.push({
      center: [0, 1.85, 0.05],
      half: [3.4, 1.85, 4.45],
      absorption: mul([0.009, 0.014, 0.024], density),
      scattering: mul(material === 'absorbing air' ? [0, 0, 0] : [0.055, 0.054, 0.05], density),
    });
  // Studio edits can change nested material spectra and exact sheet edges.
  // Each scene owns those values even when its defaults share a template.
  return structuredClone(room);
}

export function roseCourtyard({ intensity = 1 } = {}) {
  const arches = [];
  const blush = [0.73, 0.235, 0.175],
    coral = [0.64, 0.145, 0.085],
    ultramarine = [0.07, 0.16, 0.255];
  const rectangles = [
    face('travertine paving', [0, 0, 0], [4.2, 0, 0], [0, 0, -5.4], stone),
    face('rose screen', [-1.35, 1.9, -3.7], [2.85, 0, 0], [0, 1.9, 0], blush),
    face('door pier', [3.7, 1.9, -3.7], [0.5, 0, 0], [0, 1.9, 0], blush),
    face('carmine return', [-4.2, 2.05, -0.2], [0, 0, 5.1], [0, 2.05, 0], coral),
    face('sand return', [4.2, 2.1, -0.2], [0, 0, 5.1], [0, 2.1, 0], [0.83, 0.6, 0.38]),
    face('ochre passage', [2.55, 2, -5.35], [1.65, 0, 0], [0, 2, 0], [0.9, 0.52, 0.16]),
    // A dark blue glazed reflecting channel is set into the paving.
    face('glazed channel', [-2.08, 0.012, -0.5], [1.27, 0, 0], [0, 0, -2.6], ultramarine, {
      kind: 'glossy',
      roughness: 0.12,
      reflectance: [0.23, 0.44, 0.62],
    }),
    face('channel coping', [-0.74, 0.027, -0.5], [0.065, 0, 0], [0, 0, -2.61], [0.89, 0.74, 0.51]),
    lamp('sky lantern', [0, 6.3, -2.3], [32, 0, 0], [0, 0, 32], mul([0.65, 0.84, 1.12], intensity)),
    lamp('afternoon sun', [-3.55, 5.65, 2.4], [0.5, 0, 0], [0, 0, 0.43], mul([122, 92, 52], intensity)),
  ];
  const spring = 1.87,
    radius = 0.85;
  for (let i = 0; i < 12; i++) {
    const arc = (t) => [2.35 + radius * Math.cos(t), spring + radius * Math.sin(t), -3.7];
    const a = arc((Math.PI * i) / 12),
      b = arc((Math.PI * (i + 1)) / 12);
    // Explicit quadrilateral geometry keeps the outline independent of viewing resolution.
    arches.push({
      id: 'arch block ' + i,
      vertices: [a, b, [b[0], 3.8, -3.7], [a[0], 3.8, -3.7]],
      faces: [[3, 2, 1, 0]],
      material: { kind: 'diffuse', color: blush },
    });
    rectangles.push(
      face(
        'arch reveal ' + i,
        [(a[0] + b[0]) / 2, (a[1] + b[1]) / 2, -3.9],
        [(a[0] - b[0]) / 2, (a[1] - b[1]) / 2, 0],
        [0, 0, 0.2],
        coral,
      ),
    );
  }
  for (const x of [1.5, 3.2])
    rectangles.push(face('door reveal ' + x, [x, spring / 2, -3.9], [0, spring / 2, 0], [0, 0, 0.2], coral));
  // Three broad steps and their risers lead to a sculpture against the rose wall.
  for (let j = 0; j < 3; j++) {
    const y = 0.23 * (j + 1),
      front = -0.06 - 0.46 * j,
      back = -3.69;
    rectangles.push(
      face('step ' + j, [0.24, y, (front + back) / 2], [0.9, 0, 0], [0, 0, (back - front) / 2], stone),
      face('riser ' + j, [0.24, y - 0.115, front], [0.9, 0, 0], [0, 0.115, 0], stone),
      face(
        'step side ' + j,
        [-0.66, y - 0.115, (front + back) / 2],
        [0, 0.115, 0],
        [0, 0, (back - front) / 2],
        stone,
      ),
      face(
        'step end ' + j,
        [1.14, y - 0.115, (front + back) / 2],
        [0, 0.115, 0],
        [0, 0, (back - front) / 2],
        stone,
      ),
    );
  }
  // Offset plum fins cast distinct vertical stripes across the portal.
  for (let i = 0; i < 4; i++)
    rectangles.push(
      face('pergola ' + i, [1.52 + i * 0.7, 3.84, -2.42], [0.1, 0, 0], [0, 0, -1.31], [0.31, 0.13, 0.082]),
    );
  return {
    transport: 'mixed',
    rectangles,
    roundedBoxes: [sphere('lagoon orb', 0.16, 0.69, -1.89, 0.56)],
    solids: arches,
    media: [],
    lampRGB: [0, 0, 0],
    lightPosition: [-3.55, 5.65, 2.4],
  };
}

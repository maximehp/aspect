// Java resource-pack element models, in the model's own right-handed axes.
// Corners of each face run top-left, bottom-left, bottom-right, top-right.
import { unzipSync, strFromU8 } from '../../node_modules/fflate/esm/browser.js';
import { readImage } from './image.js';
const faces = {
  down: [1, 0, 4, 5],
  up: [2, 3, 7, 6],
  north: [6, 4, 0, 2],
  south: [3, 1, 5, 7],
  west: [2, 0, 1, 3],
  east: [7, 5, 4, 6],
};
const id = (name) => (name.includes(':') ? name : 'minecraft:' + name);
function path(name, kind, ext) {
  const [ns, key] = id(name).split(':');
  if (!/^[a-z0-9_.-]+$/.test(ns) || !/^[-a-z0-9_./]+$/.test(key) || key.split('/').includes('..'))
    throw Error('Invalid resource name: ' + name);
  return 'assets/' + ns + '/' + kind + '/' + key + ext;
}
function cube(name) {
  if (name === 'minecraft:block/block') return {};
  const slots = {
    cube_bottom_top: ['bottom', 'top', 'side', 'side', 'side', 'side'],
    cube_all: Array(6).fill('all'),
    cube: ['down', 'up', 'north', 'south', 'west', 'east'],
    cube_column: ['end', 'end', 'side', 'side', 'side', 'side'],
  };
  const template = name.replace('minecraft:block/', '');
  if (!Object.hasOwn(slots, template) || !name.startsWith('minecraft:block/')) return null;
  const keys = slots[template];
  return {
    elements: [
      {
        from: [0, 0, 0],
        to: [16, 16, 16],
        faces: Object.fromEntries(Object.keys(faces).map((f, i) => [f, { texture: '#' + keys[i] }])),
      },
    ],
  };
}
function faceUV(face, [x, y, z], [X, Y, Z]) {
  return {
    down: [x, 16 - Z, X, 16 - z],
    up: [x, z, X, Z],
    north: [16 - X, 16 - Y, 16 - x, 16 - y],
    south: [x, 16 - Y, X, 16 - y],
    west: [z, 16 - Y, Z, 16 - y],
    east: [16 - Z, 16 - Y, 16 - z, 16 - y],
  }[face];
}
function rotate(p, rule) {
  if (!rule) return p;
  const axis = 'xyz'.indexOf(rule.axis);
  if (axis < 0 || !Number.isFinite(rule.angle) || rule.origin?.length !== 3)
    throw Error('Invalid block element rotation.');
  const a = (axis + 1) % 3,
    b = (axis + 2) % 3,
    t = (rule.angle * Math.PI) / 180,
    c = Math.cos(t),
    s = Math.sin(t),
    q = p.map((v, k) => v - rule.origin[k]);
  const scale = rule.rescale ? 1 / Math.cos(Math.abs(t)) : 1;
  const x = q[a],
    y = q[b];
  q[a] = (c * x - s * y) * scale;
  q[b] = (s * x + c * y) * scale;
  return q.map((v, k) => v + rule.origin[k]);
}
export async function openPack(file) {
  const packed = new Uint8Array(await file.arrayBuffer());
  const paths = new Map();
  // Index image paths now. Inflate only the PNGs used by the chosen block.
  const definitions = unzipSync(packed, {
    filter(entry) {
      const match = entry.name.match(
        /^(?:[^/]+\/)?(assets\/[^/]+\/(?:models\/block\/.+\.json|textures\/.+\.png(?:\.mcmeta)?))$/,
      );
      if (!match) return false;
      const key = match[1];
      if (paths.has(key)) throw Error('Ambiguous asset path: ' + key);
      paths.set(key, entry.name);
      return key.endsWith('.json');
    },
  });
  const models = new Map();
  for (const [name, bytes] of Object.entries(definitions)) {
    const match = name.match(/(?:^|\/)assets\/([^/]+)\/models\/(block\/.+)\.json$/);
    models.set(match[1] + ':' + match[2], JSON.parse(strFromU8(bytes)));
  }
  if (!models.size)
    throw Error('The ZIP contains no Java block models under assets/<namespace>/models/block/.');
  const parents = new Set([...models.values()].filter((m) => m.parent).map((m) => id(m.parent)));
  const entries = [...models.keys()].sort(
    (a, b) => Number(parents.has(a)) - Number(parents.has(b)) || a.localeCompare(b),
  );
  const imageCache = new Map();
  function resolve(name, seen = new Set()) {
    if (seen.has(name)) throw Error('Block parent cycle at ' + name);
    seen.add(name);
    const model = models.get(name) ?? cube(name);
    if (!model) throw Error('Missing block parent: ' + name);
    const parent = model.parent ? resolve(id(model.parent), seen) : {};
    return {
      elements: model.elements ?? parent.elements,
      textures: { ...parent.textures, ...model.textures },
    };
  }
  async function snapshot(choice = 0) {
    const model = resolve(entries[Math.max(0, choice)]),
      triangles = [],
      materials = [],
      textures = [],
      indices = new Map();
    if (!model.elements?.length) throw Error('No cuboid elements in the selected block.');
    async function material(ref) {
      if (typeof ref !== 'string') throw Error('A block face is missing its texture.');
      const chain = new Set();
      while (ref?.startsWith('#')) {
        if (chain.has(ref)) throw Error('Texture alias cycle at ' + ref);
        chain.add(ref);
        const next = model.textures[ref.slice(1)];
        if (!next) throw Error('Missing texture alias: ' + ref);
        ref = next;
      }
      const key = path(ref, 'textures', '.png');
      if (indices.has(key)) return indices.get(key);
      const archivePath = paths.get(key);
      if (!archivePath) throw Error('Missing pack texture: ' + key);
      if (paths.has(key + '.mcmeta'))
        throw Error('Animated or metadata-controlled block textures require another adapter.');
      if (!imageCache.has(key)) {
        const bytes = unzipSync(packed, { filter: (entry) => entry.name === archivePath })[archivePath];
        const bitmap = await createImageBitmap(new Blob([bytes], { type: 'image/png' }));
        try {
          imageCache.set(key, readImage(bitmap));
        } finally {
          bitmap.close();
        }
      }
      const image = imageCache.get(key);
      if (image.pixels.some((v, i) => i % 4 === 3 && v !== 255))
        throw Error('This block uses cutout or transparent pixels.');
      const map = textures.push(image) - 1,
        index = materials.push({ rgb: [1, 1, 1], map, wrapS: 0, wrapT: 0, linear: false }) - 1;
      indices.set(key, index);
      return index;
    }
    for (const el of model.elements) {
      if (![el.from, el.to].every((v) => Array.isArray(v) && v.length === 3 && v.every(Number.isFinite)))
        throw Error('Invalid block element bounds.');
      const positions = Array.from({ length: 8 }, (_, i) =>
        rotate(
          [0, 1, 2].map((k) => (i & (4 >> k) ? el.to : el.from)[k]),
          el.rotation,
        ).map((x) => x / 16),
      );
      for (const [dir, f] of Object.entries(el.faces ?? {})) {
        if (!faces[dir]) throw Error('Unknown block face ' + dir);
        if (f.tintindex >= 0) throw Error('This block needs a biome or item tint.');
        const rect = f.uv ?? faceUV(dir, el.from, el.to),
          turn = f.rotation ?? 0;
        if (rect.length !== 4 || !rect.every(Number.isFinite) || ![0, 90, 180, 270].includes(turn))
          throw Error('Invalid block face UV mapping.');
        const [u, v, U, V] = rect.map((x) => x / 16),
          corners = [
            [u, v],
            [u, V],
            [U, V],
            [U, v],
          ],
          mat = await material(f.texture);
        for (const face of [
          [0, 1, 2],
          [0, 2, 3],
        ]) {
          const [a, b, c] = face.map((k) => positions[faces[dir][k]]);
          triangles.push({ a, b, c, mat, uv: face.map((k) => corners[(k + turn / 90) % 4]) });
        }
      }
    }
    return { triangles, materials, textures };
  }
  return {
    name: file.name,
    format: 'Minecraft Java block model',
    entries,
    notes: ['Isolated, opaque block faces.'],
    snapshot,
    close() {
      imageCache.clear();
    },
  };
}

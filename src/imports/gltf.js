import {
  AnimationMixer,
  ClampToEdgeWrapping,
  LoadingManager,
  LoopOnce,
  Matrix4,
  MirroredRepeatWrapping,
  NearestFilter,
  Vector2,
  Vector3,
} from 'three';
import { GLTFLoader } from 'three/addons/loaders/GLTFLoader.js';

import { readImage } from './image.js';
import { meshBounds } from '../mesh/stage.js';

function sidecar(uri, root, files) {
  const name = decodeURIComponent(uri).replaceAll('\\', '/');
  if (/^(?:[a-z][\w+.-]*:|\/)/i.test(name)) throw Error('Select the referenced file locally: ' + name);
  const localFiles = files.filter((f) => f.webkitRelativePath);
  const base = 'https://selected.invalid/';
  const resolved = new URL(uri, new URL(root.webkitRelativePath || root.name, base));
  const path = decodeURIComponent(resolved.pathname.slice(1));
  const candidates = localFiles.length
    ? localFiles.filter((f) => f.webkitRelativePath === path)
    : files.filter((f) => f.name === name.split('/').at(-1));
  if (candidates.length !== 1)
    throw Error((candidates.length ? 'Ambiguous companion file: ' : 'Missing companion file: ') + name);
  return candidates[0];
}
export async function openGLTF(root, files) {
  const bytes = await root.arrayBuffer(),
    view = new DataView(bytes);
  const binary = bytes.byteLength >= 20 && view.getUint32(0, true) === 0x46546c67;
  if (
    binary &&
    (view.getUint32(4, true) !== 2 ||
      view.getUint32(8, true) !== bytes.byteLength ||
      view.getUint32(16, true) !== 0x4e4f534a)
  )
    throw Error('Invalid GLB 2.0 header.');
  const json = JSON.parse(
    new TextDecoder().decode(binary ? new Uint8Array(bytes, 20, view.getUint32(12, true)) : bytes),
  );
  if (json.asset?.version !== '2.0') throw Error('This importer reads glTF 2.0.');
  const required = new Set(['KHR_mesh_quantization', 'KHR_texture_transform', 'EXT_mesh_gpu_instancing']);
  for (const ext of json.extensionsRequired ?? [])
    if (!required.has(ext)) throw Error('Unsupported required glTF extension: ' + ext);
  for (const mesh of json.meshes ?? [])
    for (const primitive of mesh.primitives)
      if ('JOINTS_1' in primitive.attributes)
        throw Error('Skinning with more than four influences per vertex requires another adapter.');
  const urls = new Map(),
    failures = [],
    manager = new LoadingManager();
  try {
    for (const { uri } of [...(json.buffers ?? []), ...(json.images ?? [])]) {
      if (uri && !uri.startsWith('data:') && !urls.has(uri))
        urls.set(uri, URL.createObjectURL(sidecar(uri, root, files)));
    }
    manager.setURLModifier((uri) => {
      if (uri.startsWith('data:') || uri.startsWith('blob:')) return uri;
      if (!urls.has(uri)) throw Error('Missing local resource: ' + uri);
      return urls.get(uri);
    });
    manager.onError = (uri) => failures.push(uri);
    const gltf = await new GLTFLoader(manager).parseAsync(bytes, '');
    if (failures.length) throw Error('Could not decode a referenced buffer or image.');
    const scene = gltf.scene,
      clips = gltf.animations,
      mixer = new AnimationMixer(scene);
    const materials = [],
      textures = [],
      mats = new Map(),
      images = new Map(),
      notes = new Set();
    notes.add('Matte base colour and geometric face normals.');
    if ((json.cameras?.length ?? 0) || json.extensions?.KHR_lights_punctual)
      notes.add('Preview uses the exhibit camera and lighting.');
    function materialIndex(material) {
      if (mats.has(material)) return mats.get(material);
      if (material.transparent || material.alphaTest > 0)
        throw Error('This matte importer requires opaque materials: ' + material.name);
      const mat = { rgb: material.color.toArray() },
        map = material.map;
      const definition = json.materials?.[gltf.parser.associations.get(material)?.materials];
      if (definition?.pbrMetallicRoughness?.baseColorTexture && !map)
        throw Error('Could not decode the base-colour texture for ' + material.name);
      if (map) {
        if (!map.image) throw Error('Missing base-colour image for ' + material.name);
        if (!images.has(map.image)) {
          const image = readImage(map.image);
          if (image.pixels.some((v, i) => i % 4 === 3 && v !== 255))
            throw Error('This base-colour image contains nonopaque texels: ' + material.name);
          images.set(map.image, textures.length);
          textures.push(image);
        }
        mat.map = images.get(map.image);
        const wrap = (v) => (v === ClampToEdgeWrapping ? 1 : v === MirroredRepeatWrapping ? 2 : 0);
        mat.wrapS = wrap(map.wrapS);
        mat.wrapT = wrap(map.wrapT);
        mat.linear = map.magFilter !== NearestFilter;
      }
      const id = materials.push(mat) - 1;
      mats.set(material, id);
      return id;
    }
    function sample(choice, time) {
      mixer.stopAllAction();
      if (choice >= 0) {
        const clip = clips[choice],
          action = mixer.clipAction(clip);
        action.reset().setLoop(LoopOnce, 1);
        action.clampWhenFinished = true;
        action.play();
        mixer.setTime(Math.min(clip.duration, Math.max(0, time)));
      }
      scene.updateMatrixWorld(true);
      const triangles = [];
      scene.traverseVisible((mesh) => {
        if (mesh.isLine || mesh.isPoints) throw Error('This importer requires triangle surfaces.');
        if (!mesh.isMesh) return;
        const g = mesh.geometry,
          positions = g.attributes.position,
          colors = g.attributes.color,
          index = g.index;
        const count = index?.count ?? positions.count;
        const groups = Array.isArray(mesh.material) ? g.groups : [{ start: 0, count, materialIndex: 0 }];
        for (let instance = 0; instance < (mesh.isInstancedMesh ? mesh.count : 1); instance++) {
          const world = mesh.matrixWorld.clone();
          if (mesh.isInstancedMesh) {
            const m = new Matrix4();
            mesh.getMatrixAt(instance, m);
            world.multiply(m);
          }
          const mirrored = world.determinant() < 0;
          const transformed = Array.from({ length: positions.count }, (_, i) =>
            mesh.getVertexPosition(i, new Vector3()).applyMatrix4(world).toArray(),
          );
          for (const group of groups) {
            const material = Array.isArray(mesh.material)
                ? mesh.material[group.materialIndex]
                : mesh.material,
              mat = materialIndex(material);
            const map = material.map,
              uv = map ? g.getAttribute(map.channel ? 'uv' + map.channel : 'uv') : null;
            if (map && !uv) throw Error('Missing UV coordinates for ' + material.name);
            map?.updateMatrix();
            for (let j = group.start; j < group.start + group.count; j += 3) {
              const ids = [0, 1, 2].map((k) => (index ? index.getX(j + k) : j + k));
              if (ids.some((i) => !Number.isInteger(i) || i < 0 || i >= positions.count))
                throw Error('Invalid triangle index.');
              if (mirrored) [ids[1], ids[2]] = [ids[2], ids[1]];
              const [a, b, c] = ids.map((i) => transformed[i]),
                t = { a, b, c, mat };
              if (uv)
                t.uv = ids.map((i) =>
                  new Vector2().fromBufferAttribute(uv, i).applyMatrix3(map.matrix).toArray(),
                );
              if (colors) t.colors = ids.map((i) => [colors.getX(i), colors.getY(i), colors.getZ(i)]);
              if (mesh.instanceColor) {
                const tint = [
                  mesh.instanceColor.getX(instance),
                  mesh.instanceColor.getY(instance),
                  mesh.instanceColor.getZ(instance),
                ];
                t.colors = (
                  t.colors ?? [
                    [1, 1, 1],
                    [1, 1, 1],
                    [1, 1, 1],
                  ]
                ).map((rgb) => rgb.map((v, k) => v * tint[k]));
              }
              triangles.push(t);
            }
          }
        }
      });
      return { triangles, materials, textures };
    }
    let restBounds;
    function snapshot(choice = -1, time = 0) {
      if (choice < 0) {
        const mesh = sample(-1, 0);
        restBounds ??= meshBounds(mesh.triangles);
        return { ...mesh, restBounds };
      }
      restBounds ??= meshBounds(sample(-1, 0).triangles);
      return { ...sample(choice, time), restBounds };
    }
    return {
      name: root.name,
      format: binary ? 'GLB 2.0' : 'glTF 2.0',
      notes: [...notes],
      clips: clips.map((c) => ({ name: c.name, duration: c.duration })),
      snapshot,
      close() {
        mixer.stopAllAction();
        mixer.uncacheRoot(scene);
        for (const img of images.keys()) img.close?.();
      },
    };
  } finally {
    for (const url of urls.values()) URL.revokeObjectURL(url);
  }
}

import { prepareMesh } from './field.js';
import { stageMesh } from './stage.js';
self.onmessage = async ({ data }) => {
  try {
    const asset = stageMesh(data),
      { vertices, geometry, tree, lighting, stats } = prepareMesh(asset);
    const parts = [
      vertices,
      tree,
      geometry,
      new TextEncoder().encode(
        JSON.stringify([lighting, asset.materials, asset.textures.map((t) => [t.width, t.height])]),
      ),
      ...asset.textures.map((t) => t.pixels),
    ];
    const hashes = await Promise.all(
      parts.map(async (part) => Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256', part)))),
    );
    const key = Array.from(
      new Uint8Array(await crypto.subtle.digest('SHA-256', new Uint8Array(hashes.flat()))),
      (n) => n.toString(16).padStart(2, '0'),
    ).join('');
    self.postMessage(
      {
        key,
        vertices,
        geometry,
        tree,
        lighting,
        stats,
        materials: asset.materials,
        textures: asset.textures,
        sourceBounds: asset.sourceBounds,
        scale: asset.scale,
      },
      [vertices.buffer, geometry.buffer, tree.buffer, ...asset.textures.map((t) => t.pixels.buffer)],
    );
  } catch (error) {
    self.postMessage({ error: error.message });
  }
};

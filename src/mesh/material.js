// RGB reflectance in linear light. UV coordinates use the image's top-left origin.
const linear = Float64Array.from({ length: 256 }, (_, i) => {
  const s = i / 255;
  return s <= 0.04045 ? s / 12.92 : ((s + 0.055) / 1.055) ** 2.4;
});
function wrap(i, n, mode) {
  if (mode === 1) return Math.min(n - 1, Math.max(0, i));
  const size = mode === 2 ? 2 * n : n;
  const x = ((i % size) + size) % size;
  return x < n ? x : size - 1 - x;
}
export function textureRGB(image, uv, mat) {
  const { width: w, height: h, pixels } = image;
  const x = uv[0] * w - 0.5,
    y = uv[1] * h - 0.5;
  const at = (i, j, k) => linear[pixels[4 * (wrap(j, h, mat.wrapT) * w + wrap(i, w, mat.wrapS)) + k]];
  if (!mat.linear) return [0, 1, 2].map((k) => at(Math.floor(x + 0.5), Math.floor(y + 0.5), k));
  const i = Math.floor(x),
    j = Math.floor(y),
    u = x - i,
    v = y - j;
  return [0, 1, 2].map(
    (k) =>
      (1 - v) * ((1 - u) * at(i, j, k) + u * at(i + 1, j, k)) +
      v * ((1 - u) * at(i, j + 1, k) + u * at(i + 1, j + 1, k)),
  );
}
export function reflectance(asset, t, bary) {
  const mat = asset.materials[t.mat],
    mix = (attribute, k) => attribute.reduce((s, p, i) => s + p[k] * bary[i], 0);
  const base = mat.rgb.map((v, k) => v * (t.colors ? mix(t.colors, k) : 1));
  if (mat.map == null) return base;
  const sample = textureRGB(asset.textures[mat.map], [mix(t.uv, 0), mix(t.uv, 1)], mat);
  return base.map((v, k) => v * sample[k]);
}

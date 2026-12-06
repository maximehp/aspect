export function readImage(image) {
  const canvas = new OffscreenCanvas(image.width, image.height),
    ctx = canvas.getContext('2d', { willReadFrequently: true });
  ctx.drawImage(image, 0, 0);
  const pixels = new Uint8Array(ctx.getImageData(0, 0, canvas.width, canvas.height).data.buffer);
  return { width: canvas.width, height: canvas.height, pixels };
}

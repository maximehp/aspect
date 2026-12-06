export function viewBytes(room, camera, width, height, x = 0, y = 0) {
  const { yaw, pitch, fov, position } = camera,
    c = Math.cos(yaw),
    s = Math.sin(yaw),
    v = Math.cos(pitch),
    t = Math.sin(pitch),
    step = (2 * Math.tan(fov / 2)) / height;
  const vectors = [
    position,
    [s * v, t, -c * v],
    [c * step, 0, s * step],
    [-s * t * step, v * step, c * t * step],
    room.lightPosition,
    room.lampRGB,
  ];
  const data = new ArrayBuffer(176),
    f = new Float32Array(data),
    u = new Uint32Array(data);
  vectors.forEach((row, i) => f.set(row, 4 * i));
  u.set([width, height, x, y], 24);
  vectors.slice(0, 4).forEach((row, i) =>
    f.set(
      row.map((q) => q - Math.fround(q)),
      28 + 4 * i,
    ),
  );
  return new Uint8Array(data);
}

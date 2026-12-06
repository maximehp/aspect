// Retain the whole already integrated volume. For each obstacle, keep
// the largest part of the receiving aperture sharing one supporting
// half-space with that volume. A segment from an interior volume point
// stays strictly in this half-space up to its endpoint. Choosing a single
// rectangle loses support but never adds overlapping histories.
const axes = [0, 1, 2];
export function volumeExitStop(gas, d, stop, obstacles, work) {
  const k = d.axis;
  if (d.sign > 0 ? gas[k][0] < stop[k][1] : gas[k][1] > stop[k][0]) return;
  const uv = axes.filter((j) => j !== k);
  if (!uv.every((j) => stop[j][0] < stop[j][1])) return;
  let out = stop;
  for (const o of obstacles) {
    if (o.receiver === d.receiver) continue;
    if (work) work.exitTests++;
    if (
      axes.some((j) => Math.max(gas[j][1], out[j][1]) <= o[j][0] || Math.min(gas[j][0], out[j][0]) >= o[j][1])
    )
      continue;
    let winner,
      largest = 0;
    for (const j of uv) {
      for (const e of [0, 1]) {
        const edge = o[j][1 - e];
        if (e ? gas[j][1] > edge : gas[j][0] < edge) continue;
        const q = out[j].slice();
        q[e] = e ? Math.min(q[e], edge) : Math.max(q[e], edge);
        const fraction = (q[1] - q[0]) / (out[j][1] - out[j][0]);
        if (fraction > largest) {
          winner = out.slice();
          winner[j] = q;
          largest = fraction;
        }
      }
    }
    if (!winner) return;
    out = winner;
  }
  return out;
}

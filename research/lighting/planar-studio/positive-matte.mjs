// Publish the collectively solved polynomial in its nonnegative Bernstein
// basis. The difference made by dropping a negative round-off residual is
// bounded everywhere on the chart by its largest negative control.
const transform = [
  [[1]],
  [
    [1, -1],
    [1, 1],
  ],
  [
    [1, -1, 1],
    [1, 0, -3],
    [1, 1, 1],
  ],
];
export function positiveMatte(packet) {
  if (packet.kind === 'positive-bernstein-matte') return packet;
  const coeff = new Array(packet.coeff.length),
    source = packet.coeff;
  let roundedControls = 0,
    largestCorrection = 0;
  for (const c of packet.charts) {
    if (c.dead) continue;
    const M = transform[c.degree];
    if (!M || c.cornerParent !== undefined || c.overlapId !== undefined)
      throw Error('Unsupported Bernstein chart');
    for (let i = 0; i < M.length; i++)
      for (let j = 0; j < M.length; j++)
        for (let k = 0; k < 3; k++) {
          let sum = 0;
          for (let a = 0; a < M.length; a++)
            for (let b = 0; b < M.length; b++)
              sum += M[i][a] * M[j][b] * source[3 * (c.off + a * M.length + b) + k];
          if (!Number.isFinite(sum) || sum < -1e-12)
            throw Error('Solved control violates Bernstein nonnegativity');
          if (sum < 0) {
            roundedControls++;
            largestCorrection = Math.max(largestCorrection, -sum);
          }
          coeff[3 * (c.off + i * M.length + j) + k] = Math.max(0, sum);
        }
  }
  if (coeff.includes(undefined)) throw Error('Unpublished modal coordinate');
  return {
    ...packet,
    kind: 'positive-bernstein-matte',
    coeff,
    stats: { ...packet.stats, roundedControls, largestCorrection },
  };
}

export function bernsteinTerms(degree, u, v) {
  function weights(x) {
    const a = 0.5 * (1 - x),
      b = 0.5 * (1 + x);
    return degree === 2 ? [a * a, 2 * a * b, b * b] : degree === 1 ? [a, b] : [1];
  }
  const a = weights(u),
    b = weights(v);
  return a.flatMap((x) => b.map((y) => x * y));
}

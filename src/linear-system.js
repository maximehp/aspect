// Row-scaled pivoted LU. Retain the permutation and scaling for new right-hand sides.
export function factorSystem(rows) {
  const n = rows.length,
    order = Array.from({ length: n }, (_, i) => i),
    scales = [];
  const lu = rows.map((row) => {
    const norm = row.reduce((m, x) => Math.max(m, Math.abs(x)), 0);
    if (!(norm > 0 && Number.isFinite(norm))) throw RangeError('Unconstrained material equation.');
    scales.push(norm);
    return Float64Array.from(row, (v) => v / norm);
  });
  for (let i = 0; i < n; i++) {
    let pivot = i;
    for (let j = i + 1; j < n; j++) if (Math.abs(lu[j][i]) > Math.abs(lu[pivot][i])) pivot = j;
    if (Math.abs(lu[pivot][i]) <= 32 * n * Number.EPSILON)
      throw RangeError('Material equations are singular at the available precision.');
    [lu[i], lu[pivot]] = [lu[pivot], lu[i]];
    [order[i], order[pivot]] = [order[pivot], order[i]];
    for (let j = i + 1; j < n; j++) {
      const factor = lu[j][i] / lu[i][i];
      lu[j][i] = factor;
      if (factor) for (let k = i + 1; k < n; k++) lu[j][k] -= factor * lu[i][k];
    }
  }
  return (rhs) => {
    const x = Float64Array.from(order, (i) => rhs[i] / scales[i]);
    for (let i = 0; i < n; i++) for (let j = 0; j < i; j++) x[i] -= lu[i][j] * x[j];
    for (let i = n - 1; i >= 0; i--) {
      for (let j = i + 1; j < n; j++) x[i] -= lu[i][j] * x[j];
      x[i] /= lu[i][i];
      if (!Number.isFinite(x[i])) throw RangeError('Nonfinite material solution.');
    }
    return x;
  };
}

export function solve(rows, rhs) {
  return factorSystem(rows)(rhs);
}

// Independent tensor quadrature for verification of closed region primitives.
export function gauss(N) {
  return Array.from({ length: N }, (_, i) => {
    let x = Math.cos((Math.PI * (i + 0.75)) / (N + 0.5)),
      dp;
    for (let t = 0; t < 8; t++) {
      let a = 1,
        b = x;
      for (let j = 2; j <= N; j++) [a, b] = [b, ((2 * j - 1) * x * b - (j - 1) * a) / j];
      dp = (N * (a - x * b)) / (1 - x * x);
      x -= b / dp;
    }
    return [x, 1 / ((1 - x * x) * dp * dp)];
  });
}

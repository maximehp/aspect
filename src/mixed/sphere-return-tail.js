// Upper bound on the diffuse collection of every internal exit after K,
// per unit exterior incident radiance and receiver reflectance. The observer
// is outside a homogeneous, non-scattering dielectric ball in unit index.
// azimuthFraction must enclose the angular support at every impact radius.
export function prepareSphereReturnTail(ball, minimumDistance, azimuthFraction = 1, maximumCosine = 1) {
  const n = ball.m.ior,
    r = ball.radius,
    sigma = ball.region.sigma;
  if (
    !(
      Number.isFinite(n) &&
      n >= 1 &&
      Number.isFinite(r) &&
      r > 0 &&
      Number.isFinite(minimumDistance) &&
      minimumDistance >= r &&
      azimuthFraction >= 0 &&
      azimuthFraction <= 1 &&
      maximumCosine >= 0 &&
      maximumCosine <= 1
    ) ||
    sigma.length !== 3 ||
    !sigma.every((v) => Number.isFinite(v) && v >= 0) ||
    ball.region.scattering?.some((v) => v !== 0)
  )
    throw new RangeError('Unsupported dielectric return domain.');
  const q = r / minimumDistance,
    rim = Math.sqrt((1 - q) * (1 + q));
  const angular = 2 * azimuthFraction * maximumCosine;
  const cap = Math.min(1, (angular * q * q) / (1 + rim));
  const criticalCosine = Math.sqrt((n - 1) * (n + 1)) / n;
  const depth = sigma.map((s) => 2 * r * s * criticalCosine);
  const normalTransmission = (4 * n) / (1 + n) ** 2;
  const brewsterCosine = 1 / Math.hypot(1, n);
  return (K) => {
    if (!Number.isSafeInteger(K) || K < 0) throw new RangeError('Expected a nonnegative retained order.');
    if (n === 1 && K > 0) return [0, 0, 0];
    if (K === 0 || n === 1) return depth.map((d) => cap * Math.exp(-d));
    const split = Math.min(brewsterCosine, 1 / Math.sqrt(K));
    const ct = Math.hypot(criticalCosine, split / n);
    // For either polarization T(c)/c decreases: in 4n/[ct*(c/ct+n)²]
    // and 4n/[ct*(n*c/ct+1)²], both ct and c/ct are increasing.
    // Thus m*c is a lower bound for T on the grazing interval.
    const m = 2 * n * ct * (1 / (split + n * ct) ** 2 + 1 / (n * split + ct) ** 2);
    // The s reflectance decreases with c. The p reflectance reaches its
    // minimum at Brewster, so its maximum is attained at an endpoint.
    const rs = ((split - n * ct) / (split + n * ct)) ** 2;
    const rp = ((n * split - ct) / (n * split + ct)) ** 2;
    const highR = (rs + Math.max(rp, 1 - normalTransmission)) / 2;
    const peak = 1 / (K + 1),
      v = 1 - peak;
    const vK = Math.exp(-K * Math.log1p(1 / K)),
      peakReturn = peak * vK;
    const highReflectance = Math.min(highR, v);
    const high = (1 - highReflectance) * highReflectance ** K;
    // T(1-T)^K peaks at T=peak and then decreases. On c >= peak/m,
    // substitute x=m*c to integrate x(1-x)^K. Extending to x=1 gives
    // a positive upper bound. The shifted beta integrals avoid cancellation.
    const tail = (vK * v) / (K + 1);
    const first = tail * (peak + v / (K + 2));
    const second = tail * (peak * peak + (2 * peak * v) / (K + 2) + (2 * v * v) / ((K + 2) * (K + 3)));
    const lowFlat = (peakReturn * peak + first) / m;
    const lowRadial = ((peakReturn * peak * peak) / 2 + second) / (m * m);
    // Projected impact density is bounded by q²*c/rim and also by q.
    const fromRim =
      rim > 0 ? ((angular * q * q) / rim) * (lowRadial + ((1 - split * split) * high) / 2) : Infinity;
    const fromCenter = angular * q * (lowFlat + (1 - split) * high);
    const pointwise = cap * peakReturn;
    const mass = Math.min(fromRim, fromCenter, pointwise);
    return depth.map((d) => mass * Math.exp(-d * (K + 1)));
  };
}

// Translation changes only the first three powers of signed donor depth.
// Integrate the actual rational slit law once per physical interval and
// translate the eight bounded moments to any receiving plane.
import { interval as I, add, mul } from '../elementary-interval.js';
const binomial = [[1], [1, 1], [1, 2, 1], [1, 3, 3, 1]];
export function sharedSkyDepth(source, cache, work) {
  const signature = source.momentSignature?.(),
    resident = cache?.sky;
  const old = signature && cache?.priorSky?.get(signature);
  let intervals = signature && resident?.get(signature);
  if (!intervals) {
    intervals = new Map();
    if (signature) resident?.set(signature, intervals);
  }
  let primitive;
  const endpoints = new Map();
  function endpoint(x) {
    if (!endpoints.has(x)) {
      work.depthEndpoints++;
      endpoints.set(x, primitive.at(x));
    }
    return endpoints.get(x);
  }
  return (a, b, plane) => {
    const key = a + ',' + b;
    let law = intervals.get(key);
    if (law) work.repeatedDepthIntegrals++;
    else {
      law = old?.get(key);
      if (law) work.retainedDepthIntegrals++;
      else {
        primitive ??= source.depthPrimitive?.(work);
        if (primitive) {
          const A = endpoint(a),
            B = endpoint(b);
          if (A && B)
            law = {
              origin: primitive.origin,
              terms: 0,
              total: B.map((q, i) => add(q, [-A[i][1], -A[i][0]])),
            };
        }
        if (!law) {
          const origin = a + (b - a) / 2,
            integral = source.integral(a, b, I(origin));
          if (!integral) return;
          law = { origin, ...integral };
          work.depthFallbacks++;
          work.poleEvaluations += law.terms;
        }
        work.newDepthIntegrals++;
      }
      intervals.set(key, law);
    }
    const shift = add(I(law.origin), [-plane[1], -plane[0]]);
    const powers = [I(1), shift, mul(shift, shift)];
    powers.push(mul(powers[2], shift));
    const total = law.total.map((mass, i) => {
      const k = i % 4,
        first = i - k;
      let v = mass;
      for (let j = 0; j < k; j++)
        v = add(v, mul(I(binomial[k][j]), mul(powers[k - j], law.total[first + j])));
      return v;
    });
    work.translatedMoments += total.length;
    return { total, terms: law.terms };
  };
}

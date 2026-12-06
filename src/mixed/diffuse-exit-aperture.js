// Cosine-weighted power through a spherical cap from the illuminated side
// of a matte sheet. Both the cap and the emitting normal live on the sphere.
import { interval as I, add, mul, div, sqrt, angle, pi } from '../elementary-interval.js';
import { exact, crossQ, dotQ } from '../authored-scalar.js';
import { sheetChart } from '../sheet-geometry.js';
const zero = I(0),
  one = I(1),
  neg = (a) => [-a[1], -a[0]],
  sub = (a, b) => add(a, neg(b));
const clamp = (q) => [Math.max(0, Math.min(1, q[0])), Math.max(0, Math.min(1, q[1]))];
const dot = (a, b) => a.reduce((v, x, j) => add(v, mul(x, b[j])), zero);
// atan2(y,x) with y>=0. The other arguments are signed intervals.
function polar(y, x) {
  if (x[0] > 0) return angle(div(y, x));
  if (x[1] < 0) return sub(pi, angle(div(y, neg(x))));
  if (y[0] > 0) return sub(mul(I(0.5), pi), angle(div(x, y)));
  return [0, pi[1]];
}
function capAt(a, c) {
  if (c === 1) return zero;
  if (c === 0) return clamp(mul(I(0.5), add(one, I(a))));
  const ss = sub(one, mul(I(c), I(c))),
    s = sqrt(ss);
  if (a <= -s[1]) return zero;
  if (a >= s[1]) return clamp(mul(I(a), ss));
  const d = sqrt(sub(ss, mul(I(a), I(a))));
  const phi = polar(d, neg(mul(I(a), I(c)))),
    psi = polar(d, I(c));
  return clamp(div(add(sub(mul(mul(I(a), ss), phi), mul(I(c), d)), psi), pi));
}
export function cosineCap(cosine, cutoff) {
  if (
    !Number.isFinite(cutoff) ||
    Math.abs(cutoff) > 1 ||
    cosine?.length !== 2 ||
    !cosine.every(Number.isFinite) ||
    cosine[0] > cosine[1]
  )
    return;
  const a = Math.max(-1, Math.min(1, cosine[0])),
    b = Math.max(-1, Math.min(1, cosine[1]));
  if (cutoff < 0) return clamp(sub(one, cosineCap([-b, -a], -cutoff)));
  // Layer-cake of positive cosine consists of nested caps. Their overlap
  // with the requested cap increases as the distance between centres falls.
  return [capAt(a, cutoff)[0], capAt(b, cutoff)[1]];
}
export function diffuseExitAperture(beam, axis, cutoff) {
  if (
    axis?.length !== 3 ||
    !axis.every(Number.isFinite) ||
    !axis.some((v) => v !== 0) ||
    !Number.isFinite(cutoff) ||
    Math.abs(cutoff) > 1
  )
    return;
  const raw = axis.map(exact),
    norm = sqrt(I(dotQ(raw, raw)));
  if (!(norm[0] > 0) || !Number.isFinite(norm[1])) return;
  const v = raw.map((q) => div(I(q), norm));
  const d = [0, 1, 2].map((j) =>
    j === beam.k ? I(beam.sign) : mul(I(beam.sign), beam.slopes[beam.uv.indexOf(j)]),
  );
  return (body) => {
    const m = body.material ?? { kind: 'diffuse', color: body.color };
    if (body.emission || m.kind !== 'diffuse') return;
    let mu = [-1, 1];
    if (body.axisU && body.axisV) {
      const chart = sheetChart(body),
        n = crossQ(chart.axisU, chart.axisV);
      const h = sqrt(I(dotQ(n, n)));
      if (h[0] > 0) {
        const normal = n.map((q) => div(I(q), h)),
          a = dot(normal, v),
          incident = dot(d, normal);
        mu = incident[1] < 0 ? a : incident[0] > 0 ? neg(a) : [-Math.max(-a[0], a[1]), Math.max(-a[0], a[1])];
      }
    }
    const fraction = cosineCap(mu, cutoff);
    return [0, 1].map((e) =>
      m.color.map((r) => (r && fraction[e] ? clamp(mul(I(r), I(fraction[e])))[e] : 0)),
    );
  };
}

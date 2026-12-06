// Integration along the common edge of perpendicular diffuse planes.
// Heights and widths use physical distances. Each kernel includes 1/pi.
import { interval as I, add, mul, div, sqrt, pi, angle, beerEnclosure } from '../elementary-interval.js';
const axes = [0, 1, 2];
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const square = (a) => mul(a, a);
const radius = (a, b) => sqrt(add(square(I(a)), square(I(b))));

// The marginal mass of a strip [l,u] observed from height h is
// h/2 (1/sqrt(l^2+h^2) - 1/sqrt(u^2+h^2)). Its free maximum is
// (1-r)/(2 sqrt(1+r+r^2)), r=(l/u)^(2/3).
export function stripMassUpper(depth, heights) {
  const l = Math.max(0, depth[0]),
    u = depth[1];
  if (u <= l || heights[1] <= 0) return 0;
  const x = Math.max(0, div(I(l), I(u))[0]),
    c = Math.cbrt(x);
  const lo = c ? Math.max(0, Math.min(c, div(I(x), square(I(c)))[0])) : 0;
  const r = square(I(lo));
  const free = div(sub(I(1), r), mul(I(2), sqrt(add(I(1), add(r, square(r))))))[1];
  const h0 = Math.max(0, heights[0]),
    h1 = heights[1];
  const first = l ? div(I(h1), radius(h1, l)) : I(1);
  const last = div(I(h0), radius(h0, u));
  return Math.max(0, Math.min(0.5, free, mul(I(0.5), sub(first, last))[1]));
}

// Given a flight's transverse radius s, its normalized edge-direction
// density is 2s^3/(pi*(s^2+z^2)^2). Convolution at radii s,t has
// transform (1+s|k|)(1+t|k|)exp(-(s+t)|k|). This primitive integrates
// it from zero to v*(s+t). mix = st/(s+t)^2.
export function edgeConvolutionPrimitive(v, mix) {
  const den = add(I(1), square(v));
  return div(add(angle(v), add(div(v, den), div(mul(I(2), mul(mix, v)), square(den)))), pi);
}

// The convolution is symmetric decreasing. A centred interval maximizes
// its intercepted mass. s+t >= hypot(gate-wall distance, q+h) and
// st/(s+t)^2 <= 1/4. Both bounds apply inside the same integral.
export function apertureDonationUpper(source, target) {
  const gate = source.gateGeometry;
  const a = source.axis,
    b = target.axis;
  if (!gate || a === b || b !== gate.axis) return;
  const z = 3 - a - b;
  const q = mul(I(source.sign), sub(gate.box[a], source.box[a]));
  const h = mul(I(source.sign), sub(target.box[a], source.box[a]));
  const x = mul(I(gate.sign), sub(source.box[b], gate.box[b]));
  const d = mul(I(target.sign), sub(source.box[b], target.box[b]));
  if (q[1] <= 0 || h[1] <= 0 || x[1] <= 0 || d[1] <= 0) return [0, 0, 0];
  const W = sub(target.box[b], gate.box[b]);
  const sep = Math.max(0, W[0], -W[1]);
  const S = radius(sep, Math.max(0, add(I(Math.max(0, q[0])), I(Math.max(0, h[0])))[0]));
  if (!(S[0] > 0)) return;
  const width = sub(I(gate.box[z][1]), I(gate.box[z][0]));
  const v = div(width, mul(I(2), I(S[0])));
  const axial = Math.min(1, mul(I(2), edgeConvolutionPrimitive(I(v[1]), I(0.25)))[1]);
  const outgoing = stripMassUpper(d, h);
  let normal = mul(I(stripMassUpper(q, x)), I(outgoing))[1];
  // Split the normal integral at the physical midplane. The two
  // marginals then share x+d=sep at every donor. This upper integrates
  // both sides analytically and never stores values at donor positions.
  if (gate.sign === -target.sign && sep > 0) {
    const w = mul(I(gate.sign), W);
    if (w[0] > 0) {
      const mid = mul(I(0.5), w);
      const near = [x[0], Math.min(x[1], mid[1])],
        far = [Math.max(x[0], mid[0]), x[1]];
      const bound = (r) => {
        if (r[0] >= r[1]) return I(0);
        const depth = sub(w, r);
        return mul(
          I(stripMassUpper(q, r)),
          I(stripMassUpper([Math.max(d[0], depth[0]), Math.min(d[1], depth[1])], h)),
        );
      };
      normal = Math.min(normal, add(bound(near), bound(far))[1]);
    }
  }
  const length = source.inAir && target.inAir && gate.inAir ? S[0] : 0;
  return gate.throughput.map((t, i) => {
    const beer = beerEnclosure(Math.max(0, mul(I(length), gate.sigma[i])[0]))[1];
    return mul(I(t), mul(I(target.color[i]), mul(I(beer), mul(I(normal), I(axial)))))[1];
  });
}

// In the sheared axial coordinate w=z-mx, the finite source projects a
// short interval of directions. The shear is a change of variable with
// unit Jacobian; its precise choice affects only the tightness.
export function projectedShutterSupport(gate, emitter, donor, blades, x) {
  const y = donor.normal,
    z = 3 - x - y,
    plane = donor.centre[y];
  const m = (emitter.centre[z][0] - gate.centre[z][0]) / (emitter.centre[x][0] - gate.centre[x][0]);
  if (!Number.isFinite(m)) return;
  const span = (a) => [Math.min(...a.map((v) => v[0])), Math.max(...a.map((v) => v[1]))];
  function project(p, requireBetween = true, shear = m) {
    const d = sub(p[y], emitter.box[y]);
    if (d[0] <= 0 && d[1] >= 0) return;
    const v = emitter.points.map((e) => {
      const dy = sub(p[y], e[y]),
        num = sub(plane, p[y]);
      const t = d[0] > 0 ? div(num, dy) : div([-num[1], -num[0]], [-dy[1], -dy[0]]);
      // The opaque point must lie between the donor and every emitter point.
      if (requireBetween && t[0] < 0) return;
      const dx = sub(p[x], e[x]),
        dz = sub(p[z], e[z]);
      return [add(p[x], mul(t, dx)), add(sub(p[z], mul(I(shear), p[x])), mul(t, sub(dz, mul(I(shear), dx))))];
    });
    if (!v.every(Boolean)) return;
    // For a fixed physical point this is linear-fractional in the two
    // source coordinates with denominator of fixed sign.
    return [span(v.map((r) => r[0])), span(v.map((r) => r[1]))];
  }
  const frame = gate.points.map((p) => project(p));
  if (!frame.every(Boolean)) return;
  const outer = [span(frame.map((v) => v[0])), span(frame.map((v) => v[1]))],
    dark = [];
  for (const blade of blades) {
    const rows = blade.coreRows().map((row) => row.map((p) => project(p)));
    if (rows.some((row) => !row.every(Boolean))) continue;
    // At each emitter point, the two ends of each axial row have the
    // same projected x. All four rows contain the common w interval.
    // Convexity of the projected opaque core fills the x interval.
    const l = Math.min(...rows.map((row) => row[0][0][1])),
      h = Math.max(...rows.map((row) => row[0][0][0]));
    const b = Math.max(...rows.map((row) => row[0][1][1])),
      t = Math.min(...rows.map((row) => row[1][1][0]));
    if (l < h && b < t)
      dark.push([
        [l, h],
        [b, t],
      ]);
  }
  const corner = (e, f) => axes.map((a) => I(gate.qbox[a][a === y ? e : a === z ? f : 0]));
  const gateRows = [0, 1].map((e) => [0, 1].map((f) => project(corner(e, f))));
  const common = [
    [Math.min(...gateRows.map((row) => row[0][0][1])), Math.max(...gateRows.map((row) => row[0][0][0]))],
    [Math.max(...gateRows.map((row) => row[0][1][1])), Math.min(...gateRows.map((row) => row[1][1][0]))],
  ];
  // An outer occluder cover needs no between-plane guarantee. A body
  // behind the donor can enlarge it without introducing positive light.
  function cover(body, world = false) {
    const bounds = body.box;
    const den = sub(bounds[y], emitter.box[y]);
    const fallback = world ? [outer[0], [-Infinity, Infinity]] : outer;
    if (den[0] <= 0 && den[1] >= 0) return fallback;
    const points =
      body.profile?.outerPoints() ??
      body.sh?.points ??
      [0, 1].flatMap((i) =>
        [0, 1].flatMap((j) => [0, 1].map((k) => [I(bounds[0][i]), I(bounds[1][j]), I(bounds[2][k])])),
      );
    const rows = points.map((p) => project(p, false, world ? 0 : m));
    return rows.every(Boolean) ? [span(rows.map((p) => p[0])), span(rows.map((p) => p[1]))] : fallback;
  }
  return { x, y, z, plane, gate, project, shear: m, outer, common, cover, dark };
}

export function shutterDonationFraction(source, target) {
  if (!source.shutterSupport || target.axis !== source.gateGeometry?.axis || source.axis === target.axis)
    return;
  const shadows = source.shutterSupport();
  if (!shadows) return;
  const { x, z, outer, dark } = shadows;
  const domain = source.box[x],
    range = [Math.max(domain[0], outer[0][0]), Math.min(domain[1], outer[0][1])];
  if (range[0] >= range[1]) return 0;
  const events = [
    ...new Set([
      range[0],
      range[1],
      ...dark.flatMap((row) => row[0]).filter((v) => v > range[0] && v < range[1]),
    ]),
  ].sort((a, b) => a - b);
  const heights = mul(I(source.sign), sub(target.box[source.axis], source.box[source.axis]));
  const maxWidth = sub(I(source.box[z][1]), I(source.box[z][0]))[1];
  let total = 0;
  for (let i = 1; i < events.length; i++) {
    const l = events[i - 1],
      r = events[i];
    const spans = dark
      .filter(([h]) => h[0] <= l && h[1] >= r)
      .map(([, w]) => w)
      .sort((a, b) => a[0] - b[0]);
    let cursor = outer[1][0],
      width = 0;
    for (const w of spans) {
      if (w[1] <= cursor || w[0] >= outer[1][1]) continue;
      if (w[0] > cursor) width = add(I(width), sub(I(w[0]), I(cursor)))[1];
      cursor = Math.max(cursor, w[1]);
    }
    if (cursor < outer[1][1]) width = add(I(width), sub(I(outer[1][1]), I(cursor)))[1];
    if (!width) continue;
    const d = mul(I(target.sign), sub([l, r], target.box[x]));
    const s = radius(Math.max(0, d[0]), Math.max(0, heights[0]));
    let axial = 1;
    if (s[0] > 0) {
      const v = div(I(Math.min(width, maxWidth)), mul(I(2), s))[1];
      axial = Math.min(1, mul(I(2), edgeConvolutionPrimitive(I(v), I(0)))[1]);
    }
    total = add(I(total), mul(I(axial), I(stripMassUpper(d, heights))))[1];
  }
  return Math.min(0.5, total);
}

// A physically clear neighbourhood of two perpendicular matte faces.
// Receiver coordinates enter only in the read of the prepared barrier.
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
import { clearBoxFlight } from './convex-flight-clearance.js';
const axes = [0, 1, 2],
  sub = (a, b) => add(a, [-b[1], -b[0]]);
export function diffuseContactCollar(domains, sources, obstacles) {
  const [A, B] = domains,
    z = 3 - A.axis - B.axis;
  // bind takes binary64 world points. Only use a common plane coordinate
  // when it belongs exactly to both finite material patches.
  if (domains.some((d) => d.innerBox[d.axis][0] !== d.innerBox[d.axis][1])) return;
  const edge = domains.map((d) => d.innerBox[d.axis][0]),
    gates = sources.flat().map((d) => d.gateGeometry);
  const lo = Math.max(...domains.map((d) => d.innerBox[z][0]), ...gates.map((g) => g.box[z][0]));
  const hi = Math.min(...domains.map((d) => d.innerBox[z][1]), ...gates.map((g) => g.box[z][1]));
  if (!(hi > lo)) return;
  let reach = Infinity;
  for (const [s, d] of domains.entries()) {
    const other = domains[1 - s],
      range = other.innerBox[d.axis],
      origin = edge[s];
    if (origin < range[0] || origin > range[1]) return;
    const extent = mul(I(d.sign), sub(I(range[d.sign > 0 ? 1 : 0]), I(origin)))[0];
    const aperture = Math.min(...gates.map((g) => mul(I(d.sign), sub(g.box[d.axis], I(origin)))[0]));
    reach = Math.min(reach, extent, aperture);
  }
  for (const o of obstacles) {
    if (o[z][1] < lo || o[z][0] > hi) continue;
    const gap = Math.max(
      ...domains.map((d, s) =>
        Math.max(0, sub(I(o[d.axis][0]), I(edge[s]))[0], sub(I(edge[s]), I(o[d.axis][1]))[0]),
      ),
    );
    reach = Math.min(reach, gap);
  }
  // Half the available transverse reach leaves strict clearance at the
  // first other object and keeps the near patch inside the aperture scale.
  const H = reach / 2;
  if (!(H > 0 && Number.isFinite(H))) return;
  const patches = domains.map((d, s) => {
    const other = domains[1 - s],
      patch = d.innerBox.map((r) => r.slice()),
      origin = edge[1 - s];
    patch[z] = [lo, hi];
    const end = add(I(origin), mul(I(other.sign), I(H)))[other.sign > 0 ? 1 : 0];
    patch[other.axis] = [Math.min(end, origin), Math.max(end, origin)];
    return patch;
  });
  if (!clearBoxFlight(...patches, obstacles)) return;
  const drives = sources.map((rows, s) => rows.map((d) => d.rebind(patches[s])?.bounds([1, 1, 1])));
  if (drives.flat().some((d) => !d)) return;
  // Over the infinite wedge, mass is 1/2. For p=1/2 the unnormalized
  // moment of the radial landing distance is c*sqrt(h), c=3*sqrt(2)/4.
  const c = mul(I(0.75), sqrt(I(2))),
    sigma = gates[0].sigma;
  const constants = axes.map((i) => {
    const rho = Math.max(A.color[i], B.color[i]),
      drift = mul(I(rho), c),
      den = sub(I(1), drift);
    const gain = domains.map((d) => mul(I(0.5), I(d.color[i]))),
      loop = div(I(1), sub(I(1), mul(...gain)));
    return {
      gain,
      loop,
      height: den[0] > 0 ? div(drift, den)[1] : Infinity,
      axial: den[0] > 0 ? div(drift, mul(den, sub(I(1), I(rho / 2))))[1] : Infinity,
      beer: den[0] > 0 ? div(mul(I(rho), mul(add(I(0.5), c), sqrt(sigma[i]))), den)[1] : Infinity,
      firstBeer: beerEnclosure(mul(sigma[i], mul(sqrt(I(2)), I(H)))[1])[0],
    };
  });
  function bind(spectra, global) {
    const drive = drives.map((rows, s) =>
      [0, 1].map((e) =>
        axes.map((i) =>
          rows.reduce((v, row, j) => {
            const power = (spectra[s][j] ?? sources[s][j].power)[i];
            return power && row[e][i] ? Math.max(0, add(I(v), mul(I(row[e][i]), I(power)))[e]) : v;
          }, 0),
        ),
      ),
    );
    const settled = domains.map((_, s) =>
      [0, 1].map((e) =>
        axes.map((i) => {
          const k = constants[i];
          return Math.max(0, mul(k.loop, add(I(drive[s][e][i]), mul(k.gain[s], I(drive[1 - s][e][i]))))[e]);
        }),
      ),
    );
    return (s, p, baseline) => {
      const other = domains[1 - s],
        h = mul(I(other.sign), sub(I(p[other.axis]), I(edge[1 - s])));
      const b = Math.min(sub(I(p[z]), I(lo))[0], sub(I(hi), I(p[z]))[0]);
      if (h[0] <= 0 || h[1] > H || b <= 0) return baseline;
      const hroot = sqrt(I(h[1])),
        rel = sqrt(div(I(h[1]), I(H))),
        along = sqrt(div(I(h[1]), I(b)));
      const R = Math.min(b, H);
      // The mass leaving a polar half-disc of radius R is at most 2h/(pi R).
      const first = Math.max(0, sub(I(0.5), div(mul(I(2), I(h[1])), mul(pi, I(R))))[0]);
      const out = baseline.map((row) => row.slice());
      for (const i of axes) {
        const k = constants[i],
          rho = domains[s].color[i];
        const one = mul(I(rho), mul(I(drive[1 - s][0][i]), mul(I(k.firstBeer), I(first))))[0];
        out[0][i] = Math.max(out[0][i], one);
        if (!Number.isFinite(k.height)) continue;
        const escape = Math.min(1, add(mul(I(k.height), rel), mul(I(k.axial), along))[1]);
        const loss = Math.min(1, add(I(escape), mul(I(k.beer), hroot))[1]);
        const low = mul(k.gain[s], I(settled[1 - s][0][i])),
          high = mul(k.gain[s], I(settled[1 - s][1][i]));
        const L = Math.max(...settled.map((row) => row[0][i])),
          M = Math.max(...global.map((row) => row[1][i]));
        out[0][i] = Math.max(out[0][i], sub(low, mul(I(L), I(loss)))[0]);
        out[1][i] = Math.min(out[1][i], add(high, mul(I(M), I(escape)))[1]);
      }
      return out;
    };
  }
  return { reach: H, along: [lo, hi], bind };
}

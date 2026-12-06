// Absolute calibration when the authenticated registration has a complete
// dark terminal roster and a certified straight, unchanged air prism.
// The previous final Jacobi step and the packed air controls both have
// uncertainty. Propagate this RHS radius separately from the solver defect.
const eps = Number.EPSILON;
const halfUlp = (x) => Math.max(2 ** -150, 2 ** (Math.floor(Math.log2(Math.abs(x))) - 24));
export function prismBalances(archive, prisms, balance, feedback, envelope) {
  const result = new Map(),
    field = archive.nominal,
    bound = feedback?.maximumWeight / feedback?.margin;
  if (!(bound >= 1 && Number.isFinite(bound)) || !prisms || !archive.receipt.packedNominalMedium)
    return result;
  const D = 2 + Math.hypot(...field.certificate.box.high.map((v, k) => v - field.certificate.box.low[k]));
  const known = field.g.regions.filter((r) => r.knownDirect);
  const cellsByRegion = new Map();
  let cells = 0;
  for (const r of known) {
    if (r.sigma.some((k) => !(k > 0 && D * k <= 2))) return result;
    const bounds = [];
    cellsByRegion.set(r.index, bounds);
    for (const t of r.tetra) {
      cells++;
      const scale = Math.max(...t.slopeScale);
      // Near-parallel clipping allows 2e-13 scale in height and
      // 1e-13 scale in slope. Include cancellation in z + slope*t.
      const slack = (2e-13 + 2 * D * 1e-13 + 128 * eps * (D + 1)) * scale;
      const partition = Math.max(...[0, 1, 2].map((k) => Math.abs(t.slopes.reduce((s, n) => s + n[k], 0))));
      if (!(slack < 0.01 && (partition + 128 * eps * scale) * 4 * D < 0.01)) return result;
      let control = 0,
        ulp = 0;
      for (const controls of [t.direct, t.curve])
        for (const rgb of controls)
          for (const v of rgb) {
            control = Math.max(control, Math.abs(v));
            ulp = Math.max(ulp, 2 * halfUlp(Math.fround(v)));
          }
      bounds.push({ low: t.low, high: t.high, control, ulp });
    }
  }
  const count = archive.receipt.sourceReceipt.samples;
  for (const prism of prisms.rows) {
    const i = prism.i,
      site = field.rows[i],
      eq = archive.equations[i];
    if (site.s?.m.kind !== 'diffuse' || !site.s.vertices || site.s.profile) continue;
    // The authenticated reverse ray meets the original opaque face before
    // any specular interface. Include every tetrahedron whose AABB meets
    // the padded straight prism, even if its face inequalities exclude it.
    const boxes = prism.entries.map(([, b]) => b);
    const low = site.p.map((x, k) => Math.min(x, ...boxes.map((b) => b.lo[k])) - 1e-6);
    const high = site.p.map((x, k) => Math.max(x, ...boxes.map((b) => b.hi[k])) + 1e-6);
    let control = 0,
      ulp = 0;
    for (const bounds of cellsByRegion.values())
      for (const b of bounds) {
        if (b.low.some((x, k) => x > high[k] || b.high[k] < low[k])) continue;
        control = Math.max(control, b.control);
        ulp = Math.max(ulp, b.ulp);
      }
    const radius = [0, 0, 0];
    for (let k = 0; k < 3; k++) {
      const own = field.values[3 * i + k];
      let abs = Math.abs(own),
        mass = 0;
      radius[k] = halfUlp(own);
      for (let j = 0; j < eq.indices.length; j++) {
        const id = eq.indices[j],
          v = field.values[3 * id + k],
          w = eq.weights[3 * j + k];
        // 1e-9 is the stopping tolerance of the commissioning solve.
        radius[k] += w * (halfUlp(v) + 1e-9);
        abs += w * (Math.abs(v) + halfUlp(v) + 1e-9);
        if (field.rows[id].r?.knownDirect) mass += w;
      }
      // On an accepted clipped interval |lambda_at_lo|, |delta lambda|
      // are <2 by the bounds above. For x<=2 the three exponential
      // moments in volumeChord have |first|,|second| <= 2*absorb.
      // Each signed edge mass is <=28*absorb, and the sum of the
      // four positive linear masses is >=.95*absorb. Thus 180 bounds
      // the absolute mass of all six edges AND all four affine terms.
      // With the tighter normalized simplex certificate, sum |lambda_i
      // lambda_j| <= (1+4*slack)^2/2. All six numerical moment errors
      // plus the four positive affine masses are then below 2*mass.
      const gamma = (32 * cells + 8 * count + 8 * eq.indices.length + 64) * eps;
      radius[k] +=
        abs * (4 * eq.indices.length + 8) * eps +
        (envelope ? 2 : 180) * mass * (ulp + 2 * gamma * (control + ulp)) +
        1e-260;
      radius[k] *= 1 + gamma;
    }
    if (
      radius.every(
        (v, k) => Number.isFinite(v) && v * bound <= (envelope ? 9.8e-7 : 1e-7) && balance[i][k] > v,
      )
    )
      result.set(i, { value: balance[i], radius });
  }
  return result;
}

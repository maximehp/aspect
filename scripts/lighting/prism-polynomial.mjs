// Express each quadratic edge as lambda_a times a linear function of
// lambda_b. Bound that function on the entire cone from the receiver to
// its terminal hulls. A shared nodal coefficient can then be integrated by
// the authenticated K column even when its individual chords are unknown.
export function restrictPrism(row, site, cells, tetra, envelope) {
  const centers = [],
    radii = [],
    vertices = [],
    occupied = [];
  const index = new Map(Array.from(row.indices, (id, j) => [id, j]));
  for (const ix of cells) {
    const { r, j, t } = tetra[ix],
      slack = envelope.local.get(r)[j],
      bounds = [];
    for (let a = 0; a < 4; a++) {
      const n = t.slopes[a],
        fn = (p) => n.reduce((s, v, k) => s + v * (p[k] - t.center[k]), Number(a === 0));
      let lo = fn(site),
        hi = lo;
      for (const [, b] of row.entry.entries) {
        lo = Math.min(lo, fn(n.map((v, k) => (v >= 0 ? b.lo[k] : b.hi[k]))));
        hi = Math.max(hi, fn(n.map((v, k) => (v >= 0 ? b.hi[k] : b.lo[k]))));
      }
      // The represented reverse chord endpoints and the carrier coincide
      // to 1e-8 in the original prism proof. Pad their entire convex hull.
      const pad = slack + 1e-6 * n.reduce((s, v) => s + Math.abs(v), 0);
      bounds.push([Math.max(0, lo - pad), Math.min(1, hi + pad)]);
    }
    if (bounds.some(([a, b]) => b < a)) continue;
    occupied.push(ix);
    for (let a = 0; a < 4; a++) {
      centers.push((bounds[a][1] + bounds[a][0]) / 2);
      radii.push((bounds[a][1] - bounds[a][0]) / 2);
      vertices.push(index.get(t.indices[a]) ?? -1);
    }
  }
  return {
    occupied: Uint32Array.from(occupied),
    centers: Float64Array.from(centers),
    radii: Float64Array.from(radii),
    vertices: Int32Array.from(vertices),
  };
}
// Upper bound on a linear form on the simplex intersected with a box.
// Subtract any common coefficient u using sum(lambda)=1. The strongest
// dual plane occurs at one of the four coefficients.
function linearBound(coefficients, offset, center, radius, first, sign) {
  let best = Infinity;
  for (let pivot = 0; pivot < 4; pivot++) {
    const u = sign * coefficients[offset + pivot];
    let bound = u;
    for (let j = 0; j < 4; j++) {
      const c = sign * coefficients[offset + j] - u;
      bound += c * center[first + j] + Math.abs(c) * radius[first + j];
    }
    best = Math.min(best, bound);
  }
  return best;
}
export function projectPrismEdges(row, delta) {
  const { centers, radii, vertices, occupied } = row.polynomial,
    W = row.weights;
  const low = new Float64Array(W.length).fill(Infinity),
    high = new Float64Array(W.length).fill(-Infinity);
  const assigned = new Float64Array(48);
  const mid = new Float64Array(12),
    err = new Float64Array(12);
  for (let z = 0; z < occupied.length; z++) {
    assigned.fill(0);
    mid.fill(0);
    err.fill(0);
    const first = 4 * z;
    let off = 18 * occupied[z];
    for (let a = 0; a < 3; a++)
      for (let b = a + 1; b < 4; b++) {
        const u = vertices[first + a],
          v = vertices[first + b];
        for (let k = 0; k < 3; k++, off++) {
          if (u < 0 || v < 0) continue;
          const w = delta[off],
            left = W[3 * u + k] * radii[first + b] <= W[3 * v + k] * radii[first + a];
          const own = left ? a : b,
            other = first + (left ? b : a);
          assigned[4 * (3 * own + k) + (other - first)] = w;
          mid[3 * own + k] += centers[other] * w;
          err[3 * own + k] += radii[other] * Math.abs(w);
        }
      }
    for (let a = 0; a < 4; a++) {
      const idx = vertices[first + a];
      if (idx < 0) continue;
      for (let k = 0; k < 3; k++) {
        const j = 3 * idx + k,
          i = 3 * a + k;
        const lower = err[i]
          ? Math.max(mid[i] - err[i], -linearBound(assigned, 4 * i, centers, radii, first, -1))
          : mid[i];
        const upper = err[i]
          ? Math.min(mid[i] + err[i], linearBound(assigned, 4 * i, centers, radii, first, 1))
          : mid[i];
        // The four independent support slabs may have an empty joint
        // intersection. The enclosing box remains valid in that case.
        low[j] = Math.min(low[j], lower <= upper ? lower : mid[i] - err[i]);
        high[j] = Math.max(high[j], lower <= upper ? upper : mid[i] + err[i]);
      }
    }
  }
  const value = [0, 0, 0],
    radius = [0, 0, 0];
  for (let j = 0; j < W.length; j++) {
    if (!Number.isFinite(low[j])) continue;
    value[j % 3] += W[j] * (high[j] + low[j]) * 0.5;
    radius[j % 3] += W[j] * (high[j] - low[j]) * 0.5;
  }
  return { value, radius };
}

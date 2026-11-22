// Area-norm certificates for the signed full-room error. The weights test
// physical transport by reciprocity. They never represent outgoing radiance.
import {
  exact,
  addQ,
  subQ,
  mulQ,
  divQ,
  absQ,
  roundedNumber,
  integerRoot,
} from '../../src/authored-scalar.js';
import { dot, point } from '../../src/projective-geometry.js';
import { compileIncidence, sheetForms } from '../../src/optical-incidence.js';
import { horizonProducts } from './horizon-products.js';
import { supportForm, planeExtrema } from '../../src/shape-support.js';
import { geometricCeiling } from '../../src/equilibrium-comparison.js';
import { coordinateBounds, lampPowerCertificate } from './lamp-power.js';
const zero = exact(0),
  one = exact(1),
  half = exact(0.5);
const min = (a, b) => (subQ(a, b).n < 0n ? a : b);
const max = (a, b) => (subQ(a, b).n > 0n ? a : b);
const sum = (a) => a.reduce(addQ, zero);
const sq = (a) => mulQ(a, a);
const ceil = (a) => ((a.n + a.d - 1n) / a.d).toString();
const unit = 1n << 48n;
function upper(a) {
  return exact({ n: (a.n * unit + a.d - 1n) / a.d, d: unit });
}
// Compact outward binary values in the evidence file. The rational proof
// has already run before these quantities are serialized.
const floatBits = new DataView(new ArrayBuffer(8));
function reportUpper(x) {
  const value = roundedNumber(x);
  if (subQ(exact(value), x).n >= 0n) return value;
  floatBits.setFloat64(0, value);
  floatBits.setBigUint64(0, floatBits.getBigUint64(0) + 1n);
  return floatBits.getFloat64(0);
}
function upperRoot(a) {
  const r = integerRoot((a.n * unit * unit) / a.d);
  return exact({ n: r * r * a.d === a.n * unit * unit ? r : r + 1n, d: unit });
}
const vec = (a) => a.slice(0, 3);
const axisOf = (v) => (v.filter((x) => x !== 0n).length === 1 ? v.findIndex((x) => x !== 0n) : -1);
const piLower = exact('3.14159');
function traces(shapes) {
  return shapes.flatMap((s, owner) => {
    const form = supportForm(s),
      bounds = coordinateBounds(form);
    if (s.axes) return [{ owner, side: 0, form, bounds, axis: -1, area: null }];
    const plane = sheetForms(s).support,
      axis = axisOf(vec(plane));
    const area = mulQ(exact(4), mulQ(sum(form.axisU.map(absQ)), sum(form.axisV.map(absQ))));
    return [0, 1].map((side) => {
      const support = side ? plane.map((x) => -x) : plane;
      return {
        owner,
        side,
        form,
        bounds,
        axis,
        support,
        sign: axis < 0 ? 0 : support[axis] > 0n ? 1 : -1,
        area,
      };
    });
  });
}
function pairCap(a, b) {
  if (
    a.owner === b.owner ||
    (a.support && planeExtrema(b.form, a.support)[1] <= 0) ||
    (b.support && planeExtrema(a.form, b.support)[1] <= 0)
  )
    return zero;
  let cap = a.axis >= 0 && b.axis >= 0 && a.axis !== b.axis ? half : one;
  if (b.area) {
    const distance2 = sum(
      a.bounds.map(([lo, hi], k) => sq(max(zero, max(subQ(lo, b.bounds[k][1]), subQ(b.bounds[k][0], hi))))),
    );
    if (distance2.n) cap = min(cap, divQ(b.area, mulQ(piLower, distance2)));
  }
  return upper(cap);
}
// Integrating cosine measure over the unrestricted second slope gives
// ds/[2(1+s²)^(3/2)]. From inside a transverse band the slope interval
// has width at most H/d. Outside the band every such direction has one sign.
function bandCap(a, targets) {
  if (!targets.length) return zero;
  if (a.axis < 0) return one;
  const k = a.axis,
    x = a.bounds[k][0];
  const gap = targets
    .map((t) => (a.sign > 0 ? subQ(t.bounds[k][0], x) : subQ(x, t.bounds[k][1])))
    .reduce(min);
  let cap = one;
  for (const u of [0, 1, 2].filter((d) => d !== k)) {
    const lo = targets.map((t) => t.bounds[u][0]).reduce(min),
      hi = targets.map((t) => t.bounds[u][1]).reduce(max);
    if (subQ(lo, a.bounds[u][1]).n >= 0n || subQ(a.bounds[u][0], hi).n >= 0n) {
      cap = min(cap, half);
      continue;
    }
    if (gap.n <= 0n) continue;
    const width = subQ(hi, lo),
      width2 = sq(width);
    const mid = upperRoot(divQ(width2, addQ(width2, mulQ(exact(4), sq(gap)))));
    const inside = subQ(a.bounds[u][0], lo).n >= 0n && subQ(hi, a.bounds[u][1]).n >= 0n;
    cap = min(cap, inside ? mid : max(mid, half));
  }
  return cap;
}
// A clear parallel finite rectangle that contains the projected departure
// point intercepts every direction except those beyond its four edge slopes.
function mandatoryFraction(a, b) {
  if (a.axis < 0 || a.axis !== b.axis) return zero;
  if (![a, b].every((t) => [t.form.axisU, t.form.axisV].every((v) => v.filter((x) => x.n).length === 1)))
    return zero;
  let miss = zero;
  const gap = sq(subQ(a.bounds[a.axis][0], b.bounds[b.axis][0]));
  for (const k of [0, 1, 2])
    if (k !== a.axis)
      for (const distance of [subQ(a.bounds[k][0], b.bounds[k][0]), subQ(b.bounds[k][1], a.bounds[k][1])]) {
        if (distance.n <= 0n) return zero;
        miss = addQ(miss, mulQ(half, subQ(one, divQ(distance, upperRoot(addQ(sq(distance), gap))))));
      }
  return max(zero, subQ(one, upper(miss)));
}
export function angularLossGeometry(pose) {
  const shapes = pose.shapes,
    faces = traces(shapes),
    incidence = compileIncidence(shapes);
  const caps = faces.map((a) => faces.map((b) => pairCap(a, b)));
  const required = faces.map(() => []);
  const ids = new Map(faces.map((t, i) => [2 * t.owner + t.side, i]));
  let exclusions = 0;
  for (const [owner, g] of incidence.entries()) {
    if (!g.sheet) continue;
    const pairs = horizonProducts(pose, incidence, owner);
    if (!pairs) continue;
    for (const [side, target] of pairs.entries()) {
      const i = ids.get(2 * owner + side);
      for (const [j, t] of faces.entries()) {
        const product = target.rows[t.owner];
        if (product.status === 'zero') {
          if (caps[i][j].n || caps[j][i].n) exclusions++;
          caps[i][j] = caps[j][i] = zero;
        } else if (product.status === 'fixed physical aperture' && (product.side > 0 ? 0 : 1) === t.side) {
          const m = mandatoryFraction(faces[i], t);
          if (m.n) required[i].push([j, m]);
        }
      }
    }
  }
  const available = faces.map((a, i) =>
    bandCap(
      a,
      faces.filter((_, j) => caps[i][j].n),
    ),
  );
  for (const [i, row] of required.entries()) {
    const total = sum(row.map(([, m]) => m));
    if (subQ(available[i], total).n < 0n || row.some(([j, m]) => subQ(caps[i][j], m).n < 0n))
      throw Error('Inconsistent mandatory interception');
    for (const [j, cap] of caps[i].entries()) {
      const own = row.find(([k]) => k === j)?.[1] ?? zero;
      caps[i][j] = min(cap, addQ(subQ(available[i], total), own));
    }
  }
  return { faces, caps, available, required, exclusions };
}
export function adjoint(geometry, reward) {
  const order = reward
    .map((_, i) => i)
    .sort((a, b) => {
      const d = subQ(reward[b], reward[a]).n;
      return d > 0n ? 1 : d < 0n ? -1 : 0;
    });
  return geometry.caps.map((row, i) => {
    let left = geometry.available[i],
      total = zero;
    const mandatory = new Map(geometry.required[i]);
    for (const [j, m] of mandatory) {
      left = subQ(left, m);
      total = addQ(total, mulQ(m, reward[j]));
    }
    for (const j of order) {
      const m = min(left, subQ(row[j], mandatory.get(j) ?? zero));
      if (!m.n) continue;
      total = addQ(total, mulQ(m, reward[j]));
      left = subQ(left, m);
      if (!left.n) break;
    }
    return total;
  });
}
function lifetime(geometry, rho) {
  const ids = rho.map((_, i) => i);
  const p = geometry.available.map(roundedNumber);
  const caps = geometry.caps.map((row, i) => row.map((v) => (p[i] ? roundedNumber(v) / p[i] : 0)));
  const r = rho.map(roundedNumber);
  // The extremal comparison only proposes positive test weights. Test all
  // physical inequalities again with rationals before using any of them.
  const unlimited = new Map(ids.map((i) => [i, Infinity]));
  const coarse = { global: Infinity, outgoing: unlimited, incoming: unlimited };
  const proposed = geometricCeiling(
    ids,
    (i) => r[i],
    (i) => r[i] * p[i],
    caps,
    coarse,
  );
  const suggested = ids.map((i) => exact(proposed.outgoing.get(i)));
  const incoming = adjoint(geometry, suggested);
  const w = ids.map((i) => (r[i] ? exact(proposed.outgoing.get(i) / r[i]) : addQ(one, incoming[i])));
  const returned = adjoint(
    geometry,
    w.map((x, i) => mulQ(x, rho[i])),
  );
  const drift = w.map((v, i) => subQ(v, returned[i])).reduce(min);
  if (drift.n <= 0n) throw Error('An exact positive loss margin is required');
  return { weight: w.map((v) => divQ(v, drift)), q: returned.map((v, i) => divQ(v, w[i])).reduce(max) };
}
export function lossCertificate(pose, geometry, masses) {
  const { faces } = geometry,
    lamp = lampPowerCertificate(pose),
    eye = point(pose.lightPosition);
  const direct = faces.map((t) => {
    if (!pose.lampRGB.some(Boolean)) return zero;
    if (t.support)
      return dot(t.support, eye) > 0n ? lamp.planar.find((s) => s.owner === t.owner).upper : zero;
    return lamp.native.find((s) => s.owner === t.owner).omega;
  });
  return pose.lampRGB.map((I, k) => {
    const rho = faces.map((t) => exact(pose.shapes[t.owner].color[k]));
    const base = faces.map((t, i) =>
      addQ(masses.emission[2 * t.owner + t.side][k], mulQ(exact(I), mulQ(rho[i], direct[i]))),
    );
    const correction = faces.map((t) => masses.correction[2 * t.owner + t.side][k]);
    const { weight, q } = lifetime(geometry, rho);
    const first = adjoint(geometry, rho);
    const product = (a, b) => sum(a.map((v, i) => mulQ(v, b[i])));
    const returned = product(
      base,
      weight.map((v) => subQ(v, one)),
    );
    const residual = addQ(
      product(base, first),
      product(
        correction,
        first.map((v) => addQ(one, v)),
      ),
    );
    const error = addQ(returned, sum(correction));
    // ||(I-T)^-1 r||_1 <= ||r||_weight for the lifetime weight.
    // The weight bound can instead act separately on TB, TH and H.
    const a = adjoint(
      geometry,
      weight.map((v, i) => mulQ(v, rho[i])),
    );
    const residualWeighted = addQ(
      product(base, a),
      product(
        correction,
        a.map((v, i) => addQ(v, weight[i])),
      ),
    );
    const unweightedQ = rho.reduce(max);
    if (subQ(q, one).n >= 0n || weight.some((w, i) => subQ(subQ(w, a[i]), one).n < 0n))
      throw Error('Invalid adjoint witness');
    return {
      q: roundedNumber(q),
      qUpper: upper(q).n.toString() + '/' + upper(q).d.toString(),
      residualCeiling: ceil(residual),
      weightedResidualCeiling: ceil(residualWeighted),
      unweightedContraction: reportUpper(unweightedQ),
      errorFromUnweightedResidualCeiling: ceil(divQ(residual, subQ(one, unweightedQ))),
      errorFromWeightedResidualCeiling: ceil(residualWeighted),
      errorCeiling: ceil(error),
      returnedSourceMassCeiling: ceil(returned),
      correctionMassCeiling: ceil(sum(correction)),
      traces: faces.map((t, i) => ({
        id: pose.shapes[t.owner].id,
        side: t.side,
        captureUpper: reportUpper(geometry.available[i]),
        suppliedMassUpper: reportUpper(base[i]),
        firstReturnUpper: reportUpper(first[i]),
        lifetimeUpper: reportUpper(weight[i]),
        exactWeight: weight[i].n.toString() + '/' + weight[i].d.toString(),
      })),
    };
  });
}

// Deficit on a full disc in a certified, mutually clear parallel pair. A
// displacement r reduces every positive source density by at most the
// stated two-distance ratio. The candidate numerator and both radial laws
// are bounded directly from their stored binary coefficients on that disc.
export function discDeficit(pose, field, product) {
  const target = pose.shapes.findIndex((s) => s.id === product.receiver);
  const axis = product.normalAxis;
  if (Math.abs(product.normal[axis]) !== 1) throw Error('Target must be parallel to the source');
  const read = (v) => v.slice(0, 3).map((x) => exact({ n: BigInt(x), d: BigInt(v[3]) }));
  const [a, , b] = product.receiverVertices.map(read);
  const center = a.map((x, k) => divQ(addQ(x, b[k]), exact(2)));
  const delta = absQ(subQ(center[axis], read(product.sourceVertices[0])[axis]));
  const transverse = [0, 1, 2].filter((i) => i !== axis);
  const inradius = transverse.map((k) => absQ(subQ(a[k], center[k]))).reduce(min);
  const side = field.surfaces[target].n[axis] * product.normal[axis] > 0 ? 0 : 1;
  const node = 2 * target + side;
  if (
    !delta.n ||
    !inradius.n ||
    (field.cavity && [field.cavity.paperNode, field.cavity.wallNode].includes(node))
  )
    throw Error('A separated parallel rectangular target with ordinary correction terms is required');
  const trace = field.surfaces[target].sides[side];
  if ([trace.region, ...trace.cuts.map((c) => c.region)].some((r) => r.constant?.some((x) => x !== 0)))
    throw Error('Nonzero prescribed equilibrium on target');
  const supplied = product.samples
    .find((row) => row.uv.every((x) => x === '0'))
    .rgb.map((bounds) => exact(bounds[0]));
  function candidateUpper(radius) {
    const rgb = [zero, zero, zero];
    for (const group of trace.groups) {
      const n = group.n.map(exact);
      const height = max(
        zero,
        addQ(
          subQ(sum(center.map((v, k) => mulQ(v, n[k]))), exact(group.offset)),
          mulQ(radius, upperRoot(sum(transverse.map((k) => sq(n[k]))))),
        ),
      );
      for (const t of group.terms) {
        const v = center.map((x, k) => subQ(x, exact(t[k]))),
          scale = exact(t[3]),
          amount = exact(t[7]);
        if (scale.n <= 0n || amount.n < 0n) throw Error('Invalid stored radial law');
        const lowRoot = (x) => exact({ n: integerRoot((x.n * unit * unit) / x.d), d: unit });
        const near = max(zero, subQ(lowRoot(sum(transverse.map((k) => sq(v[k])))), radius));
        const d2 = addQ(sq(v[axis]), sq(near));
        const factor = amount.n
          ? sq(sq(divQ(mulQ(exact(2), amount), addQ(lowRoot(addQ(mulQ(exact(4), scale), d2)), lowRoot(d2)))))
          : divQ(one, sq(addQ(scale, d2)));
        for (let k = 0; k < 3; k++)
          rgb[k] = addQ(rgb[k], mulQ(mulQ(height, factor), max(zero, exact(t[4 + k]))));
      }
    }
    return rgb;
  }
  const lowerDecimal = (x) => Number((x.n * 1000000000n) / x.d) / 1e9;
  const atCenter = candidateUpper(zero);
  const centreDeficit = supplied.map((x, k) => max(zero, subQ(x, atCenter[k])));
  const discs = [];
  let best = [zero, zero, zero];
  // Each radius certifies one lower bound on the same integral. Never add
  // overlapping discs. Different target interiors are disjoint in the norm.
  for (const f of [one, half, exact(0.25), exact(0.125)]) {
    const r = mulQ(inradius, f);
    const gain = sq(
      sq(divQ(mulQ(exact(2), delta), addQ(upperRoot(addQ(mulQ(exact(4), sq(delta)), sq(r))), r))),
    );
    const H = candidateUpper(r),
      area = mulQ(piLower, sq(r));
    const gap = supplied.map((v, k) => max(zero, subQ(mulQ(v, gain), H[k])));
    const mass = gap.map((v) => mulQ(v, area));
    best = best.map((v, k) => max(v, mass[k]));
    discs.push({
      radius: roundedNumber(r),
      minimumDeficit: gap.map(lowerDecimal),
      areaNormLower: mass.map(lowerDecimal),
    });
  }
  return { target: product.receiver, side, centreDeficitLower: centreDeficit.map(lowerDecimal), discs, best };
}

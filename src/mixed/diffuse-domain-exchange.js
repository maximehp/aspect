// Enclose the complete positive Neumann response between two physical
// Lambertian domains. Extremal operator gains bound spatially varying
// fields; the direct fields themselves keep their original position laws.
import {
  stripMassUpper,
  apertureDonationUpper,
  shutterDonationFraction,
} from './perpendicular-diffuse-aperture.js';
import { diffuseAirFeedback } from './diffuse-air-feedback.js';
import { skyDiffuseTransfer } from './sky-diffuse-transfer.js';
import { finiteDonorMoments } from './finite-donor-moments.js';
import { illuminatedDiffuseTransfer } from './illuminated-diffuse-transfer.js';
import { diffuseContactCollar } from './diffuse-contact-collar.js';
import { matteDomain } from './direct-aperture-matte.js';
import { projectedAperturePrimitive } from './projected-aperture-primitive.js';
import { obstacleBoxes } from './clear-air-volume.js';
import { clearBoxFlight } from './convex-flight-clearance.js';
import { sheetChart } from '../sheet-geometry.js';
import { exact, subQ, addQ } from '../authored-scalar.js';
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
const axes = [0, 1, 2],
  sub = (a, b) => add(a, [-b[1], -b[0]]),
  zero = () => [0, 0, 0],
  dark = () => [zero(), zero()];
function addEdge(a, b, e) {
  return a && b ? Math.max(0, add(I(a), I(b))[e]) : a || b;
}
function weight(a, b, e) {
  return a && b ? Math.max(0, mul(I(a), I(b))[e]) : 0;
}
const cmp = (a, b) => Math.sign(Number(subQ(a, b).n));
export function diffuseDomainExchange(room, first, second) {
  const groups = [first, second].map((g) => (Array.isArray(g) ? g : [g]));
  const sources = groups.map((g) => g.map(matteDomain));
  const [A, B] = sources.map((rows) => rows[0]);
  if (
    !A ||
    !B ||
    A.axis === undefined ||
    B.axis === undefined ||
    A.room !== room ||
    B.room !== room ||
    A.receiver === B.receiver
  )
    return;
  if (
    sources.some((rows, s) => {
      const base = s === 0 ? A : B;
      const terms = rows.flatMap((d) => d?.terms ?? [d?.emitter + ',' + d?.aperture]);
      return (
        rows.some(
          (d) =>
            !d ||
            d.room !== room ||
            d.receiver !== base.receiver ||
            d.side !== base.side ||
            d.box.some((r, i) => r.some((x, e) => x !== base.box[i][e])),
        ) || new Set(terms).size !== terms.length
      );
    })
  )
    return;
  if (
    A.box.some((r, j) => j !== A.axis && r[1] <= r[0]) ||
    B.box.some((r, j) => j !== B.axis && r[1] <= r[0])
  )
    return;
  const obstacles = obstacleBoxes(room, A.receiver, B.receiver);
  if (!obstacles) return;
  const active = obstacles.filter((o) => {
    if (o.receiver === undefined) return true;
    // A sheet touching only an endpoint of the open flight segment is
    // harmless. Use authored coordinates to distinguish an open seam.
    const c = sheetChart(room.rectangles[o.receiver]);
    return !axes.some((j) => {
      if (c.axisU[j].n || c.axisV[j].n) return false;
      const q = c.center[j];
      return [-1, 1].some((s) => {
        const k = s > 0 ? 0 : 1,
          a = s * cmp(exact(A.box[j][k]), q),
          b = s * cmp(exact(B.box[j][k]), q);
        return a >= 0 && b >= 0 && (a > 0 || b > 0);
      });
    });
  });
  const clear = clearBoxFlight(A.box, B.box, active);
  const medium = room.media?.[0],
    inside =
      medium &&
      axes.every((j) => {
        const c = exact(medium.center[j]),
          h = exact(medium.half[j]);
        return [A, B].every(
          (v) => cmp(exact(v.box[j][0]), subQ(c, h)) >= 0 && cmp(exact(v.box[j][1]), addQ(c, h)) <= 0,
        );
      });
  const ds = A.box.map((r, j) => sub(r, B.box[j]));
  const distance2 = ds.reduce((s, d) => {
    const abs = [Math.max(0, d[0], -d[1]), Math.max(-d[0], d[1])];
    return add(s, mul(abs, abs));
  }, I(0));
  const length = sqrt(distance2);
  function gain(source, receiver) {
    const k = source.axis,
      D = mul(I(source.sign), sub(receiver.box[k], source.box[k]));
    if (D[1] <= 0) return dark();
    // A patch crossing the source plane loses a common angular rectangle.
    const js = axes.filter((j) => j !== k),
      normal = [...js, k].map((j) =>
        j === receiver.axis ? receiver.sign * (j === k ? -source.sign : 1) : 0,
      );
    // The emitter-facing hemisphere and the receiver horizon form a
    // spherical lune. Its Lambertian mass is (1-nR.nS)/2, also at
    // contact where an inverse-distance estimate is singular.
    const horizon = (1 - (source.axis === receiver.axis ? source.sign * receiver.sign : 0)) / 2;
    if (!horizon) return dark();
    let fraction = [0, horizon];
    if (D[0] > 0) {
      const slopes = js.map((j) => source.box[j].map((x) => div(sub(I(x), receiver.box[j]), D)));
      fraction = [0, 1].map((e) => {
        const rectangle = slopes.map(([l, h], i) => {
          const j = js[i];
          if (e || source.box[j].every((x, b) => x === source.innerBox[j][b])) return [l[1 - e], h[e]];
          const ends = source.innerBox[j].map((x) => div(sub(I(x), receiver.box[j]), D));
          return [ends[0][1], ends[1][0]];
        });
        return Math.max(0, Math.min(horizon, div(projectedAperturePrimitive(rectangle, normal), pi)[e]));
      });
    }
    // Transport in donor area remains regular when the common angular
    // intersection shrinks to nothing over a moving receiver. Positive
    // face heights give a positive minimum density on the entire product.
    if (distance2[0] > 0) {
      const area = js.reduce(
        (a, j) =>
          mul(a, [
            Math.max(0, sub(I(source.innerBox[j][1]), I(source.innerBox[j][0]))[0]),
            sub(I(source.box[j][1]), I(source.box[j][0]))[1],
          ]),
        I(1),
      );
      const j = receiver.axis,
        F = mul(I(receiver.sign), sub(source.box[j], receiver.box[j]));
      const pos = (v) => v.map((x) => Math.max(0, x));
      const factor = div(mul(area, mul(pos(D), pos(F))), mul(pi, mul(distance2, distance2)));
      fraction = [Math.max(fraction[0], factor[0]), Math.min(fraction[1], Math.max(0, factor[1]))];
    }
    return [0, 1].map((e) =>
      axes.map((i) => {
        if (!fraction[e] || (!e && !clear)) return 0;
        const sigma = medium ? add(I(medium.absorption[i]), I(medium.scattering[i])) : I(0);
        const extinction = mul(I(e ? (inside ? length[0] : 0) : length[1]), sigma)[1 - e];
        return weight(
          receiver.color[i],
          weight(fraction[e], beerEnclosure(Math.max(0, extinction))[e], e),
          e,
        );
      }),
    );
  }
  const gains = [gain(B, A), gain(A, B)],
    domains = [A, B];
  // For fixed receiver Y the area weight of P on the donor is h_B(P).
  // It is affine, so its centroid and quadratic moments are exact. Jensen
  // then keeps the entry Beer length, exit Beer length and 1/d^4 in one
  // expectation. Only a jointly visible portion is used for the lower.
  function firstDonation(source, target) {
    if (!clear) return;
    const a = source.axis,
      b = target.axis,
      box = source.innerBox;
    if (box.some((r) => r[0] > r[1])) return;
    const center = box.map(([l, h]) => mul(I(0.5), add(I(l), I(h))));
    const hA = mul(I(source.sign), sub(target.box[a], source.box[a]));
    const hB = mul(I(target.sign), sub(center[b], target.box[b]));
    if (hA[0] <= 0 || hB[0] <= 0 || mul(I(target.sign), sub(box[b], target.box[b]))[0] < 0) return;
    const spans = box.map(([l, h]) => sub(I(h), I(l)));
    const variance = spans.map((v) => div(mul(v, v), I(12)));
    const offset = div(mul(I(target.sign), variance[b]), hB);
    const mean = center.map((v, j) => (j === b ? add(v, offset) : v));
    let d2 = I(0);
    for (const j of axes) {
      const delta = sub(center[j], target.box[j]),
        m = [Math.max(0, delta[0], -delta[1]), Math.max(-delta[0], delta[1])];
      d2 = add(d2, add(variance[j], mul(m, m)));
      if (j === b) d2 = add(d2, mul(I(2), mul(delta, offset)));
    }
    if (d2[1] <= 0) return;
    const area = spans.reduce((s, v, j) => (j === a ? s : mul(s, v)), I(1));
    const density = div(mul(area, mul(hA, hB)), mul(pi, mul(I(d2[1]), I(d2[1]))))[0];
    const geom = div(mul(area, mul(hA, hB)), pi)[1],
      z0 = distance2[0],
      z1 = distance2[1];
    const exactArea = box.every((v, j) => v.every((x, e) => x === source.box[j][e]));
    // log(z/z0) >= 2*(z-z0)/(z0+z1) and sqrt(z)-sqrt(z0)
    // >= (z-z0)/(sqrt(z0)+sqrt(z1)). These give a joint affine
    // attenuation exponent X in z and pane height. For 0<=X<=M,
    // exp(-X) <= 1-X/(1+M). Both means use the same donor area weights.
    function upper(i, H, meanH, metric, sigma, entryInAir) {
      const sig = Math.max(0, sigma[0]),
        out = inside ? sig : 0,
        H0 = Math.max(0, H[0]);
      const beta = entryInAir ? Math.max(0, mul(I(sig), I(metric))[0]) : 0;
      const alpha = Math.max(
        0,
        add(div(I(4), add(I(z0), I(z1))), div(I(out), add(sqrt(I(z0)), sqrt(I(z1)))))[0],
      );
      const dz = sub(I(z1), I(z0)),
        dh = sub(I(H[1]), I(H0));
      const M = add(mul(I(alpha), dz), mul(I(beta), dh))[1];
      const X = add(
        mul(I(alpha), I(Math.max(0, sub(d2, I(z0))[0]))),
        mul(I(beta), I(Math.max(0, sub(meanH, I(H0))[0]))),
      );
      const chord = Math.min(1, sub(I(1), div(X, add(I(1), I(M))))[1]);
      const length = add(mul(I(out), sqrt(I(z0))), mul(I(beta), I(H0)))[0];
      const cap = div(mul(I(geom), I(beerEnclosure(Math.max(0, length))[1])), mul(I(z0), I(z0)))[1];
      return weight(target.color[i], weight(Math.max(0, chord), cap, 1), 1);
    }
    return {
      mean,
      rms: sqrt(I(d2[1])),
      gain: target.color.map((c) => weight(c, Math.max(0, density), 0)),
      upper: exactArea && z0 > 0 ? upper : undefined,
    };
  }
  // On an unobstructed interior edge the receiving Lambertian measure of
  // the perpendicular plane tends weakly to half a point mass. Sources
  // wholly inside the wedge have the same direct one-sided limit. A
  // third surface through the edge, an endpoint, or a mixed volume drive
  // needs its own limiting geometry.
  function contactTrace() {
    if (A.axis === B.axis || sources.flat().some((d) => !d.gateGeometry || d.components)) return;
    const z = 3 - A.axis - B.axis,
      point = [];
    for (const d of domains) point[d.axis] = I(d.qbox[d.axis][0]);
    for (const [s, donor] of domains.entries()) {
      const target = domains[1 - s],
        j = target.axis,
        edge = target.qbox[j][0],
        range = donor.qbox[j];
      const near = target.sign > 0 ? 0 : 1;
      if (target.sign * cmp(range[near], edge) > 0 || target.sign * cmp(range[1 - near], edge) <= 0) return;
      if (sources.flat().some((d) => mul(I(target.sign), sub(d.gateGeometry.box[j], point[j]))[0] <= 0))
        return;
    }
    const lower = Math.max(...domains.map((d) => d.innerBox[z][0])),
      upper = Math.min(...domains.map((d) => d.innerBox[z][1]));
    if (lower >= upper) return;
    const cuts = obstacles.filter((o) =>
      domains.every((d) => o[d.axis][0] <= point[d.axis][1] && o[d.axis][1] >= point[d.axis][0]),
    );
    const factors = domains.map((d) => d.color.map((c) => mul(I(0.5), I(c))));
    const inverse = axes.map((i) => div(I(1), sub(I(1), mul(factors[0][i], factors[1][i]))));
    return (coord, spectra) => {
      if (
        !Number.isFinite(coord) ||
        coord <= lower ||
        coord >= upper ||
        cuts.some((o) => o[z][0] <= coord && coord <= o[z][1])
      )
        return;
      const p = point.slice();
      p[z] = I(coord);
      const values = sources.map((rows, s) =>
        rows
          .map((d, j) => d.limitAt(p, spectra[s][j]))
          .reduce((a, b) => a.map((r, e) => r.map((v, i) => addEdge(v, b[e][i], e)))),
      );
      return domains.map((d, s) =>
        [0, 1].map((e) =>
          axes.map((i) => {
            const num = addEdge(values[s][e][i], weight(factors[s][i][e], values[1 - s][e][i], e), e);
            return weight(num, inverse[i][e], e);
          }),
        ),
      );
    };
  }
  const edgeLimit = contactTrace();
  const collar = edgeLimit && diffuseContactCollar(domains, sources, active);
  const moment = domains.map((target, s) => firstDonation(domains[1 - s], target));
  // Integrating the perpendicular-plane kernel over its entire common
  // edge direction leaves h/2*(1/sqrt(l²+h²)-1/sqrt(u²+h²)). Its
  // maximum over every receiving height has this elementary ratio.
  function supportedUpper(source, target, field) {
    const box = source.directSupport;
    if (!box || source.axis === target.axis) return;
    if (box.some((r) => r[0] > r[1])) return zero();
    const j = target.axis,
      A = mul(I(target.sign), sub(box[j], target.box[j]));
    if (A[1] <= 0) return zero();
    const h = mul(I(source.sign), sub(target.box[source.axis], source.box[source.axis]));
    const fraction = Math.min(stripMassUpper(A, h), shutterDonationFraction(source, target) ?? Infinity),
      spectrum = field.bounds([1, 1, 1])[1];
    const gate = source.gateGeometry;
    if (!gate?.inAir) return spectrum.map((x, i) => weight(x, weight(target.color[i], fraction, 1), 1));
    const pos = (v) => Math.max(0, v[0], -v[1]);
    const norm = (v) => sqrt(v.reduce((s, t) => add(s, mul(I(t), I(t))), I(0)))[0];
    // Reflect the target in the donor plane. Every two-leg trajectory in
    // the common convex medium is at least this distance from the pane.
    const distances = axes.map((j) => pos(sub(target.box[j], gate.box[j])));
    const a = source.axis,
      q = mul(I(source.sign), sub(gate.box[a], source.box[a]));
    distances[a] = Math.max(0, add(I(Math.max(0, h[0])), I(Math.max(0, q[0])))[0]);
    const length = norm(distances);
    const onward = norm(axes.map((j) => pos(sub(target.box[j], box[j]))));
    const pure = source.unattenuatedUpper(box);
    const z = 3 - source.axis - target.axis;
    // A receiver or donor can protrude beyond one volume face by an
    // authored sub-ulp amount. Isolate its actual edge measure. In the
    // interior an affine segment retains at least delta/(delta+spill)
    // of its length before crossing the medium face.
    let keep = 1,
      rim = 0;
    if (!source.inAir || !target.inAir) {
      if (
        !source.margins ||
        !target.margins ||
        axes.some((j) => j !== z && [...source.margins[j], ...target.margins[j]].some((v) => v < 0)) ||
        A[0] <= 0
      )
        return spectrum.map((x, i) => weight(x, weight(target.color[i], fraction, 1), 1));
      let width = 0;
      for (const e of [0, 1]) {
        const donorSpill = Math.max(0, -source.margins[z][e]),
          targetSpill = Math.max(0, -target.margins[z][e]);
        if (!donorSpill && !targetSpill) continue;
        const delta = Math.sqrt(Math.max(donorSpill, targetSpill) * Math.max(1, A[1]));
        if (!(delta > 0)) return;
        keep = Math.min(keep, div(I(delta), add(I(delta), I(targetSpill)))[0]);
        width = add(I(width), add(I(delta), I(donorSpill)))[1];
      }
      const prob = div(mul(I(2), I(width)), mul(pi, I(A[0])))[1];
      rim = Math.min(fraction, mul(I(stripMassUpper(A, h)), I(prob))[1]);
    }
    return spectrum.map((v, i) => {
      const attenuate = (d) => beerEnclosure(Math.max(0, mul(I(keep), mul(I(d), gate.sigma[i]))[0]))[1];
      const weighted = (d) => Math.min(fraction, add(mul(I(fraction), I(attenuate(d))), I(rim))[1]);
      return weight(
        target.color[i],
        Math.min(weight(v, weighted(onward), 1), weight(pure[i], weighted(length), 1)),
        1,
      );
    });
  }
  // Each external lamp can enter through several panes and can scatter in
  // air before reaching this donor. Prepare the disjoint first donations
  // separately so every aperture keeps its spatial law through composition.
  const prepared = domains.map((target, s) =>
    groups[1 - s].map((field) => {
      const composite = matteDomain(field).components;
      const volume = composite?.volume ?? dark();
      const scattered = volume.map((row, e) => row.map((v, i) => weight(v, gains[s][e][i], e)));
      const panes = (composite?.direct ?? [field]).map((drive) => {
        const src = matteDomain(drive),
          unit = drive.bounds([1, 1, 1]);
        const strip = supportedUpper(src, target, drive),
          joint = apertureDonationUpper(src, target);
        return {
          lower: illuminatedDiffuseTransfer(src, target, active) ?? skyDiffuseTransfer(src, target, active),
          upper: finiteDonorMoments(src, target),
          floor: unit[0].map((v, i) => weight(v, gains[s][0][i], 0)),
          cap: unit[1].map((v, i) =>
            Math.min(weight(gains[s][1][i], v, 1), strip?.[i] ?? Infinity, joint?.[i] ?? Infinity),
          ),
        };
      });
      const cap = panes.reduce((row, pane) => row.map((x, i) => addEdge(x, pane.cap[i], 1)), scattered[1]);
      return { panes, scattered, cap };
    }),
  );
  const unitFirst = moment.map((v, s) =>
    sources[1 - s].map((src, j) => {
      const direct = v && src.jointDrive(v);
      const cap = prepared[s][j].cap;
      const unit = groups[1 - s][j].bounds([1, 1, 1]);
      return [
        axes.map((i) =>
          Math.max(direct ? weight(direct[0][i], v.gain[i], 0) : 0, weight(unit[0][i], gains[s][0][i], 0)),
        ),
        axes.map((i) => Math.min(direct?.[1][i] ?? Infinity, cap[i], weight(unit[1][i], gains[s][1][i], 1))),
      ];
    }),
  );
  let feedback;
  // A self-view of an outward planar domain has zero solid angle.
  function revision(powers) {
    const spectra = sources.map((rows) => rows.map((d) => powers.get(d.emitter)));
    function withPowers(changes) {
      const next = new Map(powers);
      for (const rows of sources)
        for (const { emitter } of rows) {
          if (!changes.has(emitter)) continue;
          const rgb = changes.get(emitter);
          if (rgb?.length !== 3 || !rgb.every((v) => Number.isFinite(v) && v >= 0))
            throw TypeError('Expected a nonnegative finite RGB emitter spectrum');
          next.set(emitter, Array.from(rgb));
        }
      return revision(next);
    }
    function supply(s, p, wo, method = 'read') {
      const terms = groups[s].map((f, i) => (p ? f[method](p, wo, spectra[s][i]) : f.bounds(spectra[s][i])));
      return terms.every(Boolean)
        ? terms.reduce((a, b) => a.map((v, e) => v.map((x, i) => addEdge(x, b[e][i], e))))
        : undefined;
    }
    const direct = domains.map((_, s) => supply(s));
    if (!direct.every(Boolean)) return;
    const donations = domains.map((_, s) =>
      [0, 1].map((e) =>
        axes.map((i) => {
          const baseline = weight(gains[s][e][i], direct[1 - s][e][i], e);
          if (!unitFirst[s]) return baseline;
          let value = 0;
          for (const [j, row] of unitFirst[s].entries()) {
            const src = sources[1 - s][j],
              p = spectra[1 - s][j] ?? src.power;
            if (!p[i]) continue;
            if (!Number.isFinite(row[e][i])) return baseline;
            value = addEdge(value, weight(row[e][i], p[i], e), e);
          }
          return e ? Math.min(value, baseline) : Math.max(value, baseline);
        }),
      ),
    );
    const returns = domains.map((_, s) =>
      [0, 1].map((e) =>
        axes.map((i) => {
          const a = gains[s][e][i],
            b = gains[1 - s][e][i],
            loop = weight(a, b, e),
            den = sub(I(1), I(loop))[1 - e];
          if (den <= 0) return Infinity;
          const first = addEdge(donations[s][e][i], weight(a, donations[1 - s][e][i], e), e);
          return first ? Math.max(0, div(I(first), I(den))[e]) : 0;
        }),
      ),
    );
    if (returns.some((v) => v.some((row) => !row.every(Number.isFinite)))) return;
    const global = domains.map((_, s) =>
      direct[s].map((row, e) => row.map((x, i) => addEdge(x, returns[s][e][i], e))),
    );
    const local = collar?.bind(spectra, global);
    const side = (s) => {
      const d = domains[s],
        returning = returns[s];
      function sum(direct, arrival = returning) {
        return direct.map((v, e) => v.map((x, i) => addEdge(x, arrival[e][i], e)));
      }
      const terms = prepared[s].map((model, i) => ({
        ...model,
        spectrum: spectra[1 - s][i] ?? sources[1 - s][i].power,
      }));
      const hasLocal = terms.some((t) => t.panes.some((p) => p.lower || p.upper));
      const later = gains[s][1].map((g, c) => weight(g, returns[1 - s][1][c], 1));
      function firstAt(p) {
        if (d.sealed?.contains(p.map(I))) return dark();
        const lower = zero(),
          upper = zero();
        for (const [i, term] of terms.entries()) {
          if (!term.spectrum.some(Boolean)) continue;
          const lo = term.scattered[0].slice(),
            hi = term.scattered[1].slice();
          for (const pane of term.panes) {
            const incident = pane.lower?.read(p),
              possible = pane.upper?.read(p);
            for (const c of axes) {
              lo[c] = addEdge(lo[c], Math.max(pane.floor[c], incident?.[c] ?? 0), 0);
              hi[c] = addEdge(hi[c], Math.min(pane.cap[c], possible?.[c] ?? Infinity), 1);
            }
          }
          const before = unitFirst[s][i];
          for (const c of axes) {
            lower[c] = addEdge(lower[c], weight(Math.max(before[0][c], lo[c]), term.spectrum[c], 0), 0);
            upper[c] = addEdge(upper[c], weight(Math.min(before[1][c], hi[c]), term.spectrum[c], 1), 1);
          }
        }
        return [lower, upper];
      }
      function readField(p, wo, method) {
        const v = supply(s, p, wo, method);
        if (!v || wo[d.axis] * d.sign <= 0 || d.sealed?.contains(p.map(I))) return v;
        const arrival = local?.(s, p, returning) ?? returning;
        if (!hasLocal) return sum(v, arrival);
        const [lo, hi] = firstAt(p);
        return sum(v, [
          lo.map((q, c) => Math.max(q, arrival[0][c])),
          hi.map((q, c) => Math.min(arrival[1][c], addEdge(q, later[c], 1))),
        ]);
      }
      return {
        bounds: d.sealed?.contains(d.box) ? dark() : global[s],
        firstDonation: donations[s],
        firstAt: hasLocal
          ? (p, wo) => {
              if (!d.accepts(p) || wo?.length !== 3 || !wo.every(Number.isFinite)) return;
              return wo[d.axis] * d.sign > 0 ? firstAt(p) : dark();
            }
          : undefined,
        donorMoments: terms
          .flatMap((t) => t.panes.map((p) => p.upper))
          .map((t) => t && { spans: t.spans, coefficients: t.coefficients }),
        illuminated: terms
          .flatMap((t) => t.panes.map((p) => p.lower))
          .map(
            (t) =>
              t && {
                strips: t.strips,
                heights: t.heights,
                coordinates: t.coordinates,
                depthTerms: t.depthTerms,
                moments: t.moments,
                maxArea: t.maxArea,
              },
          ),
        returning,
        preparedRange(cell, omitDirect) {
          if (d.sealed?.contains(cell)) return dark();
          const drives = sources[s].map((d, i) => d.preparedRange(cell, spectra[s][i], omitDirect));
          return drives.reduce((v, row) => sum(v, row), returning);
        },
        readPrepared: groups[s].every((f) => f.readPrepared)
          ? (p, wo) => readField(p, wo, 'readPrepared')
          : undefined,
        read: (p, wo) => readField(p, wo, 'read'),
      };
    };
    const result = {
      first: side(0),
      second: side(1),
      clear,
      gains,
      withPowers,
      contactCollar: collar && { reach: collar.reach, along: collar.along.slice() },
      contactLimit: edgeLimit && ((z) => edgeLimit(z, spectra)),
      withAirFeedback() {
        feedback ??= diffuseAirFeedback(room, domains, gains, sources, prepared);
        return feedback?.(result, powers);
      },
    };
    return result;
  }
  return revision(new Map());
}

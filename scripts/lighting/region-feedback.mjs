// Reduce the complete registered operator on a physical source mode. The
// only solved systems have the dimension of the reduced subspace. Bound a
// column's defect on every full row, including coefficients outside the mode.
import { factorSystem } from '../../src/linear-system.js';

function product(rows, x) {
  const y = new Float64Array(x.length);
  for (let i = 0; i < rows.length; i++) {
    const { indices, weights } = rows[i];
    let a = 0,
      b = 0,
      c = 0;
    for (let j = 0; j < indices.length; j++) {
      const p = 3 * indices[j],
        w = 3 * j;
      a += weights[w] * x[p];
      b += weights[w + 1] * x[p + 1];
      c += weights[w + 2] * x[p + 2];
    }
    y[3 * i] = a;
    y[3 * i + 1] = b;
    y[3 * i + 2] = c;
  }
  return y;
}
function maxAbs(a) {
  let v = 0;
  for (const x of a) v = Math.max(v, Math.abs(x));
  return v;
}
export function feedbackEnvelope(rows) {
  const start = performance.now(),
    terms = rows.reduce((n, r) => n + r.indices.length, 0);
  const largest = rows.reduce((n, r) => Math.max(n, r.indices.length), 0);
  // Outward dot-product error for nonnegative binary64 coefficients. Accounts
  // for rounding of both multiplications and additions, including underflow.
  const gamma = (2 * largest + 8) * Number.EPSILON;
  let w = new Float64Array(rows.length * 3).fill(1);
  for (let pass = 1; pass <= 8; pass++) {
    const kw = product(rows, w);
    let margin = Infinity;
    for (let i = 0; i < w.length; i++)
      margin = Math.min(margin, w[i] - kw[i] * (1 + gamma) - Number.MIN_VALUE * (2 * largest + 1));
    if (margin > 0.4 || (pass === 8 && margin > 0))
      return {
        w,
        margin: margin * (1 - 2 * Number.EPSILON),
        gamma,
        terms,
        passes: pass,
        setupMs: performance.now() - start,
      };
    for (let i = 0; i < w.length; i++) w[i] = 1 + kw[i];
  }
}

// Remove a homogeneous component from an archived fixed point while retaining
// every unaffected equation's original balance. Certify against all donor rows.
export function closedNominalResponse(rows, nominal, fixed, tolerance, options = {}) {
  const envelope = options.envelope ?? feedbackEnvelope(rows);
  if (!envelope || !fixed.size) return;
  const start = performance.now(), drive = new Float64Array(nominal.length);
  for (const i of fixed) {
    if (rows[i].indices.length) throw Error('Closed receiving equation still has donors');
    for (let k = 0; k < 3; k++) drive[3 * i + k] = -nominal[3 * i + k];
  }
  let x = options.guess ?? drive.slice();
  if(x.length!==drive.length || !x.every(Number.isFinite))return;
  for(const i of fixed)x.set(drive.subarray(3*i,3*i+3),3*i);
  const envelopePasses=options.envelope?0:envelope.passes;
  const peak = maxAbs(drive), maxWeight = maxAbs(envelope.w);
  for (let pass = 1; pass <= (options.maxProducts??96); pass++) {
    const next = product(rows, x), residual = [0, 0, 0], magnitude = maxAbs(x);
    if (options.work) options.work.products = pass;
    for (let i = 0; i < x.length; i++) {
      next[i] += drive[i];
      const round = envelope.gamma * (envelope.w[i] * magnitude + peak + Math.abs(x[i])) + 1e-265;
      residual[i % 3] = Math.max(residual[i % 3], Math.abs(next[i] - x[i]) + round);
    }
    const bound = residual.map(v => v * maxWeight / envelope.margin * (1 + 16 * Number.EPSILON));
    if (Math.max(...bound) <= tolerance) return { delta: x, bound, residual, products: pass,
      envelopePasses, multiplyAdds: 3 * envelope.terms * (pass + envelopePasses),
      scratchBytes:3*drive.byteLength, ms: performance.now() - start + (options.envelope?0:envelope.setupMs) };
    x = next;
  }
}

function columnResidual(rows,ids,envelope,response) {
  const n=response.length;
      const projected = product(rows, response);
      const forcing = new Set(ids),
        residual = [0, 0, 0],
        absMax = maxAbs(response);
      // Full K is nonnegative. |roundoff(Kx)| <= gamma K1 ||x||∞.
      // K1 <= Kw since w>=1, and Kw < w by the certified margin.
      for (let i = 0; i < n; i++) {
        const drive = Number(forcing.has(Math.floor(i / 3)));
        const rounding = envelope.gamma * (1 + envelope.w[i] * absMax + Math.abs(response[i]));
        residual[i % 3] = Math.max(residual[i % 3], Math.abs(response[i] - projected[i] - drive) + rounding);
      }
      const bound = residual.map(
        (r) => ((r * maxAbs(envelope.w)) / envelope.margin) * (1 + 4 * Number.EPSILON),
      );
  return {bound,residual};
}

// The stored column and the change-of-source recurrence have different
// proofs. Check the physical unit drive here. A varying input through the
// recurrence always receives its own all-row residual in regionSourceResponse.
export function restoreRegionFeedback(rows,ids,envelope,saved,tolerance=1e-7) {
  const start=performance.now(),n=rows.length*3;
  if(!saved || saved.ids?.length!==ids.length || !ids.every((v,j)=>v===saved.ids[j]))return;
  const {response,dimension,recurrence}=saved, {h,polynomial}=recurrence??{};
  if(!(response instanceof Float64Array) || response.length!==n || !response.every(Number.isFinite) ||
    !Number.isSafeInteger(dimension) || dimension<1 || dimension>32 ||
    polynomial?.length!==3 || !polynomial.every(p=>p instanceof Float64Array && p.length>=1 && p.length<=dimension && p.every(Number.isFinite)) ||
    h?.length!==3 || !h.every(m=>m.length>=dimension+1 && m.every(r=>r instanceof Float64Array && r.length>=dimension && r.every(Number.isFinite))))return;
  const {bound,residual}=columnResidual(rows,ids,envelope,response);
  if(!bound.every(v=>Number.isFinite(v)&&v<=tolerance))return;
  return {response,dimension,recurrence,ids,bound,residual,restored:true,products:1,factors:0,
    projections:0,bytes:response.byteLength,scratchBasisBytes:n*8,ms:performance.now()-start};
}

// Arnoldi on the geometry impulse yields a rational projected resolvent.
// Reorthogonalize each channel. There is no truncation of light paths at a
// chosen depth. Publication must check the error of the full fixed point.
export function prepareRegionFeedback(rows, ids, envelope, { maxModes = 12, tolerance = 1e-8 } = {}) {
  if (!envelope || !ids.length) return;
  const start = performance.now(),
    n = 3 * rows.length,
    first = new Float64Array(n);
  const norm = Math.sqrt(ids.length);
  for (const i of ids) first.fill(1 / norm, 3 * i, 3 * i + 3);
  const basis = [first],
    h = Array.from({ length: 3 }, () =>
      Array.from({ length: maxModes + 1 }, () => new Float64Array(maxModes)),
    );
  const channels = [true, true, true];
  let products = 0,
    factors = 0,
    projections = 0;
  for (let m = 0; m < maxModes; m++) {
    const v = product(rows, basis[m]);
    products++;
    for (let pass = 0; pass < 2; pass++)
      for (let j = 0; j <= m; j++) {
        const q = basis[j],
          dot = [0, 0, 0];
        for (let i = 0; i < n; i += 3) for (let k = 0; k < 3; k++) dot[k] += v[i + k] * q[i + k];
        for (let k = 0; k < 3; k++) h[k][j][m] += dot[k];
        for (let i = 0; i < n; i += 3) for (let k = 0; k < 3; k++) v[i + k] -= dot[k] * q[i + k];
        projections += n;
      }
    const scale = [0, 0, 0];
    for (let i = 0; i < n; i += 3) for (let k = 0; k < 3; k++) scale[k] += v[i + k] ** 2;
    for (let k = 0; k < 3; k++) {
      scale[k] = Math.sqrt(scale[k]);
      h[k][m + 1][m] = scale[k];
      channels[k] = channels[k] && scale[k] > 1e-14;
    }
    // Check the full equation at increasing subspace dimensions, or whenever
    // a channel's Krylov space closes exactly.
    if (m + 1 === maxModes || (m + 1) % 4 === 0 || channels.some((x) => !x)) {
      const response = new Float64Array(n),
        polynomial = [];
      for (let k = 0; k < 3; k++) {
        let dim = m + 1;
        for (let j = 0; j < m; j++)
          if (h[k][j + 1][j] <= 1e-14) {
            dim = j + 1;
            break;
          }
        const matrix = Array.from({ length: dim }, (_, i) =>
          Float64Array.from({ length: dim }, (_, j) => Number(i === j) - h[k][i][j]),
        );
        const rhs = new Float64Array(dim);
        rhs[0] = norm;
        const y = factorSystem(matrix)(rhs);
        polynomial.push(Float64Array.from(y, (x) => x / norm));
        factors++;
        for (let j = 0; j < dim; j++) for (let i = k; i < n; i += 3) response[i] += y[j] * basis[j][i];
      }
      const {residual,bound}=columnResidual(rows,ids,envelope,response);
      products++;
      if (Math.max(...bound) <= tolerance || m + 1 === maxModes || channels.every((x) => !x))
        return {
          response,
          recurrence: { h, polynomial },
          ids,
          bound,
          residual,
          dimension: m + 1,
          products,
          factors,
          projections,
          bytes: response.byteLength,
          scratchBasisBytes: (m + 2) * n * 8,
          ms: performance.now() - start,
        };
    }
    for (let i = 0; i < n; i++) v[i] = channels[i % 3] ? v[i] / scale[i % 3] : 0;
    basis.push(v);
  }
}

// Evaluate the same geometry-derived polynomial on a different source
// distribution. Full-row residual certification is independent of the
// arithmetic conditioning of the polynomial recurrence.
export function regionSourceResponse(rows, recurrence, input, mean, drive, envelope, fixedRows) {
  const start = performance.now(),
    { h, polynomial } = recurrence;
  const rank = Math.max(...polynomial.map((x) => x.length)),
    basis = [input],
    out = mean.slice();
  let scaleAdds = 0;
  for (let j = 0; j < rank; j++) {
    const q = basis[j];
    for (let k = 0; k < 3; k++)
      if (j < polynomial[k].length) {
        for (let i = k; i < q.length; i += 3) out[i] += polynomial[k][j] * q[i];
        scaleAdds += q.length / 3;
      }
    if (j + 1 === rank) break;
    const v = product(rows, q);
    for (let k = 0; k < 3; k++) {
      if (j + 1 >= polynomial[k].length) {
        for (let i = k; i < v.length; i += 3) v[i] = 0;
        continue;
      }
      for (let m = 0; m <= j; m++) {
        const a = h[k][m][j],
          prev = basis[m];
        for (let i = k; i < v.length; i += 3) v[i] -= a * prev[i];
        scaleAdds += v.length / 3;
      }
      const scale = h[k][j + 1][j];
      for (let i = k; i < v.length; i += 3) v[i] /= scale;
    }
    basis.push(v);
  }
  // These effective equations have an empty donor row. Set their solution
  // exactly before certifying the residual on all other coupled rows.
  for (const i of fixedRows ?? []) out.set(drive.subarray(3 * i, 3 * i + 3), 3 * i);
  const transfer = product(rows, out),
    residual = [0, 0, 0],
    peak = maxAbs(out);
  for (let i = 0; i < out.length; i++) {
    const rounding = envelope.gamma * (Math.abs(drive[i]) + Math.abs(out[i]) + envelope.w[i] * peak) + 1e-100;
    residual[i % 3] = Math.max(residual[i % 3], Math.abs(out[i] - transfer[i] - drive[i]) + rounding);
  }
  const bound = residual.map((v) => ((v * maxAbs(envelope.w)) / envelope.margin) * (1 + 4 * Number.EPSILON));
  return {
    out,
    stats: {
      rank,
      products: rank,
      scaleAdds,
      residual,
      bound,
      ms: performance.now() - start,
      sparseMultiplyAdds: rank * 3 * envelope.terms,
      scratchBytes: (rank + 4) * input.byteLength,
    },
  };
}

// All independently signed source errors supported on a geometry class are
// dominated by its positive unit drive. Every truncated prefix is completed
// by a supersolution for the remaining tail, including all outside equations.
export function supportedErrorGain(rows, ids, envelope, passes = 8) {
  if (!envelope || !ids.length) return;
  const start = performance.now(),
    source = new Float64Array(3 * rows.length);
  for (const i of ids) source.fill(1, 3 * i, 3 * i + 3);
  const response = positiveResponseBound(rows, source, envelope, passes);
  return { ...response, gain: response.maximum, sites: ids.length, ms: performance.now() - start };
}

// Bound all orders of feedback from a nonnegative channelwise drive envelope.
export function positiveResponseBound(rows, source, envelope, passes = 8) {
  const start = performance.now();
  let x = source.slice(),
    best = Infinity;
  for (let step = 0; step < passes; step++) {
    const next = product(rows, x);
    let tail = 0;
    for (let j = 0; j < x.length; j++) {
      next[j] = (source[j] + next[j] * (1 + envelope.gamma) + 1e-265) * (1 + 4 * Number.EPSILON);
      tail = Math.max(tail, (next[j] - x[j]) * (1 + 4 * Number.EPSILON));
    }
    let maximum = 0;
    for (let j = 0; j < x.length; j++)
      maximum = Math.max(maximum, x[j] + (tail / envelope.margin) * envelope.w[j]);
    best = Math.min(best, maximum * (1 + 16 * Number.EPSILON));
    x = next;
  }
  return {
    maximum: best,
    ms: performance.now() - start,
    sparseProducts: passes,
    multiplyAdds: passes * 3 * envelope.terms,
    scratchBytes: 3 * source.byteLength,
  };
}

// A simultaneous error budget for an entire physical source family. With
// U >= K U >= 0 and max U <= 1, every source error |e| <= (I-K)U is
// transported to at most one, including paths outside the family. Shape U
// with the receiving sites held at unit amplitude, then certify all rows.
export function supportedDriveBudgets(rows,ids,envelope,{passes=16,seed,saveSeed}={}){
  if(!ids.length || !envelope)return;
  const start=performance.now(),n=3*rows.length,sites=new Set(ids);
  let x=new Float64Array(n);
  const seeded=seed?.length===n && seed.every(v=>Number.isFinite(v) && v>=0 && v<=16);
  if(seeded)x.set(seed);
  else for(const i of sites)x.fill(1,3*i,3*i+3);
  const products=seeded?1:passes;
  for(let j=1;j<products;j++){
    x=product(rows,x);
    for(const i of sites)for(let k=0;k<3;k++)x[3*i+k]=Math.max(1,x[3*i+k]);
  }
  saveSeed?.(x);
  const kx=product(rows,x);
  let defect=0;
  for(let j=0;j<n;j++)defect=Math.max(defect,kx[j]*(1+envelope.gamma)-x[j]+1e-260);
  // The previously verified positive margin of w-Kw covers this defect.
  const correction=(defect+1e-14)*(1+8*Number.EPSILON)/envelope.margin;
  let peak=0;
  for(let j=0;j<n;j++)peak=Math.max(peak,x[j]+correction*envelope.w[j]);
  peak=peak*(1+8*Number.EPSILON)+1e-260;
  const budgets=new Float64Array(n);
  for(const i of sites)for(let k=0;k<3;k++){
    const j=3*i+k;
    const slack=x[j]-kx[j]*(1+envelope.gamma)+correction*envelope.margin;
    budgets[j]=Math.max(0,(slack-1e-13*(1+x[j]+kx[j]+correction*envelope.margin))/peak);
  }
  return {budgets,ms:performance.now()-start,seeded:!!seeded,sparseProducts:products,multiplyAdds:products*3*envelope.terms,
    bytes:budgets.byteLength,peak,defect,correction};
}

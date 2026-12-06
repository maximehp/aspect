// Each registration stops at the next smooth scattering event. Delta interfaces
// compose directional pullbacks. The matrix closes every modeled return loop.
import { dielectric } from '../optical-operations.js';
import { apertures, apertureValue, paneTransmission } from './aperture.js';
import { buildBasis, surfaceWeights, volumeChord } from './basis.js';
import {
  add,
  at,
  cross,
  dot,
  firstHit,
  frame,
  geometry,
  mul,
  reflect,
  scale,
  span,
  sub,
  unit,
} from './geometry.js';
import { roundedNormal } from './rounded-field.js';
import { ggx, ltcTransform } from './gloss.js';
const black = () => [0, 0, 0],
  white = () => [1, 1, 1];
const gain = (a, b) => {
  for (let k = 0; k < 3; k++) a[k] += b[k];
};
function seedStream(seed) {
  let s = seed >>> 0;
  return () => {
    s = (Math.imul(s, 1664525) + 1013904223) >>> 0;
    return (s + 0.5) / 4294967296;
  };
}
function radical(i) {
  i = ((i >>> 16) | (i << 16)) >>> 0;
  i = (((i & 0x00ff00ff) << 8) | ((i >>> 8) & 0x00ff00ff)) >>> 0;
  i = (((i & 0x0f0f0f0f) << 4) | ((i >>> 4) & 0x0f0f0f0f)) >>> 0;
  i = (((i & 0x33333333) << 2) | ((i >>> 2) & 0x33333333)) >>> 0;
  return ((((i & 0x55555555) << 1) | ((i >>> 1) & 0x55555555)) >>> 0) / 4294967296;
}
function cap(dir, cosine, phi) {
  const [u, v] = frame(dir),
    s = Math.sqrt(Math.max(0, 1 - cosine * cosine));
  return at(at(scale(dir, cosine), u, s * Math.cos(phi)), v, s * Math.sin(phi));
}
function refractedCap(g, p, initial, lamp, owner) {
  let d = initial;
  function landing(dir) {
    let origin = p,
      previous = owner,
      events = 0;
    for (;;) {
      const den = dot(lamp.n, dir),
        t = dot(lamp.n, sub(lamp.center, origin)) / den;
      const hit = firstHit(g, origin, dir, previous);
      if (!hit || (t > 0 && t < hit.t)) {
        if (!events || t <= 0 || Math.abs(den) < 1e-8) return null;
        const q = sub(at(origin, dir, t), lamp.center);
        return [dot(lamp.u, q), dot(lamp.v, q)];
      }
      // This proposal models transmitted paths only. The base proposal still
      // covers every direction, including paths with internal reflections.
      if (events++ > 2 * g.shapes.length) return null;
      const s = hit.shape,
        op = dielectric(dir, hit.n, 1, s.m.ior);
      if (!op.transmitted) return null;
      dir = op.transmitted;
      origin = hit.point;
      previous = s.index;
    }
  }
  for (let iter = 0; iter < 8; iter++) {
    const center = landing(d);
    if (!center) return null;
    const [u, v] = frame(d),
      step = 1e-4,
      x = landing(unit(at(d, u, step))),
      y = landing(unit(at(d, v, step)));
    if (!x || !y) return null;
    const a = (x[0] - center[0]) / step,
      b = (y[0] - center[0]) / step,
      c = (x[1] - center[1]) / step,
      h = (y[1] - center[1]) / step;
    const det = a * h - b * c;
    if (Math.abs(det) < 1e-10) return null;
    const radius = Math.hypot(...sub(lamp.vertices[0], lamp.center));
    if (Math.hypot(...center) < 0.05 * radius) {
      const spread = Math.min(0.95, (1.16 * radius * Math.hypot(a, b, c, h)) / Math.abs(det));
      const cos = 1 / Math.sqrt(1 + spread * spread);
      return { axis: d, cos, pdf: 1 / (2 * Math.PI * (1 - cos)) };
    }
    const du = (b * center[1] - h * center[0]) / det,
      dv = (c * center[0] - a * center[1]) / det;
    if (Math.hypot(du, dv) > 1) return null;
    d = unit(at(at(d, u, du), v, dv));
  }
  return null;
}
function proposals(g, row) {
  const caps = [];
  for (const s of [
    ...g.lamps,
    ...g.shapes.filter((s) => s.region && (s.radius || s === s.region.facets?.[0])),
  ]) {
    const reg = s.region,
      center = reg?.center ?? s.center,
      radius =
        s.radius ??
        (reg ? Math.hypot(...reg.half) : Math.max(...s.vertices.map((v) => Math.hypot(...sub(v, center)))));
    const delta = sub(center, row.p),
      dist = Math.hypot(...delta);
    if (dist <= radius * 1.002) continue;
    const cos = Math.sqrt(1 - (radius / dist) ** 2);
    caps.push({ axis: scale(delta, 1 / dist), cos, pdf: 1 / (2 * Math.PI * (1 - cos)) });
  }
  for (const lamp of g.lamps) {
    const d = unit(sub(lamp.center, row.p));
    if (g.interfaces.shapes.length) {
      const aim = refractedCap(g.interfaces, row.p, d, lamp, row.s?.index ?? -1);
      if (aim) caps.push(aim);
    }
    for (const b of g.shapes.filter((s) => s.radius)) {
      const axis = unit(sub(b.center, lamp.center)),
        hit = firstHit(g, at(b.center, axis, b.radius + 1e-7), axis);
      if (!hit || hit.shape === row.s || hit.shape.m.kind !== 'diffuse') continue;
      const delta = sub(hit.point, row.p),
        dist = Math.hypot(...delta),
        r = b.radius * 0.6;
      if (dist > r * 1.05) {
        const cos = Math.sqrt(1 - (r / dist) ** 2);
        caps.push({ axis: scale(delta, 1 / dist), cos, pdf: 1 / (2 * Math.PI * (1 - cos)) });
      }
    }
  }
  return caps;
}
function grazingLimit(g, row) {
  if (!row.s || row.s.fillet || row.s.m.kind !== 'diffuse') return 0;
  for (const f of g.shapes) {
    if (f === row.s || !f.vertices || f.m.kind !== 'diffuse' || Math.abs(dot(f.n, row.n)) < 0.99999) continue;
    const gap = dot(row.n, sub(f.center, row.p));
    if (gap <= 1e-8 || gap > 0.035 * Math.min(...f.max.map((v, i) => v - f.min[i]))) continue;
    const q = at(row.p, row.n, gap);
    const distances = f.sides.map((n, i) => dot(n, sub(q, f.vertices[i])));
    if (distances.some((d) => d < 0)) continue;
    const own = row.s.sides.map((n, i) => dot(n, sub(row.p, row.s.vertices[i])));
    return Math.min(0.65, Math.max(0.012, (2 * gap) / Math.max(gap, Math.min(...distances, ...own))));
  }
  return 0;
}
export function localDrive(g, paths, s, p, side, wo, recorder) {
  if (!s.bas) return black();
  if (s.fillet && side) return black();
  const n = s.fillet ? roundedNormal(s, p) : side ? scale(s.n, -1) : s.n,
    lobe = s.profile ? ltcTransform(n, wo, s.profile) : null;
  const previous=recorder?.read(s,p,side,wo,n,lobe);
  const value=previous??mul(s.rho, apertureValue(g, paths, p, n, s.index, lobe, undefined, recorder));
  recorder?.store(s,p,side,wo,value);
  return value;
}
export function settledEvaluator(g, paths, values, stats) {
  function discard(weight) {
    const term = Math.max(...weight);
    if (stats.discardedTerms) stats.discardedTerms.push(term);
    else stats.discardedBranchWeight += term;
  }
  // deposit(index, RGB weight) registers a linear functional during preparation,
  // and evaluates the identical expression against coefficients after settlement.
  function ray(p, d, weight, origin, skipAnalytic, deposit, rng, mode) {
    const cutoff = 1e-5 * Math.max(...weight);
    const result = black(),
      stack = [{ p, d, w: weight, origin, order: 0 }];
    while (stack.length) {
      let { p, d, w, origin, order } = stack.pop();
      for (;;) {
        const hit = firstHit(g, p, d, origin);
        const spans = [];
        for (const r of g.regions) {
          const v = span(r, p, d, hit?.t ?? Infinity);
          if (!v) continue;
          let start = v[0];
          if (r.displacedBy) {
            // A volume registration can start on either side of a material
            // boundary. Keep only the pieces actually occupied by the air.
            const cuts = [];
            for (const solid of r.displacedBy) {
              const cut = span(solid, p, d, v[1]);
              if (cut && cut[1] > start) cuts.push(cut);
            }
            cuts.sort((a, b) => a[0] - b[0]);
            for (const [a, b] of cuts) {
              if (a > start) spans.push({ r, a: start, b: a });
              start = Math.max(start, b);
            }
          }
          if (start < v[1]) spans.push({ r, a: start, b: v[1] });
        }
        spans.sort((a, b) => a.a - b.a);
        let end = 0;
        for (const { r, a, b } of spans) {
          if (a < end - 1e-7) throw Error('Overlapping mixed media require a common extinction domain');
          end = b;
          if (r.tetra) mode?.witness?.volume(r, p, d, a, b, w);
          const capture = mode?.supply;
          const supply = volumeChord(r, p, d, a, b, deposit && ((i, c, f) => deposit(i, c, w[c] * f)), true,
            capture && ((tet, j, c, f) => capture.volume(tet, j, c, w[c] * f)));
          for (let c = 0; c < 3; c++) {
            result[c] += w[c] * supply[c];
            w[c] *= Math.exp(-r.sigma[c] * (b - a));
          }
        }
        const analytic = skipAnalytic && (order <= 0 || (order === 1 && skipAnalytic !== 'volume'));
        if (!analytic && (!hit || hit.shape.le)) mode?.supply?.boundary(p, d, w, hit);
        if (!hit) break;
        const { shape: s, point: q, n, side } = hit;
        if (s.le && !side && !analytic)
          gain(result, mul(w, s.le));
        if (s.m.kind === 'mirror') {
          w = mul(w, s.m.reflectance);
          order = order < 0 ? 2 : order + 1;
          d = reflect(d, n);
        } else if (s.m.kind === 'thinGlass') {
          const T = paneTransmission(dot(d, n), s.m.ior),
            R = 1 - T;
          const reflected = reflect(d, n),
            through = mul(w, s.m.transmittance);
          // Only the path with exactly one straight transmission has its own aperture.
          const transmittedOrder = order === 0 ? -1 : 2;
          if (rng) {
            if (rng() < R) {
              d = reflected;
              order = 2;
            } else {
              w = through;
              order = transmittedOrder;
            }
          } else {
            const rw = scale(w, R);
            if (Math.max(...rw) > cutoff)
              stack.push({ p: q, d: reflected, w: rw, origin: s.index, order: 2 });
            w = scale(through, T);
            order = transmittedOrder;
          }
        } else if (s.m.kind === 'dielectric') {
          order = 2;
          const op = dielectric(d, n, 1, s.m.ior),
            eta = side ? s.m.ior : 1 / s.m.ior;
          // Every internal chord of a sphere strikes at the same incidence.
          // A trapped orbit in a source-free absorbing sphere has exactly zero supply.
          if (side && !op.transmitted && s.radius && s.region.scattering.every((x) => x === 0)) break;
          if (rng) {
            // Importance sample the delta distribution while building one row.
            if (rng() < op.R) d = op.reflected;
            else {
              d = op.transmitted;
              w = scale(w, eta * eta);
            }
          } else {
            if (op.transmitted) {
              const rw = scale(w, op.R),
                tw = scale(w, op.T * eta * eta);
              const small = op.R <= op.T ? { d: op.reflected, w: rw } : { d: op.transmitted, w: tw };
              const large = op.R <= op.T ? { d: op.transmitted, w: tw } : { d: op.reflected, w: rw };
              // Follow the smaller flux branch first. Every nested pending
              // sibling then halves the flux weight before the squared-index factor.
              if (Math.max(...small.w) > cutoff) {
                if (Math.max(...large.w) > cutoff)
                  stack.push({ p: q, d: large.d, w: large.w, origin: s.index, order });
                d = small.d;
                w = small.w;
              } else {
                discard(small.w);
                d = large.d;
                w = large.w;
              }
            } else d = op.reflected;
          }
        } else {
          if (s.bas) {
            const wo = scale(d, -1);
            mode?.witness?.surface(s, q, side, wo, w);
            const direct = localDrive(g, paths, s, q, side, wo, mode?.sources);
            mode?.supply?.surface(s, q, side, wo, w, direct);
            gain(result, mul(w, direct));
            if (deposit) surfaceWeights(s, side, q, wo, (i, f) => {
              for (let c = 0; c < 3; c++) deposit(i, c, w[c] * f);
            });
          }
          break;
        }
        p = q;
        origin = s.index;
        if (Math.max(...w) < cutoff) {
          discard(w);
          break;
        }
        // A unit-throughput periodic specular orbit needs a separate conserved
        // field. The ordinary authoring scope here has open, lossy interfaces.
        if (rng && order > 1 && rng() < 0.015) break;
        if (rng && order > 1) w = scale(w, 1 / 0.985);
      }
    }
    return result;
  }
  function radiance(p, d) {
    const indirect = black(),
      emission = ray(p, d, white(), -1, false, (i, c, w) => {
        indirect[c] += w * values[i * 3 + c];
      });
    return add(emission, indirect);
  }
  function surface(s, p, side, wo) {
    const out = localDrive(g, paths, s, p, side, wo);
    surfaceWeights(s, side, p, wo, (i, f) => {
      for (let c = 0; c < 3; c++) out[c] += f * values[i * 3 + c];
    });
    if (s.le && !side) gain(out, s.le);
    return out;
  }
  return { ray, radiance, surface, g, paths, values, stats };
}
export function register(field, row, count, seed, original = false, mode) {
  const { g } = field,
    capList = proposals(mode?.proposalField?.g ?? g, mode?.proposalRow ?? row),
    rng = seedStream(seed);
  const source = black(),
    map = new Map();
  function deposit(i, c, w) {
    let v = map.get(i);
    if (!v) {
      v = black();
      map.set(i, v);
    }
    v[c] += w;
  }
  const { s, n, wo } = row,
    isGloss = s?.profile;
  const components = [{ kind: 'base', weight: capList.length ? 0.5 : 1 }];
  for (const c of capList) components.push({ ...c, kind: 'cap', weight: 0.5 / capList.length });
  const maxCos = grazingLimit(g, row);
  if (maxCos) {
    components.forEach((c) => (c.weight *= 0.7));
    components.push({ kind: 'grazing', weight: 0.3 });
  }
  if (isGloss) {
    components.forEach((c) => (c.weight *= 0.65));
    components.push({ kind: 'ggx', weight: 0.35 });
  }
  let allocated = 0,
    cumulative = 0;
  for (const c of components) {
    cumulative += c.weight;
    c.count = Math.round(count * cumulative) - allocated;
    allocated += c.count;
    c.mass = c.count / count;
  }
  const ggxPdf = (d) => {
    if (!isGloss) return 0;
    const sum = add(d, wo),
      len = Math.hypot(...sum);
    if (len < 1e-10) return 0;
    const h = scale(sum, 1 / len),
      ch = dot(n, h),
      vh = dot(wo, h),
      a = s.m.roughness ** 2;
    return ch > 0 && vh > 0 ? (a * ch) / (4 * Math.PI * vh * (1 + (a - 1) * ch * ch) ** 2) : 0;
  };
  const skipAnalytic = !original && (s ? true : row.r?.knownDirect && (g.panes?.length ? 'volume' : true));
  for (const component of components) {
    const delta = rng();
    for (let i = 0; i < component.count; i++) {
      mode?.sources?.direction();
      const u = (i + 0.5) / component.count,
        v = (radical(i) + delta) % 1,
        phi = 2 * Math.PI * v;
      let d;
      if (component.kind === 'base') d = cap(n ?? [0, 1, 0], n ? Math.sqrt(u) : 2 * u - 1, phi);
      else if (component.kind === 'grazing') d = cap(n, maxCos * Math.sqrt(u), phi);
      else if (component.kind === 'ggx') {
        const h = cap(n, 1 / Math.sqrt(1 + (s.m.roughness ** 2 * u) / (1 - u)), phi);
        if (dot(wo, h) <= 0) continue;
        d = reflect(scale(wo, -1), h);
      } else d = cap(component.axis, 1 - u * (1 - component.cos), phi);
      const cosine = n ? dot(d, n) : 1;
      if (cosine <= 0) continue;
      const base = n ? cosine / Math.PI : 1 / (4 * Math.PI);
      let pdf = 0;
      for (const c of components) {
        if (c.kind === 'base') pdf += c.mass * base;
        else if (c.kind === 'grazing') {
          if (cosine <= maxCos) pdf += (c.mass * base) / (maxCos * maxCos);
        } else if (c.kind === 'ggx') pdf += c.mass * ggxPdf(d);
        else if (dot(c.axis, d) >= c.cos) pdf += c.mass * c.pdf;
      }
      const kernel = isGloss ? ggx(n, wo, d, s.m.roughness) : base;
      const w = scale(s ? s.rho : white(), kernel / (count * pdf));
      gain(source, field.ray(row.p, d, w, s?.index ?? -1, skipAnalytic, mode?.sourceOnly ? mode.witness?.depositForDirection?.() : deposit, rng, mode));
    }
  }
  return { source, terms: [...map] };
}
export function mixedSystem(room, tables, previousPlanes, splitContacts = true, retainVolumeSupply = false) {
  const start = performance.now(),
    g = geometry(room, previousPlanes),
    paths = apertures(g);
  g.retainVolumeSupply = retainVolumeSupply;
  const rows = buildBasis(g, tables, { splitContacts });
  g.interfaces = { interfacesOnly: true, shapes: g.shapes.filter((s) => s.m.kind === 'dielectric') };
  const values = new Float64Array(rows.length * 3);
  const stats = {
    reusedPlanes: g.reusedPlanes,
    builtPlanes: g.builtPlanes,
    coordinates: rows.length,
    splitContacts,
    oneLegIntegrations: 0,
    collectiveSolves: 1,
    discardedBranchWeight: 0,
  };
  const field = settledEvaluator(g, paths, values, stats);
  return { ...field, rows, start };
}

export function registerRow(system, i, samples, seed, mode) {
  if(system.sourceRecorder){system.sourceRecorder.begin(i);mode={...mode,sources:system.sourceRecorder};}
  const { source, terms } = register(system, system.rows[i], samples, seed + Math.imul(65537, system.rows[i].seedIndex ?? i), false, mode);
  return {source, ...packDonorTerms(terms)};
}

export function packDonorTerms(terms) {
  const indices = new Uint32Array(terms.length),
    weights = new Float64Array(3 * terms.length);
  for (let j = 0; j < terms.length; j++) {
    indices[j] = terms[j][0];
    weights.set(terms[j][1], 3 * j);
  }
  return { indices, weights };
}

export function settleMixed(field, equations, samples) {
  const { rows, values, stats, start } = field;
  stats.oneLegIntegrations = rows.length * samples;
  stats.registrationMs = performance.now() - start;
  const solve = performance.now();
  let residual = Infinity,
    iterations = 0;
  const next = new Float64Array(values.length);
  while (residual > 1e-9) {
    residual = 0;
    for (let i = 0; i < rows.length; i++) {
      const { source, indices, weights } = equations[i];
      for (let c = 0; c < 3; c++) {
        let x = source[c];
        for (let j = 0; j < indices.length; j++) x += weights[j * 3 + c] * values[indices[j] * 3 + c];
        next[3 * i + c] = x;
        residual = Math.max(residual, Math.abs(x - values[3 * i + c]));
      }
    }
    values.set(next);
    if (++iterations > 1500 || !Number.isFinite(residual)) throw Error('Mixed equilibrium did not converge');
  }
  Object.assign(stats, {
    residual,
    iterations,
    solveMs: performance.now() - solve,
    terms: equations.reduce((s, e) => s + e.indices.length, 0),
    coefficientBytes: values.byteLength,
    preparationMs: performance.now() - start,
  });
  return { ...field, rows };
}

export function prepareMixed(room, tables, { samples = 1024, seed = 1949, previousPlanes } = {}) {
  const field = mixedSystem(room, tables, previousPlanes);
  return settleMixed(
    field,
    field.rows.map((row, i) => registerRow(field, i, samples, seed)),
    samples,
  );
}

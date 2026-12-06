// A straight segment between two points of a convex box stays in that box.
// Enclose every scattering event, interface, stationary occluder and medium.
// Absorbing emitters strictly outside can change the boundary drive, including
// occultation of a second emitter, on any order of interior scattering.
import { dot, firstHit, geometry, rectVertices, reflectPoint, sub } from './geometry.js';
import { apertures, apertureValue } from './aperture.js';
import { localDrive, registerRow, settledEvaluator } from './transport.js';

import { exteriorChange } from './exterior-source-change.js';
export { exteriorChange };
const equal = (a, b) => JSON.stringify(a) === JSON.stringify(b);
const emitter = (s) => s.vertices && s.le && s.m.kind === 'diffuse' && s.m.color.every((x) => x === 0);
function extent(g) {
  const low = [Infinity, Infinity, Infinity],
    high = low.map((x) => -x);
  function include(p) {
    for (let k = 0; k < 3; k++) {
      low[k] = Math.min(low[k], p[k]);
      high[k] = Math.max(high[k], p[k]);
    }
  }
  for (const s of g.shapes) {
    if (emitter(s)) continue;
    if (s.vertices) s.vertices.forEach(include);
    else if (s.bounds) {
      include(s.bounds.min);
      include(s.bounds.max);
    } else for (const sign of [-1, 1]) include(s.center.map((x) => x + sign * s.radius));
  }
  for (const r of g.regions) for (const sign of [-1, 1]) include(r.center.map((x, k) => x + sign * r.half[k]));
  return { low, high };
}
function margin(box, vertices) {
  return Math.max(
    ...box.low.flatMap((x, k) => [
      x - Math.max(...vertices.map((v) => v[k])),
      Math.min(...vertices.map((v) => v[k])) - box.high[k],
    ]),
  );
}
function boxOf(s) {
  if (s.vertices) return [0, 1, 2].map((k) => s.vertices.map((p) => p[k]));
  if (s.bounds) return s.center.map((_, k) => [s.bounds.min[k], s.bounds.max[k]]);
  return s.center.map((v, k) => [v - (s.half?.[k] ?? s.radius), v + (s.half?.[k] ?? s.radius)]);
}
// A zero-thickness source may also lie in a supporting plane. Its swept
// footprint must miss every interaction touching that plane. A chord that
// lies entirely in the plane has zero transverse intersection with the sheet.
function onClearSupport(g, box, vertices, tol) {
  return box.low.some((_, k) =>
    [box.low[k], box.high[k]].some(
      (z) =>
        vertices.every((p) => p[k] === z) &&
        [...g.shapes.filter((s) => !emitter(s)), ...g.regions].every((s) => {
          const ranges = boxOf(s);
          return (
            Math.min(...ranges[k]) > z + tol ||
            Math.max(...ranges[k]) < z - tol ||
            ranges.some(
              (xs, j) =>
                j !== k &&
                (Math.min(...xs) > Math.max(...vertices.map((p) => p[j])) + tol ||
                  Math.max(...xs) < Math.min(...vertices.map((p) => p[j])) - tol),
            )
          );
        }),
    ),
  );
}
export function exteriorCertificate(g, previous, next) {
  const change = previous === next ? { colors: [] } : exteriorChange(previous, next);
  if (!change) return;
  const { moved } = change,
    box = extent(g),
    ids = g.shapes.filter(emitter).map((s) => s.index);
  if (!ids.length || !box.low.every(Number.isFinite) || (moved !== undefined && !ids.includes(moved))) return;
  const sweeps = ids.map((i) =>
    i === moved ? [...g.shapes[i].vertices, ...rectVertices(next.rectangles[i])] : g.shapes[i].vertices,
  );
  const distances = sweeps.map((v) => margin(box, v));
  const tol = Math.max(
    1e-8,
    64 *
      Number.EPSILON *
      Math.max(1, ...box.low.map(Math.abs), ...box.high.map(Math.abs), ...sweeps.flat(2).map(Math.abs)),
  );
  if (!distances.every((x, j) => x > tol || onClearSupport(g, box, sweeps[j], tol))) return;
  if (moved !== undefined) {
    const body = g.shapes[moved],
      swept = sweeps[ids.indexOf(moved)];
    for (const i of ids) {
      const other = g.shapes[i];
      if (i === moved || Math.abs(dot(body.n, other.n)) < 1 - 16 * Number.EPSILON) continue;
      const heights = swept.map((p) => dot(other.n, sub(p, other.center)));
      if (Math.min(...heights) > tol || Math.max(...heights) < -tol) continue;
      const separated = [...other.sides, ...body.sides].some((axis) => {
        const a = swept.map((v) => dot(axis, v)),
          b = other.vertices.map((v) => dot(axis, v));
        return Math.min(...a) > Math.max(...b) + tol || Math.min(...b) > Math.max(...a) + tol;
      });
      if (!separated) return;
    }
  }
  // A non-exterior emitting material contributes a fixed endpoint term.
  if (change.colors.some((i) => !ids.includes(i))) return;
  return { ...change, box, ids, distances };
}

// From an outward supporting face every positive-cosine direction leaves
// the entire interior. Direct emission is already the local aperture term.
// The registered remainder, including all higher returns, is exactly zero.
export function unsupportedReturnSides(g, certificate) {
  const empty = new Set();
  for (const s of g.shapes) {
    if (!s.bas || s.fillet || !s.vertices) continue;
    for (const [k, v] of s.n.entries()) {
      if (Math.abs(v) !== 1 || s.n.some((x, j) => j !== k && x !== 0)) continue;
      for (const side of [0, 1]) {
        const sign = side ? -v : v,
          plane = sign > 0 ? certificate.box.high[k] : certificate.box.low[k];
        if (s.vertices.every((p) => p[k] === plane)) empty.add(2 * s.index + side);
      }
    }
  }
  return empty;
}

// The incidence sites below are the original one-sided physical points. The
// P2 limiter must act on the new combined supply at each edge midpoint.
function bindMedium(old, r, g, paths, work) {
  if (!old.tetra) return;
  if (!old.knownDirect) {
    r.tetra = old.tetra;
    r.tree = old.tree;
    return;
  }
  const layout = old.supplyLayout;
  if (!layout) throw Error('Missing registered volume supply coordinates');
  const values = layout.points.map((p) => apertureValue(g, paths, p, null, -1));
  work.volumeSupplyReads += values.length;
  r.knownDirect = true;
  r.supplyLayout = layout;
  const replacements = new Map();
  r.tetra = old.tetra.map((t, i) => {
    const valuesAt = (j) => values[layout.indices[10 * i + j]];
    const direct = Array.from({ length: 4 }, (_, j) => valuesAt(j)),
      curve = [];
    for (let j = 0; j < 3; j++)
      for (let k = j + 1; k < 4; k++) {
        const mid = valuesAt(4 + curve.length);
        curve.push(
          mid.map((v, c) => {
            const avg = (direct[j][c] + direct[k][c]) * 0.5;
            return 2 * (Math.max(0, 2 * v - avg) - avg);
          }),
        );
      }
    const next = { ...t, direct, curve };
    replacements.set(t, next);
    return next;
  });
  r.tree = old.tree.map((n) => (n.tet ? { ...n, tet: replacements.get(n.tet) } : n));
}
export function bindExteriorField(base, previous, next) {
  const start = performance.now(),
    certificate = exteriorCertificate(base.g, previous, next);
  if (!certificate) return;
  const g = geometry(next, base.g.planes),
    paths = apertures(g);
  const work = { volumeSupplyReads: 0 };
  for (const s of g.shapes) {
    const old = base.g.shapes[s.index];
    for (const key of ['bas', 'rho', 'ku', 'kv', 'base', 'nd', 'profile'])
      if (old[key] !== undefined) s[key] = old[key];
  }
  const direct = paths.filter((path) => !path.mirror);
  for (const r of g.regions) bindMedium(base.g.regions[r.index], r, g, direct, work);
  g.interfaces = { interfacesOnly: true, shapes: g.shapes.filter((s) => s.m.kind === 'dielectric') };
  const rows = base.rows.map((row) => ({
    ...row,
    ...(row.s ? { s: g.shapes[row.s.index] } : { r: g.regions[row.r.index] }),
  }));
  const values = new Float64Array(3 * rows.length),
    stats = {
      ...work,
      coordinates: rows.length,
      oneLegIntegrations: 0,
      collectiveSolves: 0,
      discardedBranchWeight: 0,
      reusedPlanes: g.reusedPlanes,
      builtPlanes: g.builtPlanes,
    };
  const field = settledEvaluator(g, paths, values, stats);
  return {
    ...field,
    rows,
    start,
    basis: base,
    certificate,
    exterior: { shapes: certificate.ids.map((i) => g.shapes[i]) },
    bindMs: performance.now() - start,
  };
}

// Reduce each registered leg once to the terminal material, escaped ray or
// polynomial medium functional it reads. Surface and escape events carry
// RGB throughput after preceding extinction and specular interfaces.
export function exteriorRows(base, samples, seed) {
  const slots = new Map(),
    members = [];
  let layoutBytes = 0;
  for (const r of base.g.regions) {
    if (!r.supplyLayout) continue;
    const { indices } = r.supplyLayout,
      common = new Map();
    for (const [i, t] of r.tetra.entries()) {
      const address = new Uint32Array(10);
      const sites = indices.subarray(i * 10, i * 10 + 10);
      function bind(j, key) {
        if (!common.has(key)) {
          common.set(key, members.length);
          members.push([r.index, i, j]);
        }
        address[j] = common.get(key);
      }
      for (let j = 0; j < 4; j++) bind(j, sites[j]);
      let edge = 4;
      for (let a = 0; a < 3; a++)
        for (let b = a + 1; b < 4; b++) {
          const lo = Math.min(sites[a], sites[b]),
            hi = Math.max(sites[a], sites[b]);
          bind(edge, [lo, hi, sites[edge]].join('/'));
          edge++;
        }
      slots.set(t.slopes, address);
      layoutBytes += address.byteLength;
    }
  }
  // A side whose entire hemisphere misses both positions of the changed
  // emitter cannot see it, either as a light or as a blocker of another light.
  // Test the unfolded emitter too for every unsealed one-mirror source path.
  const states = new WeakMap(),
    reuse = new WeakMap();
  function state(f) {
    if (!states.has(f))
      states.set(f, {
        lights: f.g.lamps.map((s) => ({ vertices: s.vertices, rgb: [...s.le] })),
        enclosures: JSON.stringify(
          f.paths.map((p) => [
            p.owner,
            p.mirror?.index,
            p.pane?.index,
            p.enclosures,
            Boolean(p.sealedReflection),
          ]),
        ),
        folds: new Set(
          f.paths
            .filter((p) => p.mirror && !(p.sealedReflection && p.sealedReflection === p.back))
            .map((p) => p.mirror.index),
        ),
      });
    return states.get(f);
  }
  function stableSides(prior, field, work) {
    let byPrior = reuse.get(field);
    if (!byPrior) {
      byPrior = new Map();
      reuse.set(field, byPrior);
    }
    if (byPrior.has(prior)) return byPrior.get(prior);
    const current = state(field),
      cones = [];
    if (prior.enclosures !== current.enclosures) {
      const none = new Set();
      byPrior.set(prior, none);
      return none;
    }
    const folds = new Set([...prior.folds, ...current.folds]);
    for (const [i, a] of prior.lights.entries()) {
      const b = current.lights[i];
      if (equal(a, b)) continue;
      const points = [...a.vertices, ...b.vertices];
      cones.push(...points);
      for (const id of folds) for (const p of points) cones.push(reflectPoint(p, field.g.shapes[id]));
    }
    const stable = new Set();
    for (const s of field.g.shapes)
      if (s.bas && s.vertices) {
        for (const sign of [1, -1]) {
          const margin = 1e-10 * (1 + Math.max(...s.center.map(Math.abs), ...cones.flat().map(Math.abs)));
          if (cones.every((p) => s.vertices.every((v) => sign * dot(s.n, sub(p, v)) < -margin)))
            stable.add(2 * s.index + Number(sign < 0));
          work.sideProofs = (work.sideProofs ?? 0) + 1;
        }
      }
    byPrior.set(prior, stable);
    return stable;
  }
  function recorder(f = base) {
    const groups = new Map(),
      escape = [],
      moments = new Map(),
      constant = [0, 0, 0],
      prior = state(f);
    const supply = {
      surface(s, q, side, wo, w, direct) {
        const id = 2 * s.index + side;
        if (!groups.has(id)) groups.set(id, { sum: [0, 0, 0], terms: [] });
        const grp = groups.get(id);
        grp.terms.push(...q, ...wo, ...w);
        for (let k = 0; k < 3; k++) grp.sum[k] += w[k] * direct[k];
      },
      boundary(p, d, w, hit) {
        if (!hit || emitter(hit.shape)) escape.push(...p, ...d, ...w);
        else if (!hit.side) for (let c = 0; c < 3; c++) constant[c] += w[c] * hit.shape.le[c];
      },
      volume(t, j, c, weight) {
        const key = slots.get(t.slopes)[j];
        let v = moments.get(key);
        if (!v) {
          v = [0, 0, 0];
          moments.set(key, v);
        }
        v[c] += weight;
      },
    };
    return {
      supply,
      finish() {
        const medium = Float64Array.from(Array.from(moments, ([k, v]) => [k, ...v]).flat());
        const surface = [],
          sides = [];
        for (const [id, { sum, terms }] of groups) {
          sides.push(id, surface.length, terms.length, ...sum);
          for (const x of terms) surface.push(x);
        }
        return {
          prior,
          sides: Float64Array.from(sides),
          surface: Float64Array.from(surface),
          escape: Float64Array.from(escape),
          medium,
          constant,
        };
      },
    };
  }
  function prepare(i, field = base) {
    if (field !== base && field.basis !== base) throw Error('Exterior row belongs to another physical basis');
    const { supply, finish } = recorder(field);
    const equation = registerRow(field, i, samples, seed, {
      supply,
      proposalField: base,
      proposalRow: base.rows[i],
    });
    return { ...equation, ...finish() };
  }
  function read(row, field, work) {
    if (field.basis !== base) throw Error('Exterior supply belongs to another physical basis');
    const rgb = row.constant.slice(),
      { surface, escape, medium } = row;
    const stable = stableSides(row.prior, field, work);
    for (let j = 0; j < row.sides.length; j += 6) {
      const id = row.sides[j],
        start = row.sides[j + 1],
        count = row.sides[j + 2];
      if (stable.has(id)) {
        for (let c = 0; c < 3; c++) rgb[c] += row.sides[j + 3 + c];
        work.skippedMaterialReads = (work.skippedMaterialReads ?? 0) + count / 9;
        continue;
      }
      const body = field.g.shapes[Math.floor(id / 2)];
      for (let i = start; i < start + count; i += 9) {
        const value = localDrive(
          field.g,
          field.paths,
          body,
          surface.subarray(i, i + 3),
          id % 2,
          surface.subarray(i + 3, i + 6),
        );
        for (let c = 0; c < 3; c++) rgb[c] += value[c] * surface[i + 6 + c];
      }
      work.surfaceReads += count / 9;
    }
    for (let i = 0; i < escape.length; i += 9) {
      const hit = firstHit(field.exterior, escape.subarray(i, i + 3), escape.subarray(i + 3, i + 6));
      if (hit && !hit.side) for (let c = 0; c < 3; c++) rgb[c] += hit.shape.le[c] * escape[i + 6 + c];
    }
    for (let i = 0; i < medium.length; i += 4) {
      const [region, tet, j] = members[medium[i]];
      const t = field.g.regions[region].tetra[tet],
        value = j < 4 ? t.direct[j] : t.curve[j - 4];
      for (let c = 0; c < 3; c++) rgb[c] += medium[i + 1 + c] * value[c];
    }
    work.escapeTests += (escape.length / 9) * field.exterior.shapes.length;
    work.mediumMoments += medium.length / 4;
    return rgb;
  }
  return { prepare, recorder, read, stableSides, members, layoutBytes, distinctControls: members.length };
}

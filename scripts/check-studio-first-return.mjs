// Independent sampling is confined to this verifier. A cosine integral over the
// room checks the complete first return. A separate native area measurement uses
// spherical angles and lengths on the actual fillet, including all rounded areas.
import { readFileSync } from 'node:fs';
import assert from 'node:assert/strict';
import { exact, addQ, mulQ, subQ } from '../src/authored-scalar.js';
import { buildRoom } from '../src/room.js';
import { referenceGeometry, dot, scale, cross, unit, advance } from './reference-geometry.mjs';
import { studioStudies, sceneHash } from './studio-response-file.mjs';
const read = (file) => JSON.parse(readFileSync(file));
const [sources, curves, native] = process.argv.slice(2, 5).map(read);
const supplies = read('benchmarks/studio-supply.json').studies;
const sheets = read('benchmarks/studio-lamp-endpoints.json').studies;
function generator(seed) {
  return () => {
    seed ^= seed << 13;
    seed ^= seed >>> 17;
    seed ^= seed << 5;
    return ((seed >>> 0) + 0.5) / 4294967296;
  };
}
const minus = (a, b) => a.map((x, i) => x - b[i]);
const load = (s, d) => s.filter((v) => v.receiver === d.id && v.normal.every((x, k) => x === d.n[k]));
function nativeReference(room, geometry, dst, box, random) {
  const h = box.halfSize.map((x) => x - box.radius),
    r = box.radius;
  const index = room.rectangles.length + room.roundedBoxes.indexOf(box);
  let mean = 0,
    variance = 0,
    hits = 0;
  const count = 4096;
  for (let i = -1; i <= 1; i++)
    for (let j = -1; j <= 1; j++)
      for (let k = -1; k <= 1; k++) {
        const sign = [i, j, k],
          s = sign.map((v, l) => (v ? l : -1)).filter((l) => l >= 0),
          f = [0, 1, 2].filter((l) => !sign[l]);
        if (!s.length) continue;
        const area =
          s.length === 3
            ? (Math.PI * r * r) / 2
            : s.length === 2
              ? Math.PI * r * h[f[0]]
              : 4 * h[f[0]] * h[f[1]];
        let a = 0,
          b = 0;
        for (let q = 0; q < count; q++) {
          const g = [0, 0, 0];
          if (s.length === 1) g[s[0]] = sign[s[0]];
          else {
            const t = (Math.PI * random()) / 2,
              z = s.length === 3 ? random() : 0;
            g[s[0]] = Math.sqrt(1 - z * z) * Math.cos(t) * sign[s[0]];
            g[s[1]] = Math.sqrt(1 - z * z) * Math.sin(t) * sign[s[1]];
            if (s.length === 3) g[s[2]] = sign[s[2]] * z;
          }
          const x = sign.map((v, l) => (v ? v * h[l] + r * g[l] : (2 * random() - 1) * h[l]));
          const n = box.center.map((_, l) =>
            dot(
              g,
              box.axes.map((v) => v[l]),
            ),
          );
          const y = box.center.map(
            (v, l) =>
              v +
              dot(
                x,
                box.axes.map((t) => t[l]),
              ),
          );
          const A = minus(room.lightPosition, y),
            B = minus(dst.p, y);
          const a0 = dot(A, n),
            b0 = dot(B, n),
            c = -dot(B, dst.n);
          if (
            a0 <= 0 ||
            b0 <= 0 ||
            c <= 0 ||
            geometry.trace(y, A, index, true) ||
            geometry.trace(y, B, index, true)
          )
            continue;
          const v = (area * a0 * b0 * c) / (Math.PI * dot(A, A) ** 1.5 * dot(B, B) ** 2);
          hits++;
          a += v;
          b += v * v;
        }
        mean += a / count;
        variance += (b / count - (a / count) ** 2) / (count - 1);
      }
  return { mean, se: Math.sqrt(variance), hits, perFeature: count };
}
function roomReference(room, g, d, random) {
  const shapes = [...room.rectangles, ...room.roundedBoxes];
  const hits = new Map();
  const owner = room.rectangles.findIndex((x) => x.id === d.id);
  const id = owner >= 0 ? owner : room.rectangles.length + room.roundedBoxes.findIndex((x) => x.id === d.id);
  const X = unit(cross(Math.abs(d.n[0]) < 0.8 ? [1, 0, 0] : [0, 1, 0], d.n)),
    Y = cross(d.n, X);
  const mean = [0, 0, 0],
    square = [0, 0, 0],
    samples = 131072;
  for (let j = 0; j < samples; j++) {
    const u = random(),
      t = 2 * Math.PI * random(),
      a = Math.sqrt(u);
    const dir = advance(advance(scale(d.n, Math.sqrt(1 - u)), X, a * Math.cos(t)), Y, a * Math.sin(t));
    const [h, dist, f] = g.trace(d.p, dir, id);
    const hitName = shapes[h]?.id ?? '(escape)';
    hits.set(hitName, (hits.get(hitName) ?? 0) + 1);
    if (h < 0) continue;
    const p = advance(d.p, dir, dist),
      b = minus(room.lightPosition, p),
      z = dot(b, f.normal) * (dot(dir, f.normal) < 0 ? 1 : -1);
    const lampOn = room.lampRGB.some(Boolean) && z > 0 && !g.trace(p, b, h, true);
    const source = shapes[h];
    if (!lampOn && !source.emission) continue;
    const local = minus(p, source.center);
    for (let k = 0; k < 3; k++) {
      const emission = (source.emission ?? []).reduce(
        (a, t) => a + t.rgb[k] * t.powers.reduce((w, p, l) => w * local[l] ** p, 1),
        0,
      );
      const x =
        d.color[k] * (emission + (lampOn ? (f.color[k] * room.lampRGB[k] * z) / dot(b, b) ** 1.5 : 0));
      mean[k] += x;
      square[k] += x * x;
    }
  }
  return {
    samples,
    hits: Object.fromEntries(hits),
    mean: mean.map((x) => x / samples),
    se: square.map((x, k) => Math.sqrt(Math.max(0, x / samples - (mean[k] / samples) ** 2) / (samples - 1))),
  };
}
function apertureReference(scene, geometry, trace, receiver, p, random) {
  const mean = [0, 0, 0],
    variance = [0, 0, 0],
    samplesPerOwner = 131072;
  const owner = scene.rectangles.indexOf(receiver);
  let poweredHits = 0;
  for (const input of trace.inputs) {
    const j = scene.rectangles.findIndex((s) => s.id === input.source),
      source = scene.rectangles[j];
    const n = unit(cross(source.axisU, source.axisV)).map((x) => x * input.side);
    const points = input.vertices.map((v) =>
      v.map((x) => {
        const q = exact(x);
        return Number(q.n) / Number(q.d);
      }),
    );
    const bounds = [0, 1, 2].map((k) => [
      Math.min(...points.map((v) => v[k])),
      Math.max(...points.map((v) => v[k])),
    ]);
    const area = bounds.reduce((a, [l, h]) => a * (h === l ? 1 : h - l), 1);
    const sum = [0, 0, 0],
      square = [0, 0, 0];
    for (let t = 0; t < samplesPerOwner; t++) {
      const y = bounds.map(([l, h]) => l + (h - l) * random()),
        d = minus(y, p),
        b = minus(scene.lightPosition, y);
      const measure =
        (area * Math.max(0, dot(trace.normal, d)) * Math.max(0, -dot(n, d))) / (Math.PI * dot(d, d) ** 2);
      if (!measure || geometry.trace(p, d, owner, true)) continue;
      const lit = scene.lampRGB.some(Boolean) && dot(n, b) > 0 && !geometry.trace(y, b, j, true);
      if (!lit && !source.emission) continue;
      poweredHits++;
      for (let k = 0; k < 3; k++) {
        const emission = (source.emission ?? []).reduce(
          (f, term) =>
            f + term.rgb[k] * term.powers.reduce((v, e, l) => v * (y[l] - source.center[l]) ** e, 1),
          0,
        );
        const z =
          measure *
          receiver.color[k] *
          (emission + (lit ? (scene.lampRGB[k] * source.color[k] * dot(n, b)) / dot(b, b) ** 1.5 : 0));
        sum[k] += z;
        square[k] += z * z;
      }
    }
    for (let k = 0; k < 3; k++) {
      const v = sum[k] / samplesPerOwner;
      mean[k] += v;
      variance[k] += Math.max(0, square[k] / samplesPerOwner - v * v) / (samplesPerOwner - 1);
    }
  }
  return { mean, se: variance.map(Math.sqrt), samplesPerOwner, poweredHits };
}
const studies = [];
for (const [i, [study, edits]] of studioStudies.entries()) {
  const scene = buildRoom(edits),
    g = referenceGeometry(scene),
    signature = sceneHash(scene),
    random = generator(0xa510bf + i);
  assert(
    [sources[i], curves.studies[i], native.studies[i], sheets[i], supplies[i]].every(
      (d) => d.sceneHash === signature,
    ),
  );
  const measurements = [];
  for (const d of sources[i].receivers) {
    if (!scene.lampRGB.some(Boolean)) continue;
    const curved = load(curves.studies[i].measurements, d);
    const entries = load(sheets[i].areas, d);
    const fromNative = load(native.studies[i].values, d);
    assert.deepEqual([...entries, ...curved].map((x) => x.source).sort(), [...d.contributingPlanes].sort());
    assert.deepEqual(
      fromNative.map((x) => x.source).sort(),
      d.rows
        .filter((r) => r.status === 'natural charts')
        .map((r) => r.source)
        .sort(),
    );
    const rows = d.rows.map((r, j) => {
      const v = fromNative.find((t) => t.source === r.source);
      if (v) {
        const oracle = nativeReference(scene, g, d, scene.roundedBoxes[j], random);
        const scale = scene.lampRGB[0] * scene.roundedBoxes[j].color[0] * d.color[0];
        assert(
          Math.abs(v.numericalFirstReturn[0] - oracle.mean * scale) <= 7 * oracle.se * scale + 1e-13,
          JSON.stringify([study, d.id, d.n, r.source, v.numericalFirstReturn[0], oracle, scale]),
        );
        return {
          source: r.source,
          referenceRGB: v.numericalFirstReturn,
          analyticRGBInterval: v.spectralRGB,
          independentArea: oracle,
          activeFeatures: v.charts.length,
        };
      }
      return { source: r.source, status: r.status };
    });
    const unresolved = rows.filter((r) => r.status?.includes('unresolved')).map((r) => r.source);
    const planar = [0, 1, 2].map((k) => {
      let sum = curved.reduce((v, c) => v + (c.firstReturnRGB[k][0] + c.firstReturnRGB[k][1]) / 2, 0);
      for (const c of entries) {
        const s = scene.rectangles.find((s) => s.id === c.source);
        sum += c.independentAreaIntegral * scene.lampRGB[k] * s.color[k] * d.color[k];
      }
      return sum;
    });
    const first = planar.map((v, k) => v + rows.reduce((x, r) => x + (r.referenceRGB?.[k] ?? 0), 0));
    const completeInterval = unresolved.length
      ? null
      : [0, 1, 2].map((k) =>
          [0, 1].map((end) => {
            let total = exact(0);
            for (const c of entries) {
              const body = scene.rectangles.find((s) => s.id === c.source);
              let x = exact(c.unitInterval[end]);
              for (const gain of [d.color[k], scene.lampRGB[k], body.color[k]]) x = mulQ(x, exact(gain));
              total = addQ(total, x);
            }
            for (const c of curved) total = addQ(total, exact(c.firstReturnRGB[k][end]));
            for (const r of rows)
              if (r.analyticRGBInterval) total = addQ(total, exact(r.analyticRGBInterval[k][end]));
            if (total.n < 0n && !end) total = exact(0);
            const denominator = 10n ** 15n;
            const scaled = total.n * denominator;
            const integer =
              scaled / total.d +
              (end && scaled % total.d > 0n ? 1n : !end && scaled % total.d < 0n ? -1n : 0n);
            const out =
              (integer / denominator).toString() + '.' + (integer % denominator).toString().padStart(15, '0');
            assert(end ? subQ(exact(out), total).n >= 0n : subQ(total, exact(out)).n >= 0n);
            return out;
          }),
        );
    if (completeInterval) {
      for (const [k, [lo, hi]] of completeInterval.entries()) {
        assert(subQ(exact(hi), exact(lo)).n >= 0n);
        assert(
          subQ(exact('0.0000001'), subQ(exact(hi), exact(lo))).n >= 0n,
          'Owner inventory must resolve below 1e-7 absolute radiance',
        );
        assert(
          Number(lo) - 2e-14 <= first[k] && first[k] <= Number(hi) + 2e-14,
          JSON.stringify([study, d.id, d.n, first, completeInterval]),
        );
      }
    }
    const field = roomReference(scene, g, d, random);
    if (!unresolved.length)
      assert(
        first.every((x, k) => Math.abs(x - field.mean[k]) <= 7 * field.se[k] + 1e-7),
        JSON.stringify([study, d.id, d.n, first, field]),
      );
    measurements.push({
      receiver: d.id,
      normal: d.n,
      position: d.p,
      planarFirstReturn: planar,
      native: rows,
      unresolved,
      firstReturn: unresolved.length ? null : first,
      firstReturnInterval: completeInterval,
      independentRoomFirstReturn: field,
      coupledCandidate: d.comparison,
    });
  }
  studies.push({
    study,
    sceneHash: signature,
    measurements,
    wholeFaceChecks: [],
    paper: supplies[i].hidden.total,
    image: supplies[i].image.total,
  });
  console.error(study, measurements.length, 'oriented positions');
}
const fixed = read(process.argv[5]);
for (const [i, [study, edits]] of studioStudies.entries()) {
  const scene = buildRoom(edits),
    g = referenceGeometry(scene),
    signature = sceneHash(scene),
    random = generator(0x32ad73 + i);
  const wholeFaceChecks = studies[i].wholeFaceChecks;
  assert.equal(fixed.studies[i].sceneHash, signature);
  for (const t of fixed.studies[i].complete) {
    const mat = scene.rectangles.find((s) => s.id === t.receiver);
    for (const r of t.points) {
      const oracle = roomReference(
        scene,
        g,
        { id: t.receiver, p: r.p, n: t.normal, color: mat.color },
        random,
      );
      const allowed = new Set(t.inputs.map((x) => x.source));
      if (t.reachesExterior) allowed.add('(escape)');
      assert(
        Object.keys(oracle.hits).every((s) => allowed.has(s)),
        JSON.stringify([study, t.receiver, r.uv, oracle.hits, [...allowed]]),
      );
      for (const [id, interval] of Object.entries(r.cosineFractions)) {
        const prob = (interval[0] + interval[1]) / 2,
          expected = oracle.samples * prob;
        assert(
          Math.abs((oracle.hits[id] ?? 0) - expected) <=
            7 * Math.sqrt(Math.max(0, expected * (1 - prob))) + 2,
        );
      }
      // A cosine draw can entirely miss the powered part of a narrow collar.
      // In that case zero empirical variance carries no radiometric information.
      const area =
        oracle.mean.every((x) => x === 0) && r.firstReturnRGB.some(([lo]) => lo > 0)
          ? apertureReference(scene, g, t, mat, r.p, random)
          : null;
      if (area) assert(area.poweredHits > 0, JSON.stringify([study, t.receiver, r.uv, area]));
      const physical = area ?? oracle;
      for (const [k, [lo, hi]] of r.firstReturnRGB.entries()) {
        assert(hi >= lo && hi - lo < 1e-6, 'Whole-face forcing check requires sub-micro-unit absolute width');
        assert(
          physical.mean[k] >= lo - 7 * physical.se[k] - 2e-10 &&
            physical.mean[k] <= hi + 7 * physical.se[k] + 2e-10,
          JSON.stringify([study, t.receiver, r.uv, r.firstReturnRGB, physical]),
        );
      }
      wholeFaceChecks.push({
        receiver: t.receiver,
        normal: t.normal,
        uv: r.uv,
        oracle,
        ...(area && { independentArea: area }),
      });
    }
  }
  console.error(study, wholeFaceChecks.length, 'whole-face checks');
}
console.log(
  JSON.stringify(
    {
      scope:
        'First reflected point-lamp supply in the whole room at oriented owner positions. Native-source spectral and planar endpoint enclosures, checked against independent physical returns. Full settled field and multi-slat mutual occlusion remain open.',
      studies,
    },
    null,
    2,
  ),
);

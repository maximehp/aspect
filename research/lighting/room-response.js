import { equilibriumSolve } from '../../src/light-work.js';
// Positive separable part of the physical diffuse kernel. Geometry selects
// the two supports of every exchange. No output positions enter this module.
import { jointLampAperture, weightedAperture, apertureMeasures } from '../../src/conic-aperture.js';
import { physicalTrace } from './physical-field.js';
import { dot, cross, unit, sub } from '../../src/cpu-geometry.js';
import { square, split, intersection, partitionReceiver } from './aperture-partition.js';
import { at, visibleAperture } from '../../src/angular-aperture.js';
import { radialMoment, addScaled, distance2, solidAngle } from './radial-moment.js';
import { lampMoments, lampRadialTest, emissionMoments } from './source-moments.js';
import { sidedCapacity, incidentCeiling } from '../../src/transport-support.js';
import { planarPower, roundedPower } from '../../src/optical-power.js';
import { blockersFor, clearReceiver } from './finite-source-shadow.js';
import { cavityInterface, wallForcing } from './cavity-response.js';
const zero = () => [0, 0, 0];
const neg = (n) => n.map((x) => -x);
const centre = (v) => v[0].map((_, k) => v.reduce((a, p) => a + p[k], 0) / v.length);
const vertices = (s, poly) => poly.map(([u, v]) => at(s, u, v));
const area = (p) =>
  Math.abs(
    p.reduce((a, [u, v], i) => {
      const q = p[(i + 1) % p.length];
      return a + u * q[1] - v * q[0];
    }, 0),
  ) / 2;

function planeClip(poly, s, n, origin) {
  const line = [dot(n, s.axisU), dot(n, s.axisV), dot(n, sub(s.center, origin))];
  return split(poly, ...line, 0, false)[0];
}
function obstaclePlanes(s) {
  const n = s.axes ?? [
    unit(cross(s.axisU, s.axisV)),
    unit(cross(s.axisV, cross(s.axisU, s.axisV))),
    unit(cross(cross(s.axisU, s.axisV), s.axisU)),
  ];
  const h = s.axes ? s.halfSize : [0, dot(n[1], s.axisU), dot(n[2], s.axisV)];
  return n.flatMap((v, k) =>
    [v, neg(v)].map((normal) => ({ n: normal, origin: addScaled(s.center, normal, h[k]) })),
  );
}
// A shared exterior halfspace excludes the whole open segment. Select the
// largest remaining product support if the blocker crosses its convex hull.
function clearPair(A, B, obstacles) {
  let pa = A.poly,
    pb = B.poly;
  for (const planes of obstacles) {
    let best = 0,
      choice = null;
    for (const { n, origin } of planes) {
      const x = planeClip(pa, A.face, n, origin),
        y = planeClip(pb, B.face, n, origin);
      if (x.length < 3 || y.length < 3) continue;
      // A hull entirely in a blocker's supporting plane is ambiguous.
      if (
        ![
          [A.face, x],
          [B.face, y],
        ].some(([s, p]) => p.some(([u, v]) => dot(n, sub(at(s, u, v), origin)) > 0))
      )
        continue;
      if (x === pa && y === pb) {
        choice = [pa, pb];
        break;
      }
      const score = area(x) * area(y);
      if (score > best) {
        best = score;
        choice = [x, y];
      }
    }
    if (!choice) return null;
    [pa, pb] = choice;
  }
  return [pa, pb];
}
function makePorts(field) {
  const shapes = field.pose.shapes,
    blockers = shapes.map(obstaclePlanes),
    pairs = [];
  const planes = shapes.map((s, i) =>
    s.axes ? null : { face: s, n: field.supports.normals[i], owner: i },
  );
  for (const A of planes) {
    if (!A) continue;
    for (const B of planes.slice(0, A.owner)) {
      if (!B) continue;
      for (const ai of [0, 1])
        for (const bi of [0, 1]) {
          const an = ai ? neg(A.n) : A.n,
            bn = bi ? neg(B.n) : B.n;
          const startA = planeClip(square, A.face, bn, B.face.center),
            startB = planeClip(square, B.face, an, A.face.center);
          if (!area(startA) || !area(startB)) continue;
          const positive = (s, poly, n, c) => poly.some(([u, v]) => dot(n, sub(at(s, u, v), c)) > 0);
          if (!positive(A.face, startA, bn, B.face.center) || !positive(B.face, startB, an, A.face.center))
            continue;
          const clipped = clearPair(
            { ...A, poly: startA },
            { ...B, poly: startB },
            blockers.filter((_, j) => j !== A.owner && j !== B.owner),
          );
          if (!clipped) continue;
          const [pa, pb] = clipped;
          const va = vertices(A.face, pa),
            vb = vertices(B.face, pb);
          let ca = centre(va),
            cb = centre(vb);
          const ids = physicalTrace(field, A.owner, ca, an);
          if (
            !ids.some(
              (id) => !field.domains[id].constant && physicalTrace(field, B.owner, cb, bn).includes(id),
            )
          )
            continue;
          const parallel = Math.abs(dot(an, bn)) > 1 - 1e-14;
          if (parallel) {
            // Centre the reciprocal lobe on the smaller aperture's normal.
            if (field.supports.area[A.owner] < field.supports.area[B.owner])
              cb = addScaled(ca, an, dot(an, sub(cb, ca)));
            else ca = addScaled(cb, bn, dot(bn, sub(ca, cb)));
          }
          const scale = distance2(ca, cb) / 4,
            anchor = centre([ca, cb]);
          if (!scale) continue;
          const ends = [
            [A, ai, pa, bn, B.face.center],
            [B, bi, pb, an, A.face.center],
          ].map(([end, side, poly, n, origin]) => ({
            ...end,
            side,
            poly,
            anchor,
            scale,
            law: { n, origin },
            node: 2 * end.owner + side,
            edges: poly.map(([u, v], i) => {
              const [x, y] = poly[(i + 1) % poly.length];
              return [v - y, x - u, u * y - x * v];
            }),
          }));
          if (parallel && cross(an, bn).every((x) => x === 0)) {
            const small = field.supports.area[A.owner] < field.supports.area[B.owner] ? 0 : 1;
            const height = Math.abs(dot(an, sub(A.face.center, B.face.center)));
            if (height > 0) {
              const paper = ends[small],
                wall = ends[1 - small];
              paper.anchor = small === 0 ? ca : cb;
              wall.anchor = addScaled(
                paper.anchor,
                wall.n,
                dot(wall.n, sub(wall.face.center, paper.anchor)),
              );
              wall.scale = paper.scale = height * height;
              wall.factor = 1 / (Math.sqrt(Math.PI) * height);
              paper.factor = (Math.sqrt(Math.PI) * height) / 4;
              paper.ratioHeight = height;
            }
          }
          pairs.push({
            ends,
            gap: parallel
              ? Math.sqrt(scale) /
                Math.sqrt(Math.min(field.supports.area[A.owner], field.supports.area[B.owner]))
              : Infinity,
          });
        }
    }
  }
  return pairs
    .sort((a, b) => a.gap - b.gap)
    .flatMap(({ ends }) => [
      { target: ends[0], source: ends[1] },
      { target: ends[1], source: ends[0] },
    ]);
}
function single(end, poly) {
  return (
    (((end.factor ?? 1) * end.scale) / Math.sqrt(Math.PI)) *
    radialMoment(vertices(end.face, poly), end.n, end.anchor, end.scale, end.law)
  );
}
// Weighted arithmetic-geometric mean bounds the product of unlike radial
// denominators. On a returning cavity pair the poles agree and this is exact.
function overlap(a, b) {
  const poly = intersection(a.poly, b.poly);
  if (poly.length < 3 || !area(poly)) return 0;
  const v = vertices(a.face, poly),
    p = centre(v);
  const lambda = Math.sqrt((b.scale + distance2(p, b.anchor)) / (a.scale + distance2(p, a.anchor)));
  const t = lambda + 1 / lambda,
    w = lambda / t;
  const anchor = addScaled(b.anchor, sub(a.anchor, b.anchor), w);
  const scale = w * a.scale + (1 - w) * b.scale + w * (1 - w) * distance2(a.anchor, b.anchor);
  return (
    (((a.factor ?? 1) * (b.factor ?? 1) * a.scale * b.scale) / Math.PI) *
    (2 / t) ** 4 *
    radialMoment(v, a.n, anchor, scale, a.law, b.law)
  );
}
function eliminate(rows, rhs) {
  equilibriumSolve();
  const N = rows.length,
    a = rows.map((row, i) =>
      Float64Array.from({ length: N + 1 }, (_, j) => (j === N ? rhs[i] : (i === j ? 1 : 0) - row[j])),
    );
  for (let i = 0; i < N; i++) {
    const pivot = a[i][i];
    if (!(pivot > 0)) throw Error('Transient diffuse response lost its positive pivot');
    for (let j = i + 1; j < N; j++) {
      if (!a[j][i]) continue;
      const f = a[j][i] / pivot;
      for (let k = i + 1; k <= N; k++) a[j][k] -= f * a[i][k];
    }
  }
  const x = new Float64Array(N);
  for (let i = N - 1; i >= 0; i--) {
    let b = a[i][N];
    for (let j = i + 1; j < N; j++) b -= a[i][j] * x[j];
    x[i] = b / a[i][i];
  }
  return x;
}

export function solveComparison(ports, terms, sources, k, keep = () => true) {
  const rows = terms.map((ts, i) => {
    const a = new Float64Array(ports.length),
      rho = ports[i].source.face.color[k];
    for (const [j, m] of ts) if (keep(i, j)) a[j] = rho * m;
    return a;
  });
  return eliminate(
    rows,
    sources.map((s) => s[k]),
  );
}

export function compileRoomResponse(field, resolved) {
  const { shapes, lightPosition: lamp, lampRGB } = field.pose;
  const ports = makePorts(field),
    incoming = Array.from({ length: 2 * shapes.length }, () => []);
  ports.forEach((e, i) => incoming[e.target.node].push(i));
  const lampSupport = shapes.map((s, i) =>
    s.axes || !lampRGB.some((v) => v > 0)
      ? []
      : visibleAperture(field.obstacles, lamp, i, -1, s, undefined, 'outer'),
  );
  const q = lampRGB.map((_, k) => Math.max(0, ...shapes.map((s) => s.color[k])));
  const signed = field.areas.some(([lo]) => lo.some((v) => v < 0));
  // Jensen's inequality for z -> 1/z² converts the physically supplied
  // mass, centroid and variance into a new rational receiver function.
  const bodies = blockersFor(shapes);
  const supplied = ports.map(({ source: e, target: t }) => {
    const laws = [];
    function append(moment, rgb, poly = t.poly, lampInput = 0) {
      if ((!moment && !lampInput) || !rgb.some((x) => x > 0)) return;
      const edges = poly.map(([u, v], i) => {
        const [x, y] = poly[(i + 1) % poly.length];
        return [v - y, x - u, u * y - x * v];
      });
      let law = t,
        amplitude = lampInput;
      if (moment) {
        const jensen = { ...t, anchor: moment.anchor, scale: moment.scale, factor: 1, ratioHeight: null };
        const strength = moment.mass / (Math.sqrt(Math.PI) * moment.scale);
        if (!lampInput || strength * single(jensen, poly) >= lampInput * single(t, poly)) {
          law = jensen;
          amplitude = strength;
        }
      }
      laws.push({ ...law, poly, edges, rgb: rgb.map((v, k) => v * t.face.color[k] * amplitude) });
    }
    if (signed) return laws;
    if (t.ratioHeight) {
      // A complete physical leg into the reference position of this aperture.
      // Uniform over the other endpoint is unnecessary. The ratio inequality
      // converts it into a spatial minorant everywhere on the receiving face.
      const p = t.anchor,
        n = t.side ? neg(t.n) : t.n,
        rgb = zero(),
        lampOnly = zero();
      for (const src of field.emitters.filter((x) => x.owner === e.owner)) {
        if (src.kind === 'lamp' && src.side !== (e.side ? -1 : 1)) continue;
        const poly = intersection(e.poly, src.poly);
        if (!area(poly)) continue;
        if (src.kind === 'emission') {
          const v = weightedAperture(p, n, e.face, poly, [], field.areas[e.owner])[0];
          for (let k = 0; k < 3; k++) rgb[k] += v[k];
        } else {
          const joint = jointLampAperture(p, n, e.face, poly, src.contours, lamp);
          const m = apertureMeasures(p, n, e.face, poly, src.contours, lamp);
          const far = Math.max(...vertices(e.face, poly).map((q) => distance2(q, lamp)));
          const w = Math.max(joint?.lower ?? 0, (m.cosine[0] * src.height) / far ** 1.5);
          for (let k = 0; k < 3; k++) {
            const v = w * e.face.color[k] * lampRGB[k];
            rgb[k] += v;
            lampOnly[k] += v;
          }
        }
      }
      // Use every lamp-visible part of this physically clear pair. At the
      // aperture anchor the two cosines on parallel sheets give h squared.
      const h2 = t.ratioHeight * t.ratioHeight;
      const lampSide = dot(e.side ? neg(e.n) : e.n, sub(lamp, e.face.center));
      if (lampSide > 0) {
        let lower = 0;
        const unitHeight = { n: e.n, origin: addScaled(e.face.center, e.n, -1) };
        for (const lit of lampSupport[e.owner]) {
          const poly = intersection(e.poly, lit);
          if (area(poly) > 0)
            lower += (h2 / Math.PI) * lampRadialTest(vertices(e.face, poly), e.n, lamp, p, 0, unitHeight);
        }
        for (let k = 0; k < 3; k++)
          rgb[k] += Math.max(0, lower * e.face.color[k] * lampRGB[k] - lampOnly[k]);
      }
      laws.push({ ...t, rgb: rgb.map((v, k) => v * t.face.color[k]) });
      return laws;
    }
    // Use the physical lamp aperture before asking which receivers see it.
    // Difference and intersection are exact support operations; no independent
    // lighting unknown is assigned to any of the resulting domains.
    const targetN = t.side ? neg(t.n) : t.n;
    function transferAperture(poly, fromLamp) {
      const facing = planeClip(poly, e.face, targetN, t.face.center);
      if (!area(facing)) return;
      for (const piece of partitionReceiver([e.poly], [{ uv: facing, lit: true }])) {
        const p = piece.uv;
        if (!area(p)) continue;
        const v = vertices(e.face, p);
        let regions = clearReceiver(t, e, v, bodies);
        if (!piece.lit) {
          // The reciprocal port already proves full visibility on its support.
          regions = [
            t.poly,
            ...partitionReceiver(
              [t.poly],
              regions.map((uv) => ({ uv, lit: true })),
            )
              .filter((c) => c.lit)
              .map((c) => c.uv),
          ];
        }
        if (!regions.length) continue;
        if (fromLamp) {
          const m = lampMoments(v, e.n, lamp, e.law);
          const input =
            (((e.factor ?? 1) * e.scale) / Math.sqrt(Math.PI)) *
            lampRadialTest(v, e.n, lamp, e.anchor, e.scale, e.law);
          for (const r of regions)
            append(
              m,
              lampRGB.map((x, k) => x * e.face.color[k]),
              r,
              input,
            );
        } else {
          const moments = emissionMoments(v, e.face, e.law);
          for (const r of regions)
            moments.forEach((m, k) =>
              append(
                m,
                [0, 1, 2].map((j) => +(k === j)),
                r,
              ),
            );
        }
      }
    }
    if (e.face.emission?.length) transferAperture(square, false);
    const h = (e.side ? -1 : 1) * dot(e.n, sub(lamp, e.face.center));
    if (h > 0) for (const poly of lampSupport[e.owner]) transferAperture(poly, true);
    return laws;
  });
  const study = resolved && cavityInterface(ports);
  if (study) {
    supplied[study.pair] = [];
    supplied[study.pair ^ 1] = [];
  }
  const sources = ports.map(({ source: e }) => {
    const rgb = zero();
    for (const j of incoming[e.node])
      for (const law of supplied[j]) {
        const mass = overlap(e, law);
        for (let k = 0; k < 3; k++) rgb[k] += mass * law.rgb[k];
      }
    return rgb;
  });
  const terms = ports.map(({ source: e }) =>
    incoming[e.node]
      .map((j) => {
        return [j, overlap(e, ports[j].target)];
      })
      .filter(([, m]) => m > 0),
  );
  let cavity = null,
    inputs = null;
  if (study) {
    const mutual = (i) => i === study.pair || i === (study.pair ^ 1);
    for (let i = 0; i < ports.length; i++) {
      if (mutual(i)) {
        terms[i] = [];
        sources[i] = zero();
      } else terms[i] = terms[i].filter(([j]) => !mutual(j));
    }
  }
  const baseline = q.map((_, k) => solveComparison(ports, terms, sources, k));
  let solved = baseline;
  if (study) {
    const response = study.vertices.map((_, corner) => {
      const tests = ports.map(({ source: e }, i) =>
        q.map((_, k) => study.tests[i][corner] * (e.node === study.wallNode ? e.face.color[k] : 1)),
      );
      return q.map((_, k) => solveComparison(ports, terms, tests, k));
    });
    inputs = wallForcing(study, ports, supplied, baseline, response);
    if (resolved.responses) {
      if (
        JSON.stringify(inputs) !== JSON.stringify(resolved.inputs) ||
        JSON.stringify(study) !== JSON.stringify(resolved.interface)
      )
        throw Error('The finite-cavity interface changed; recompile its responses.');
      const [fixed, ...driven] = resolved.responses;
      const byChannel = q.map((_, k) => {
        const rows = study.vertices.map((_, i) => driven.map((d) => d.momentLow[k][i]));
        if (rows.some((row) => row.some((x) => !(x >= 0)) || row.reduce((a, b) => a + b, 0) >= 1))
          throw Error('The exterior moment feedback has no verified contraction');
        return eliminate(rows, fixed.momentLow[k]);
      });
      const drive = study.vertices.map((_, j) => byChannel.map((x) => x[j]));
      solved = baseline.map((x, k) =>
        x.map((v, i) => response.reduce((z, col, j) => z + col[k][i] * drive[j][k], v)),
      );
      cavity = {
        ...study,
        responses: resolved.responses,
        wallReturn: resolved.wallReturn,
        drive,
        baseline,
        response,
      };
    }
  }
  const returned = zero(),
    byNode = incoming.map(zero);
  for (const [i, e] of ports.entries()) {
    const t = e.target;
    t.rgb = solved.map((x, k) => (signed ? 0 : x[i] * t.face.color[k]));

    const mass = single(t, t.poly);
    for (const law of supplied[i]) {
      const power = single(law, law.poly);
      for (let k = 0; k < 3; k++) byNode[t.node][k] += power * law.rgb[k];
    }
    for (let k = 0; k < 3; k++) byNode[t.node][k] += mass * t.rgb[k];
  }
  for (const rgb of byNode) for (let k = 0; k < 3; k++) returned[k] += rgb[k];
  let excess = zero();
  if (cavity) {
    const wall = ports[cavity.pair].source;
    cavity.wallPower = q.map((_, k) => cavity.drive.map((m) => wall.face.color[k] * m[k]));
    // Negative residual on the paper is at most the added paper function.
    excess = q.map((_, k) =>
      cavity.responses.reduce((a, f, i) => a + f.massHigh[k] * (i ? cavity.drive[i - 1][k] : 1), 0),
    );
  }
  const sourceMass = q.map((r, k) =>
    field.power.reduce((z, d) => z + d.emitted[1][k] + r * d.lampSteradians[1] * lampRGB[k], 0),
  );
  const angularLower = incoming.map(() => 0);
  for (const [i, polys] of lampSupport.entries())
    for (const poly of polys) {
      const omega = solidAngle(vertices(shapes[i], poly), lamp);
      const back = dot(field.supports.normals[i], sub(lamp, shapes[i].center)) < 0;
      angularLower[2 * i + Number(back)] += omega;
      for (let k = 0; k < 3; k++) sourceMass[k] -= (q[k] - shapes[i].color[k]) * lampRGB[k] * omega;
    }
  const residual = q.map((r, k) =>
    signed ? null : Math.max(0, r * sourceMass[k] - (1 - r) * returned[k] + 2 * excess[k]),
  );
  const error = q.map((r, k) => (r < 1 && residual[k] !== null ? residual[k] / (1 - r) : null));
  const certificate = {
    norm: 'oriented surface L1(dA) per RGB channel',
    q,
    sourceMassUpper: sourceMass,
    reflectedMassLower: returned,
    residualUpper: residual,
    errorUpper: error,
  };
  const cap = sidedCapacity(field.supports, field.topology.halfspaceOwners);
  const emit = shapes.map((s) =>
    !s.emission ? zero() : s.axes ? roundedPower(s) : planarPower(s, square),
  );
  const actualNodes = incoming.map((_, i) => i).filter((i) => !(i % 2 && shapes[i >> 1].axes));
  certificate.weighted = signed
    ? null
    : q.map((_, k) => {
        const owners = shapes.map((_, i) => i).sort((a, b) => shapes[b].color[k] - shapes[a].color[k]);
        const top = owners[0],
          first = shapes[top].color[k],
          second = shapes[owners[1]]?.color[k] ?? 0;
        const weights = shapes.map((_, i) => (i === top && second > 0 ? Math.sqrt(second / first) : 1));
        const value = new Map(actualNodes.map((i) => [i, weights[i >> 1] * shapes[i >> 1].color[k]]));
        const order = actualNodes.toSorted((a, b) => value.get(b) - value.get(a));
        const gamma = cap.map((row) => incidentCeiling(order, row, value));
        const contraction = Math.max(...actualNodes.map((i) => gamma[i] / weights[i >> 1]));
        let defect = 0,
          knownAngle = 0,
          worst = 0;
        for (const i of actualNodes) {
          const j = i >> 1,
            factor = gamma[i] * shapes[j].color[k];
          knownAngle += angularLower[i];
          worst = Math.max(worst, factor);
          defect +=
            factor * lampRGB[k] * angularLower[i] +
            gamma[i] * emit[j][k] -
            (weights[j] - gamma[i]) * byNode[i][k];
        }
        const intercepted = field.power.reduce((z, d) => z + d.lampSteradians[1], 0);
        defect += Math.max(0, intercepted - knownAngle) * worst * lampRGB[k];
        if (cavity) defect += 2 * weights[cavity.paperNode >> 1] * excess[k];
        const residualUpper = Math.max(0, defect),
          errorUpper = contraction < 1 ? residualUpper / (1 - contraction) : null;
        return {
          weightedOwner: shapes[top].id,
          ownerWeight: weights[top],
          otherWeights: 1,
          q: contraction,
          residualUpper,
          errorUpper,
          unweightedErrorUpper: errorUpper === null ? null : errorUpper / Math.min(...weights),
        };
      });
  return { ports, incoming, certificate, terms, sources, solved, supplied, cavity, study, inputs };
}

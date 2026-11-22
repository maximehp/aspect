import { execFileSync } from 'node:child_process';
// Finite geometry and paths independently test the tangent-cone limit.
import assert from 'node:assert/strict';
import { buildRoom, START_CAMERA } from '../src/room.js';
import { Scanlines } from '../src/fillet-transport.js';
import { readFileSync } from 'node:fs';
import { sceneGeometry, cross, dot, unit } from '../src/cpu-geometry.js';
import { compilePhysicalField, evaluatePhysical, transportDensityAt } from '../research/lighting/physical-field.js';
import { boundarySectors, vertexDirections } from '../src/boundary-measure.js';
import { referenceGeometry } from './reference-geometry.mjs';
import { at } from '../src/angular-aperture.js';
const axes = [
    [1, 0, 0],
    [0, 1, 0],
    [0, 0, 1],
  ],
  z = [0, 0, 0],
  one = [1, 1, 1];
const corners = [
  [-1, -1],
  [-1, 1],
  [1, -1],
  [1, 1],
];
function edgeRemainder(cone, owner) {
  const receiver = cone.find((f) => f.owner === owner),
    other = cone.find(
      (f) => f !== receiver && receiver.rays.some((a) => f.rays.some((b) => a.every((v, k) => v === b[k]))),
    );
  const e = receiver.rays.find((a) => other.rays.some((b) => a.every((v, k) => v === b[k])));
  const tangent = (f) => {
    const q = f.rays.find((a) => a.some((v, k) => v !== e[k]));
    return unit(q.map((x, k) => x - dot(q, e) * e[k]));
  };
  const a = tangent(receiver),
    b = tangent(other);
  const from = (v, t) => e.map((q, k) => (q * (1 - t * t) + 2 * t * v[k]) / (1 + t * t));
  const cosine = -dot(receiver.normal, other.normal);
  const rows = [0.1, 0.01, 0.0001, 0.000001, 0.00000001].map((t) => {
    const u = from(a, t),
      v = from(b, 0.5 * t),
      dir = vertexDirections(cone, owner, u).find((d) => d.owner === other.owner);
    const terms = dir.edgeFactor(v),
      full = (dir.density(v) * 2) / (1 + terms.y ** 2);
    const limit = Math.max(2e-12, (20 * Number.EPSILON) / t);
    assert(Math.abs(terms.singular + terms.regular - full) < limit * Math.abs(full));
    assert(Math.abs(terms.regular) < 5 * t);
    return {
      x: terms.x,
      halfAngle: t,
      sourceHalfAngle: terms.y,
      singular: terms.singular,
      regular: terms.regular,
      density: full,
    };
  });
  // The direct Cartesian density becomes ill conditioned as directions merge.
  // Check the small remainder itself from an unfactored 70-digit area kernel.
  const check = JSON.parse(
    execFileSync(
      'python3',
      [
        '-c',
        `
import sys,json
from decimal import Decimal as D,getcontext
getcontext().prec=70
pi=D('3.141592653589793238462643383279502884197169399375105820974944592307816406286')
def atan(t):
 value=term=t
 for i in range(1,200):
  term*=-t*t;add=term/(2*i+1);value+=add
  if abs(add)<D('1e-72'):break
 return value
q=json.load(sys.stdin);c=D(str(q["cosine"]));out=[]
for r in q["rows"]:
 x=D(str(r["x"]));y=D(str(r["sourceHalfAngle"]));P=(1+x*x)*(1+y*y)
 u=((1-x*x)*(1-y*y)+4*c*x*y)/P;h=(1-u*u).sqrt()
 full=(1-c*c)*(4*x*y/P)*((pi-atan(h/u))/h+u)/(pi*h*h*(1+y*y))
 d=x*x+y*y-2*c*x*y;leading=(1-c*c)*x*y/(2*d*d.sqrt())
 out.append(float(full-leading))
print(json.dumps(out))`,
      ],
      { input: JSON.stringify({ cosine, rows }), encoding: 'utf8' },
    ),
  );
  rows.forEach((r, i) => {
    r.highPrecisionRemainder = check[i];
    assert(Math.abs(r.regular - check[i]) < 1e-12 * Math.abs(check[i]) + 1e-22);
  });
  return rows;
}
function inventory(edits) {
  const room = buildRoom(edits),
    f = compilePhysicalField(sceneGeometry(room)),
    vertices = new Map();
  for (const [i, s] of f.pose.shapes.entries()) {
    if (s.axes) continue;
    for (const [u, v] of corners)
      for (const sign of [-1, 1]) {
        const p = at(s, u, v),
          n = unit(cross(s.axisU, s.axisV)).map((x) => sign * x);
        const support = boundarySectors(f, i, p, n);
        if (!support?.cone) continue;
        const { cone, domain } = support,
          ids = cone.map((q) => f.pose.shapes[q.owner].id).sort(),
          key = ids.join('/');
        if (vertices.has(key)) continue;
        const face = cone.find((q) => q.owner === i),
          approach = face.rays[0].map((v, k) => v + 0.5 * face.rays[1][k]);
        const record = evaluatePhysical(f, i, p, n, { approach }),
          dirs = vertexDirections(cone, i, approach);
        assert(dirs && Math.abs(face.remoteMass + dirs.reduce((s, d) => s + d.mass, 0) - 1) < 1e-12);
        assert(record.lower.every((x, k) => x >= 0 && x <= record.upper[k]));
        vertices.set(key, {
          owners: ids,
          component: domain,
          position: p,
          approach,
          remoteMass: face.remoteMass,
          localMass: dirs.map((d) => d.mass),
          range: [record.lower, record.upper],
          angularBalance: record.angularBalance,
          settled: record.settled,
        });
      }
  }
  assert([...vertices.values()].filter((v) => v.component === f.topology.exterior).length > 0);
  const example = [...vertices.values()].find((v) => v.component === f.topology.exterior);
  const i = f.pose.shapes.findIndex((s) => s.id === example.owners[0]),
    s = f.pose.shapes[i];
  const n = unit(cross(s.axisU, s.axisV)),
    c = [n, n.map((x) => -x)].map((m) => boundarySectors(f, i, example.position, m)).find((s) => s?.cone);
  const cone = c.cone,
    A = cone.find((q) => q.owner === i),
    B = cone.find((q) => q !== A),
    C = cone.find((q) => q !== A && q !== B);
  assert(cone.length === 3 && cone.every((q) => q.remoteMass === 0.25));
  const from = unit(A.rays[0].map((x, k) => x + A.rays[1][k]));
  const ab = vertexDirections(cone, A.owner, from).find((q) => q.owner === B.owner);
  const [r, sr] = B.rays,
    v = unit(sr.map((x, k) => x - dot(r, sr) * r[k]));
  const count = 2048;
  let measured = 0;
  for (let j = 0; j < count; j++) {
    const a = (B.opening * (j + 0.5)) / count,
      y = r.map((x, k) => x * Math.cos(a) + v[k] * Math.sin(a));
    const bc = vertexDirections(cone, B.owner, y).find((q) => q.owner === C.owner);
    measured += (ab.density(y) * bc.mass * B.opening) / count;
  }
  // Unit emission on C only. AB∘BC has positive A output, while BC∘AB
  // vanishes on this input. All relevant right-corner masses are at least 1/4.
  const orderedCoupling = [0, 1, 2].map((k) => {
    const scale = f.pose.shapes[A.owner].color[k] * f.pose.shapes[B.owner].color[k],
      floor = (scale * ab.mass) / 4;
    assert(measured * scale > floor);
    return { lower: floor, measured: scale * measured, reverse: 0 };
  });
  return {
    edits,
    vertices: [...vertices.values()],
    physicalAngularSplit: edgeRemainder(cone, i),
    commutator: { owners: [A, B, C].map((q) => f.pose.shapes[q.owner].id), orderedCoupling },
  };
}
let seed = 17294;
function random() {
  seed = (Math.imul(1664525, seed) + 1013904223) >>> 0;
  return (seed + 0.5) / 2 ** 32;
}
function fixture(coupled, skew) {
  const generators = skew
    ? [
        [1, 0, 0],
        [0.5, 1, 0],
        [0, 0.25, 1],
      ]
    : axes;
  return {
    rectangles: generators.map((_, i) => {
      const a = generators[(i + 1) % 3],
        b = generators[(i + 2) % 3];
      return {
        id: 'facet ' + i,
        center: a.map((v, k) => v + b[k]),
        axisU: a,
        axisV: b,
        color: coupled || i === 0 ? [0.5, 0.6, 0.7] : z,
        emission: [
          {
            powers: [0, 0, 0],
            rgb: coupled
              ? [0.25, 0.2, 0.3]
              : [
                  [0.1, 0.2, 0.1],
                  [0.8, 0.1, 0.2],
                  [0.1, 0.4, 0.6],
                ][i],
          },
        ],
      };
    }),
    roundedBoxes: [],
    lightPosition: [5, 6, 7],
    lampRGB: z,
  };
}
function measure(coupled, skew, room = fixture(coupled, skew)) {
  const f = compilePhysicalField(sceneGeometry(room)),
    oracle = referenceGeometry(room);
  const s = room.rectangles[0],
    n = unit(cross(s.axisU, s.axisV)),
    receiver = 0;
  const support = boundarySectors(f, receiver, z, n);
  assert(support?.cone);
  const cone = support.cone,
    face = cone.find((f) => f.owner === 0),
    results = [];
  for (const t of [0.15, 1, 3.7]) {
    const u = unit(s.axisU.map((v, k) => v + t * s.axisV[k])),
      atVertex = evaluatePhysical(f, receiver, z, n, { approach: u });
    const measure = transportDensityAt(
      f,
      { owner: receiver, p: z, n, approach: u },
      { owner: 1, p: room.rectangles[1].center, n: cone.find((q) => q.owner === 1).normal },
    ).vertex;
    const dirs = measure.directions;
    for (const d of dirs) {
      const [a, b] = d.rays,
        theta = Math.acos(dot(a, b)),
        tangent = unit(b.map((v, k) => v - a[k] * dot(a, b)));
      let integrated = 0;
      const nCheck = 4096;
      for (let m = 0; m < nCheck; m++) {
        const h = (theta * (m + 0.5)) / nCheck;
        integrated +=
          (d.density(a.map((x, k) => x * Math.cos(h) + tangent[k] * Math.sin(h))) * theta) / nCheck;
      }
      assert(Math.abs(integrated - d.mass) < 1.3e-6);
    }
    assert(Math.abs(face.remoteMass + dirs.reduce((v, d) => v + d.mass, 0) - 1) < 1e-12);
    const N = 65536,
      epsilon = 1e-5,
      mean = z.slice(),
      square = z.slice(),
      first = Array(room.rectangles.length).fill(0);
    for (let k = 0; k < N; k++) {
      let id = 0,
        p = u.map((x) => x * epsilon);
      const rgb = z.slice(),
        weight = one.slice();
      for (let depth = 0; ; depth++) {
        const g = oracle.faces[id],
          normal = cone.find((v) => v.owner === id).normal;
        for (let j = 0; j < 3; j++) {
          rgb[j] += weight[j] * g.emission[0].rgb[j];
          weight[j] *= g.color[j];
        }
        if (weight.every((v) => v === 0)) break;
        const a = random(),
          b = 2 * Math.PI * random();
        const dir = normal.map(
          (x, k) =>
            x * Math.sqrt(1 - a) + Math.sqrt(a) * (g.tangent[k] * Math.cos(b) + g.bitangent[k] * Math.sin(b)),
        );
        const [hit, dist] = oracle.trace(p, dir, id);
        if (hit < 0) break;
        if (!depth) first[hit]++;
        p = p.map((x, k) => x + dist * dir[k]);
        id = hit;
      }
      for (let j = 0; j < 3; j++) {
        mean[j] += rgb[j] / N;
        square[j] += rgb[j] ** 2 / N;
      }
    }
    const se = mean.map((x, k) => Math.sqrt(Math.max(0, square[k] - x * x) / (N - 1)));
    assert(dirs.every((d) => Math.abs(first[d.owner] / N - d.mass) < 0.008));
    assert(mean.every((x, k) => x >= atVertex.lower[k] - 5 * se[k] && x <= atVertex.upper[k] + 5 * se[k]));
    assert(atVertex.settled);
    results.push({
      approach: u,
      domainMass: dirs.map((d) => d.mass),
      firstHit: dirs.map((d) => first[d.owner] / N),
      limit: atVertex.lower,
      paths: N,
      epsilon,
      reference: mean,
      standardError: se,
    });
  }
  return { coupled, skew, remoteMass: face.remoteMass, results, angularSplit: edgeRemainder(cone, receiver) };
}
const rays = [
    [1, 0, 1],
    [0, 1, 1],
    [-1, 0, 1],
    [0, -1, 1],
  ],
  four = fixture(false, true);
four.rectangles = rays.map((a, i) => {
  const b = rays[(i + 1) % rays.length];
  return {
    id: 'pyramid ' + i,
    center: a.map((v, k) => v + b[k]),
    axisU: a,
    axisV: b,
    color: i === 0 ? [0.5, 0.6, 0.7] : z,
    emission: [{ powers: [0, 0, 0], rgb: [0.1 + 0.2 * i, 0.4 - 0.08 * i, 0.2 + 0.05 * i] }],
  };
});
const fourFacets = measure(false, true, four);
function angularPower() {
  const room = fixture(true, true),
    e = [
      [0.2, 0.35, 0.1],
      [0.65, 0.12, 0.4],
      [0.08, 0.5, 0.24],
    ],
    rho = [
      [0.4, 0.5, 0.7],
      [0.8, 0.6, 0.55],
      [0.65, 0.75, 0.5],
    ];
  room.rectangles.forEach((s, i) => {
    s.color = rho[i];
    s.emission[0].rgb = e[i];
  });
  const field = compilePhysicalField(sceneGeometry(room)),
    oracle = referenceGeometry(room);
  const n = unit(cross(room.rectangles[0].axisU, room.rectangles[0].axisV)),
    cone = boundarySectors(field, 0, z, n).cone;
  const query = evaluatePhysical(field, 0, z, n, { approach: room.rectangles[0].center }),
    balance = query.angularBalance;
  const N = 131072,
    mean = z.slice(),
    sq = z.slice(),
    eps = 1e-5;
  const length = cone.reduce((s, f) => s + f.opening, 0);
  for (let t = 0; t < N; t++) {
    let h = random() * length,
      id = 0;
    while (id + 1 < cone.length && h >= cone[id].opening) h -= cone[id++].opening;
    const selected = id,
      f = cone[id],
      [a, b] = f.rays,
      v = unit(b.map((x, k) => x - dot(a, b) * a[k]));
    let p = a.map((x, k) => eps * (x * Math.cos(h) + v[k] * Math.sin(h)));
    const rgb = z.slice(),
      weight = one.slice();
    id = f.owner;
    for (;;) {
      for (let k = 0; k < 3; k++) {
        rgb[k] += weight[k] * e[id][k];
        weight[k] *= rho[id][k];
      }
      const s = oracle.faces[id],
        m = cone.find((f) => f.owner === id).normal,
        r = random(),
        phi = random() * 2 * Math.PI;
      const d = m.map(
        (x, k) =>
          x * Math.sqrt(1 - r) +
          Math.sqrt(r) * (s.tangent[k] * Math.cos(phi) + s.bitangent[k] * Math.sin(phi)),
      );
      const [hit, dist] = oracle.trace(p, d, id);
      if (hit < 0) break;
      p = p.map((x, k) => x + dist * d[k]);
      id = hit;
    }
    for (let k = 0; k < 3; k++) {
      const x = length * balance.channels[k].weights[selected] * rgb[k];
      mean[k] += x / N;
      sq[k] += (x * x) / N;
    }
  }
  const se = mean.map((x, k) => Math.sqrt((sq[k] - x * x) / (N - 1)));
  const exact = balance.channels.map((c) => {
    assert(c.weightedOutgoing[0] === c.weightedOutgoing[1]);
    return c.weightedOutgoing[0];
  });
  assert(exact.every((x, k) => Math.abs(x - mean[k]) < 5 * se[k]));
  assert(!query.settled);
  return {
    weightedOutgoing: exact,
    reference: mean,
    standardError: se,
    paths: N,
    epsilon: eps,
    pointwise: [query.lower, query.upper],
  };
}
const directional = measure(false, true),
  allOrders = measure(true, false);
assert(Math.abs(directional.results[0].limit[0] - directional.results.at(-1).limit[0]) > 0.01);
function viewVertices(edits, width, height) {
  const pose = sceneGeometry(buildRoom(edits)),
    field = compilePhysicalField(pose);
  const scan = new Scanlines(
    new WebAssembly.Module(readFileSync(new URL('../src/fillet-kernel.wasm', import.meta.url))),
  );
  scan.prepare(pose);
  const frame = scan.render(START_CAMERA, width, height);
  let visible = 0,
    vertices = 0;
  for (let j = 0; j < frame.runs.length; j += 4) {
    const [a, b, y, id] = frame.runs.subarray(j, j + 4);
    if (id < 0) continue;
    for (let x = a; x < b; x++) {
      const { p, n } = frame.surfaceAt(x, y, id);
      visible++;
      if (boundarySectors(field, id, p, n)?.cone) vertices++;
    }
  }
  return { edits, width, height, visible, vertices };
}
console.log(
  JSON.stringify(
    {
      studio: [
        inventory({ slats: 1 }),
        inventory({ slats: 9, secondBlind: true, layout: 'alternate', floor: 'blue' }),
      ],
      referenceViews: [
        viewVertices({ slats: 1 }, 256, 144),
        viewVertices({ slats: 1, illumination: 'ceiling' }, 192, 108),
        viewVertices(
          { slats: 9, secondBlind: true, secondAngle: -0.87, floor: 'blue', layout: 'alternate' },
          96,
          54,
        ),
        viewVertices({ slats: 1, angle: -0.8028514559173916 }, 96, 54),
      ],
      directional,
      allOrders,
      fourFacets,
      integratedUnequalVertex: angularPower(),
    },
    null,
    2,
  ),
);

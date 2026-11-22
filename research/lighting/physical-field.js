// Offline comparison functions. No renderer imports this evaluator or its enclosures.
import { dot, cross, sub, unit } from '../../src/cpu-geometry.js';
import {
  contactInventory,
  boundarySectors,
  remoteLampVisibility,
  vertexDirections,
} from '../../src/boundary-measure.js';
import { componentPower } from '../../src/optical-power.js';
import { opticalSupports, opticalExtent, incidentCeiling, sidedCapacity } from '../../src/transport-support.js';
import { geometricCeiling, extremalReturn, uniformEquilibrium } from '../../src/equilibrium-comparison.js';
import { opticalTopology } from '../../src/optical-topology.js';
import { obstructed } from '../../src/optical-incidence.js';
import { visibleKernel } from '../../src/transfer-density.js';
import { at, obstacleFaces, visibleAperture, cosineMeasure } from '../../src/angular-aperture.js';
import {
  projectedFillet,
  curvedMeasure,
  apertureMeasures,
  weightedAperture,
  jointLampAperture,
} from '../../src/conic-aperture.js';
import { shadowVolume } from '../../src/visibility.js';
import { square, projectedFootprint, partitionReceiver, split, intersection } from './aperture-partition.js';
import { validateEmission } from '../../src/spatial-emission.js';
import { compileIncidence, bindIncidence } from '../../src/optical-incidence.js';
const black = () => [0, 0, 0],
  sum = (a, b) => a.map((x, k) => x + b[k]),
  mul = (a, b) => a.map((x, k) => x * b[k]);
const key = (s, p) => p.map((x, i) => x - s.center[i]);
export function emission(s, p) {
  const d = key(s, p),
    v = black();
  for (const t of s.emission ?? []) {
    const g = t.powers.reduce((s, n, i) => s * d[i] ** n, 1);
    for (let c = 0; c < 3; c++) v[c] += t.rgb[c] * g;
  }
  return v;
}
function emissionBounds(s) {
  const half = s.axes
    ? [0, 1, 2].map((k) => s.axes.reduce((a, v, i) => a + Math.abs(v[k]) * s.halfSize[i], 0))
    : s.axisU.map((x, k) => Math.abs(x) + Math.abs(s.axisV[k]));
  return (s.emission ?? []).reduce(
    ([lo, hi], t) => {
      const extent = t.powers.reduce((a, n, k) => a * half[k] ** n, 1),
        constant = t.powers.every((n) => !n),
        odd = t.powers.some((n) => n % 2);
      return [
        lo.map((x, k) => x + Math.min(t.rgb[k] * extent, t.rgb[k] * (constant ? extent : odd ? -extent : 0))),
        hi.map((x, k) => x + Math.max(t.rgb[k] * extent, t.rgb[k] * (constant ? extent : odd ? -extent : 0))),
      ];
    },
    [black(), black()],
  );
}
function traceUV(s, p) {
  const n = unit(cross(s.axisU, s.axisV)),
    d = sub(p, s.center),
    du = cross(s.axisV, n),
    dv = cross(n, s.axisU);
  return [dot(du, d) / dot(du, s.axisU), dot(dv, d) / dot(dv, s.axisV)];
}
// Filter only unambiguous strict interiors in binary64. At a contact use
// exact signs on the oriented supporting plane, including all tangent traces.
function chartMembership(poly, u, v) {
  let positive = false,
    negative = false,
    near = false;
  for (let i = 0; i < poly.length; i++) {
    const [x, y] = poly[i],
      [a, b] = poly[(i + 1) % poly.length];
    const d = (a - x) * (v - y) - (b - y) * (u - x);
    const err =
      32 *
      Number.EPSILON *
      ((Math.abs(a) + Math.abs(x) + 1) * (Math.abs(v) + Math.abs(y) + 1) +
        (Math.abs(b) + Math.abs(y) + 1) * (Math.abs(u) + Math.abs(x) + 1));
    positive ||= d > err;
    negative ||= d < -err;
    near ||= Math.abs(d) <= err;
    if (positive && negative) return -1;
  }
  return near ? 0 : 1;
}
function closestDistance(s, l) {
  if (s.axes) {
    const d = sub(l, s.center);
    return Math.max(
      0,
      Math.hypot(...s.axes.map((a, i) => Math.max(0, Math.abs(dot(a, d)) - s.halfSize[i] + s.radius))) -
        s.radius,
    );
  }
  const [u, v] = traceUV(s, l),
    n = unit(cross(s.axisU, s.axisV));
  if (Math.abs(u) <= 1 && Math.abs(v) <= 1) return Math.abs(dot(n, sub(l, s.center)));
  const vs = square.map(([a, b]) => at(s, a, b));
  return Math.min(
    ...vs.map((a, i) => {
      const e = sub(vs[(i + 1) % 4], a),
        p = sub(l, a),
        t = Math.max(0, Math.min(1, dot(p, e) / dot(e, e)));
      return Math.hypot(...p.map((x, k) => x - t * e[k]));
    }),
  );
}
export function compilePhysicalField(pose) {
  if (!pose.lampRGB.every((x) => Number.isFinite(x) && x >= 0))
    throw RangeError('The lamp requires finite nonnegative RGB power.');
  for (const s of pose.shapes) {
    if (!s.color.every((x) => Number.isFinite(x) && x >= 0 && x <= 1))
      throw RangeError('Diffuse reflectance lies between zero and one.');
    if (s.emission) validateEmission(s.emission);
  }
  const { shapes, lightPosition: lamp, lampRGB } = pose,
    topology = opticalTopology(shapes, lamp),
    supports = opticalSupports(shapes, topology.supportingPlanes),
    directionalCaps = sidedCapacity(supports, topology.halfspaceOwners),
    incidence = compileIncidence(shapes),
    shadows = bindIncidence(incidence, lamp),
    obstacles = obstacleFaces(shapes);
  const verts = shapes.map((s) =>
    s.axes
      ? Array.from({ length: 8 }, (_, i) =>
          s.axes.reduce(
            (p, a, k) => p.map((v, j) => v + a[j] * s.halfSize[k] * ((i >> k) & 1 ? 1 : -1)),
            s.center,
          ),
        )
      : square.map(([u, v]) => at(s, u, v)),
  );
  // Only lamp-visible points on the source can attain its direct maximum.
  // Removing the inner opaque cores enlarges their visible aperture.
  const lampCaps = shapes.map((s, i) => {
    if (!lampRGB.some((v) => v > 0)) return 0;
    if (s.axes) {
      const r = closestDistance(s, lamp);
      return r ? 1 / r ** 2 : Infinity;
    }
    const h = Math.abs(dot(supports.normals[i], sub(lamp, s.center)));
    if (!h) return 0;
    const [u, v] = traceUV(s, lamp),
      polys = visibleAperture(obstacles, lamp, i, -1, s, undefined, 'inner');
    let nearest = Infinity;
    for (const poly of polys) {
      if (chartMembership(poly, u, v) >= 0) {
        nearest = Math.min(nearest, h);
        continue;
      }
      const corners = poly.map(([x, y]) => at(s, x, y));
      for (const [a, q] of corners.entries()) {
        const edge = sub(corners[(a + 1) % corners.length], q),
          rel = sub(lamp, q),
          d = dot(edge, edge);
        const t = d ? Math.min(1, Math.max(0, dot(edge, rel) / d)) : 0;
        nearest = Math.min(nearest, Math.hypot(...rel.map((x, k) => x - t * edge[k])));
      }
    }
    const guard =
      128 *
      Number.EPSILON *
      (1 + Math.hypot(...lamp) + Math.hypot(...s.center) + Math.hypot(...s.axisU) + Math.hypot(...s.axisV));
    const r = Math.max(h - guard, nearest - guard, 0);
    return r ? (h + guard) / r ** 3 : Infinity;
  });
  const possibleByOwner = [];
  const areas = shapes.map(emissionBounds),
    domains = Array.from({ length: topology.components }, () => ({
      rho: black(),
      source: black(),
      emission: black(),
      members: new Set(),
      escape: false,
    }));
  domains[topology.exterior].escape = true;
  const traces = topology.traces.map((pieces, i) =>
    pieces.map((t) => ({ ...t, uv: t.vertices.map((p) => traceUV(shapes[i], p)) })),
  );
  // A curved obstacle can further disconnect free space. Omitting its barrier
  // only enlarges a component for an upper bound. Assign a curved source to
  // every chamber until its placement is independently certified.
  for (const [i, s] of shapes.entries()) {
    const possible = s.axes
      ? topology.possibleDomains(verts[i])
      : [...new Set(traces[i].flatMap((t) => [t.front, t.back]))];
    possibleByOwner.push(possible);

    for (const j of possible) {
      const d = domains[j];
      d.members.add(i);
      for (let k = 0; k < 3; k++) {
        d.rho[k] = Math.max(d.rho[k], s.color[k]);
        d.emission[k] = Math.max(d.emission[k], areas[i][1][k]);
        const direct = lampRGB[k] && topology.lampDomains.includes(j) ? lampRGB[k] * lampCaps[i] : 0;
        d.source[k] = Math.max(d.source[k], s.color[k] === 0 ? 0 : s.color[k] * direct);
      }
    }
  }
  for (const d of domains)
    d.returnBound = d.rho.map((r, k) => {
      const s = d.source[k] + r * d.emission[k];
      return s === 0 && r < 1 ? 0 : r < 1 ? s / (1 - r) : Infinity;
    });
  for (const [id, d] of domains.entries()) {
    const members = [...d.members],
      hasLamp = topology.lampDomains.includes(id);
    d.destinations = shapes.map((s, i) =>
      (topology.halfspaceOwners[i] ?? [members, members]).map((side) =>
        side.filter((j) => j !== i && d.members.has(j)),
      ),
    );
    const nodes = members.flatMap((i) =>
      shapes[i].axes
        ? [2 * i]
        : [0, 1]
            .filter((side) => traces[i].some((t) => (side ? t.back : t.front) === id))
            .map((side) => 2 * i + side),
    );
    d.nodeHigh = [];
    d.low = [];
    d.high = [];
    d.signedFloor = [];
    for (let k = 0; k < 3; k++) {
      const rho = (i) => shapes[i].color[k],
        minimum = Math.min(0, ...members.map((i) => areas[i][0][k]));
      // If termwise bounds cannot certify a nonnegative authored polynomial,
      // retain a signed comparison for all potentially negative returns.
      d.signedFloor[k] = minimum === 0 ? 0 : d.rho[k] < 1 ? minimum / (1 - d.rho[k]) : -Infinity;
      const nodeRho = (a) => rho(a >> 1);
      const upper = (a) => {
        const i = a >> 1,
          n = supports.normals[i],
          front = n && dot(n, sub(lamp, shapes[i].center)) > 0;
        const power = hasLamp && (!n || front === (a % 2 === 0)) ? rho(i) * lampRGB[k] : 0;
        return Math.max(0, areas[i][1][k]) + (power ? power * lampCaps[i] : 0);
      };
      const high = geometricCeiling(
        nodes,
        upper,
        nodeRho,
        directionalCaps,
        extremalReturn(nodes, upper, nodeRho, true, d.escape),
        supports.capacity,
      );
      d.nodeHigh.push(high);
      const ownerValues = (table) =>
        new Map(members.map((i) => [i, Math.max(0, table.get(2 * i) ?? 0, table.get(2 * i + 1) ?? 0)]));
      d.high[k] = { ...high, outgoing: ownerValues(high.outgoing), incoming: ownerValues(high.incoming) };
      d.low[k] = extremalReturn(members, (i) => Math.max(0, areas[i][0][k]), rho, false, d.escape);
    }
    d.constant = uniformEquilibrium(d, shapes);
    d.rank = d.nodeHigh.map((q) => nodes.toSorted((a, b) => q.outgoing.get(b) - q.outgoing.get(a)));
  }
  const emitters = [];
  for (const [i, s] of shapes.entries()) {
    if (s.axes) continue;
    const n = unit(cross(s.axisU, s.axisV)),
      height = dot(n, sub(lamp, s.center));
    if (areas[i][1].some((x) => x > 0)) emitters.push({ owner: i, side: 0, poly: square, kind: 'emission' });
    if (!height || !s.color.some((v) => v > 0) || !lampRGB.some((v) => v > 0)) continue;
    const contours = [];
    const planar = obstacles.map((o, j) => {
      if (!shapes[j].axes) return o;
      const silhouette = projectedFillet(s, shapes[j], lamp);
      if (!silhouette) return o;
      contours.push(silhouette);
      return null;
    });
    const onlyVisible = visibleAperture(planar, lamp, i, -1, s, undefined, 'outer');
    for (const poly of onlyVisible) {
      emitters.push({
        owner: i,
        side: Math.sign(height),
        poly,
        kind: 'lamp',
        contours,
        height: Math.abs(height),
      });
    }
  }
  const directions = [
    [1, 0, 0],
    [0, 1, 0],
    [0, 0, 1],
    ...shapes.filter((s) => !s.axes).map((s) => unit(cross(s.axisU, s.axisV))),
  ];
  const intervals = verts.map((v) =>
    directions.map((d) => {
      const x = v.map((p) => dot(p, d));
      return [Math.min(...x), Math.max(...x)];
    }),
  );
  const blockers = shapes.map((_, i) =>
    shapes.map((_, j) =>
      obstacles.map((o, k) => {
        if (k === i || k === j) return null;
        const separated = directions.some((_, a) => {
          const [u, v] = intervals[k][a],
            [p, q] = intervals[i][a],
            [r, s] = intervals[j][a];
          return (v <= Math.min(p, r) && Math.max(q, s) > v) || (u >= Math.max(q, s) && Math.min(p, r) < u);
        });
        return separated ? null : o;
      }),
    ),
  );
  const uniformDomains = traces.map((ts) =>
    [...new Set(ts.map((t) => t.front))].length === 1 && [...new Set(ts.map((t) => t.back))].length === 1
      ? [ts[0].front, ts[0].back]
      : null,
  );
  const groups = shapes
    .map((face, owner) => ({
      face,
      owner,
      normal: face.axes ? null : cross(face.axisU, face.axisV),
      sources: emitters.filter((e) => e.owner === owner),
    }))
    .filter((g) => g.sources.length);
  const receivers = shapes.map((_, i) =>
    groups
      .filter((g) => g.owner !== i)
      .map((g) => ({ ...g, blockers: blockers[i][g.owner].flatMap((o, j) => (o ? [j] : [])) })),
  );
  const traceSets = traces.map((ts) =>
    ['front', 'back'].map((side) => {
      const counts = new Map();
      for (const t of ts) counts.set(t[side], (counts.get(t[side]) ?? 0) + 1);
      const main = [...counts].sort((a, b) => b[1] - a[1])[0]?.[0];
      return { main, others: ts.filter((t) => t[side] !== main).map((t) => ({ uv: t.uv, id: t[side] })) };
    }),
  );
  const power = componentPower(pose, topology, traces, possibleByOwner, obstacles, areas);
  return {
    pose,
    power,
    supports,
    contacts: contactInventory(shapes, supports.pairs),
    lampCones: obstacles.map((o) =>
      Object.fromEntries(
        ['inner', 'outer'].map((kind) => [
          kind,
          o[kind].map((face) => shadowVolume(face, lamp)).filter(Boolean),
        ]),
      ),
    ),
    topology,
    possibleByOwner,
    traces,
    traceSets,
    uniformDomains,
    domains,
    areas,
    obstacles,
    receivers,
    incidence,
    shadows,
    emitters,
  };
}
export function physicalTrace(field, owner, p, n) {
  const s = field.pose.shapes[owner];
  if (s.axes)
    return field.possibleByOwner[owner].length === 1
      ? field.possibleByOwner[owner]
      : field.topology.locate(p, n);
  const normal = unit(cross(s.axisU, s.axisV)),
    [u, v] = traceUV(s, p),
    front = dot(n, normal) > 0;
  if (field.uniformDomains[owner]) return [field.uniformDomains[owner][front ? 0 : 1]];
  const set = field.traceSets[owner][front ? 0 : 1];
  for (const t of set.others) {
    const hit = chartMembership(t.uv, u, v);
    if (hit === 0) return field.topology.locate(p, n, owner);
    if (hit > 0) return [t.id];
  }
  return [set.main];
}
export function geometryKernel(field, i, p, n, j, q, m) {
  return visibleKernel(field.incidence,i,p,n,j,q,m);
}
export function evaluatePhysical(field, owner, p, n, { transport = true, approach } = {}) {
  const support = boundarySectors(field, owner, p, n);
  const sides = field.topology.halfspaceOwners[owner];
  if (
    !support?.coincidentOwners &&
    sides &&
    !sides[dot(n, field.supports.normals[owner]) > 0 ? 0 : 1].length
  ) {
    const d = sub(field.pose.lightPosition, p),
      r = Math.hypot(...d),
      s = field.pose.shapes[owner],
      h = dot(n, d);
    const value = emission(s, p).map(
      (e, k) => e + (h > 0 && !obstructed(field.shadows,p,owner) ? (s.color[k] * field.pose.lampRGB[k] * h) / r ** 3 : 0),
    );
    return {
      domains: physicalTrace(field, owner, p, n),
      direct: value,
      lower: value,
      upper: value,
      indirectLower: black(),
      indirectUpper: black(),
      settled: true,
    };
  }
  if (support?.cone) return onVertex(field, owner, p, n, support, transport, approach);
  if (approach && support?.measures) {
    const sides = support.measures.filter((m) => dot(approach, m.tangent) > 0);
    if (sides.length) support.measures = sides;
  }
  const ids = support?.measures
    ? [...new Set(support.measures.map((m) => m.domain))]
    : support?.unresolved
      ? field.topology.locate(p, n, owner).filter((i) => field.domains[i].members.has(owner))
      : physicalTrace(field, owner, p, n);
  if (!ids.length) throw Error('Position lies outside the physical boundary');
  if (!support && ids.length === 1) return onTrace(field, owner, p, n, ids, transport);
  let fields;
  if (support?.unresolved) {
    // At a vertex several approach directions can have different weak
    // limits. Preserve the component bounds until its solid-angle measure
    // is known, including exact constants in a sealed component.
    fields = ids.map((id) => {
      const d = field.domains[id],
        owners = support.coincidentOwners ?? [owner];
      if (d.constant || (!support.coincidentOwners && field.pose.shapes[owner].color.every((v) => v === 0)))
        return onTrace(field, owner, p, n, [id], transport);
      const emitted = owners.map((i) => emission(field.pose.shapes[i], p)),
        base = [0, 1, 2].map((k) => Math.min(...emitted.map((e) => e[k]))),
        upper = d.high.map((q) => Math.max(...owners.map((i) => q.outgoing.get(i) ?? q.global))),
        lower = base.map((v, k) => Math.min(v, upper[k], d.signedFloor[k] < 0 ? d.signedFloor[k] : v));
      return {
        domains: [id],
        direct: base,
        directUpper: upper,
        lower,
        upper,
        indirectLower: lower.map((v, k) => Math.min(0, v)),
        indirectUpper: upper.map((v, k) => v - base[k]),
        settled: false,
      };
    });
  } else
    fields = (support?.measures ?? ids.map((domain) => ({ domain }))).map(({ domain, atom }) => {
      if (!atom || field.domains[domain].constant) return onTrace(field, owner, p, n, [domain], transport);
      const a = onTrace(field, owner, p, n, [domain], transport, {
        owners: [atom.owner],
        planes: [atom.normal],
        fraction: 1 - atom.mass,
      });
      const b = onTrace(field, atom.owner, p, atom.normal, [domain], transport, {
        owners: [owner],
        planes: [n],
        fraction: 1 - atom.mass,
      });
      const rho = field.pose.shapes[owner].color,
        other = field.pose.shapes[atom.owner].color;
      const solve = (left, right, r, k) =>
        r[k] === 0 ? left : (left + r[k] * atom.mass * right) / (1 - rho[k] * other[k] * atom.mass ** 2);
      const bound = (key, from, to, r) => from[key].map((x, k) => solve(x, to[key][k], r, k));
      const lower = bound('lower', a, b, rho),
        upper = bound('upper', a, b, rho);
      const echo = (key, remote) =>
        a[key].map((v, k) => v + (rho[k] === 0 ? 0 : rho[k] * atom.mass * remote[k]));
      return {
        domains: [domain],
        direct: a.direct,
        directUpper: a.directUpper ?? a.direct,
        lower,
        upper,
        indirectLower: echo('indirectLower', bound('lower', b, a, other)),
        indirectUpper: echo('indirectUpper', bound('upper', b, a, other)),
        settled:
          a.settled && (b.settled || rho.every((v) => v === 0)) && lower.every((v, k) => v === upper[k]),
      };
    });
  if (fields.length === 1) return fields[0];
  const extent = (key, fn) => [0, 1, 2].map((k) => fn(...fields.map((f) => f[key][k])));
  const lower = extent('lower', Math.min),
    upper = extent('upper', Math.max);
  return {
    domains: ids,
    direct: extent('direct', Math.min),
    directUpper: [0, 1, 2].map((k) => Math.max(...fields.map((f) => (f.directUpper ?? f.direct)[k]))),
    indirectLower: extent('indirectLower', Math.min),
    indirectUpper: extent('indirectUpper', Math.max),
    lower,
    upper,
    settled: fields.every((f) => f.settled) && lower.every((x, k) => x === upper[k]),
  };
}
function onVertex(field, owner, p, n, { cone, domain }, transport, approach) {
  if (field.domains[domain].constant) return onTrace(field, owner, p, n, [domain], transport);
  const parts = cone.map((face) => {
    const others = cone.filter((f) => f !== face);
    const remote = onTrace(field, face.owner, p, face.normal, [domain], transport, {
      owners: others.map((f) => f.owner),
      planes: others.map((f) => f.normal),
      fraction: face.remoteMass,
    });
    return { face, remote, rho: field.pose.shapes[face.owner].color };
  });
  const self = parts.find((q) => q.face.owner === owner),
    directions = vertexDirections(cone, owner, approach);
  const solve = (key, select) => {
    const common = [0, 1, 2].map((k) =>
      select(...parts.map(({ remote, face, rho }) => remote[key][k] / (1 - rho[k] * (1 - face.remoteMass)))),
    );
    const local = common.map((value, k) => {
      if (!self.rho[k]) return 0;
      if (!directions) return self.rho[k] * (1 - self.face.remoteMass) * value;
      let sum = 0;
      for (const d of directions) {
        const q = parts.find((v) => v.face.owner === d.owner);
        sum += d.mass * (q.remote[key][k] + (q.rho[k] ? q.rho[k] * (1 - q.face.remoteMass) * value : 0));
      }
      return self.rho[k] * sum;
    });
    return local;
  };
  const low = solve('lower', Math.min),
    hi = solve('upper', Math.max),
    r = self.remote;
  // Reciprocity on the spherical link fixes one integral of the complete
  // directional solution, even when unequal materials prevent local closure.
  const angularBalance = [0, 1, 2].map((k) => {
    if (parts.some((q) => q.rho[k] === 0)) return null;
    const weights = parts.map((q) => 1 / q.rho[k] - 1 + q.face.remoteMass);
    const power = (key) => parts.reduce((s, q) => s + (q.face.opening * q.remote[key][k]) / q.rho[k], 0);
    const interval = [power('lower'), power('upper')];
    if (directions && low[k] !== hi[k] && interval.every(Number.isFinite)) {
      const extremes = (key, select) => {
        const c = select(...parts.map((q) => q.remote[key][k] / (1 - q.rho[k] * (1 - q.face.remoteMass))));
        return parts.map((q) => q.remote[key][k] + q.rho[k] * (1 - q.face.remoteMass) * c);
      };
      const floors = extremes('lower', Math.min),
        caps = extremes('upper', Math.max);
      const integral = (values) => values.reduce((a, v, j) => a + v * parts[j].face.opening * weights[j], 0);
      let cap = 0,
        minimum = 0,
        maximum = 0;
      const u = unit(approach);
      for (const d of directions) {
        const j = parts.findIndex((q) => q.face.owner === d.owner),
          s = Math.min(1, dot(d.normal, u)),
          c = Math.sqrt(Math.max(0, 1 - s * s));
        // The closest direction in this source plane maximizes the
        // radial integral. The remaining numerator cosine is at most one.
        cap = Math.max(cap, (Math.atan2(s, -c) / s + c) / (2 * Math.PI * s * weights[j]));
        minimum += d.mass * floors[j];
        maximum += d.mass * caps[j];
      }
      const guard = 1e-12 * (1 + Math.abs(interval[0]) + Math.abs(interval[1]) + Math.abs(integral(caps)));
      if (Number.isFinite(cap) && Number.isFinite(guard)) {
        hi[k] = Math.min(
          hi[k],
          self.rho[k] * (minimum + cap * Math.max(0, interval[1] - integral(floors) + guard)),
        );
        low[k] = Math.max(
          low[k],
          self.rho[k] * (maximum - cap * Math.max(0, integral(caps) - interval[0] + guard)),
        );
      }
    }
    return { weights, weightedOutgoing: interval };
  });
  const lower = sum(r.lower, low),
    upper = sum(r.upper, hi);
  return {
    domains: [domain],
    angularBalance: { owners: parts.map((q) => q.face.owner), channels: angularBalance },
    direct: r.direct,
    directUpper: r.directUpper ?? r.direct,
    lower,
    upper,
    indirectLower: sum(r.indirectLower, low),
    indirectUpper: sum(r.indirectUpper, hi),
    settled: parts.every((q) => q.remote.settled) && lower.every((v, k) => v === upper[k]),
  };
}
function onTrace(field, owner, p, n, ids, transport, atom) {
  const { pose, topology, domains, obstacles } = field,
    s = pose.shapes[owner];
  const d = sub(pose.lightPosition, p),
    r = Math.hypot(...d),
    source = emission(s, p);
  const reaches =
    ids.some((i) => topology.lampDomains.includes(i)) &&
    dot(n, d) > 0 &&
    r > 0 &&
    pose.lampRGB.some((x) => x > 0);
  const visible = reaches
    ? atom
      ? remoteLampVisibility(field, owner, p, atom)
      : [!obstructed(field.shadows, p, owner)]
    : [false];
  const law = pose.lampRGB.map((x) => (r ? (x * Math.max(0, dot(n, d))) / r ** 3 : 0));
  const base = sum(source, mul(s.color, visible[0] ? law : black()));
  const directUpper =
    visible.length === 2 && visible[0] !== visible[1] ? sum(source, mul(s.color, law)) : base;
  const constant = domains[ids[0]].constant;
  if (constant || s.color.every((v) => v === 0)) {
    const value = constant ?? base,
      indirect = constant ? mul(s.color, constant) : black();
    return {
      domains: ids,
      direct: base,
      indirectLower: indirect,
      indirectUpper: indirect,
      lower: value,
      upper: value,
      settled: true,
    };
  }
  let exactEmission = true;
  const domain = domains[ids[0]],
    incidentLow = black(),
    emissionHigh = black(),
    deficit = black();
  const side = field.supports.normals[owner] && dot(n, field.supports.normals[owner]) <= 0 ? 1 : 0;
  const eligible = domain.destinations[owner][side];
  const otherOwners = atom ? eligible.filter((j) => !atom.owners.includes(j)) : eligible;
  const fraction = atom?.fraction ?? 1;
  const incomingMax = domain.high.map((e) => Math.max(0, ...otherOwners.map((i) => e.outgoing.get(i))));
  const incomingMin = domain.low.map((e, k) =>
    domain.signedFloor[k] < 0 ? domain.signedFloor[k] : e.incoming.get(owner),
  );
  const bound = [0, 1, 2].map((k) => Math.max(...ids.map((i) => domains[i].returnBound[k])));
  if (
    transport &&
    ids.some((i) => domains[i].source.some((x) => x > 0) || domains[i].emission.some((x) => x > 0))
  ) {
    const volumes = new Map();
    function gate(group, kind, native, record) {
      const masks = [];
      for (const j of group.blockers) {
        if (atom?.owners.includes(j)) continue;
        const curved = !!pose.shapes[j].axes;
        const label = curved ? 2 * j + (kind === 'inner' ? 1 : 0) : 2 * j;
        if (!volumes.has(label))
          volumes.set(label, obstacles[j][kind].map((b) => shadowVolume(b, p)).filter(Boolean));
        const footprints = volumes
          .get(label)
          .map((v) => projectedFootprint(group.face, v))
          .filter(Boolean);
        // For the inner enclosure a missing footprint still permits an actual
        // silhouette outside that core. Test against the outer barrier first.
        if (curved && native && (kind === 'inner' || footprints.length)) {
          const clip = projectedFillet(group.face, pose.shapes[j], p);
          if (clip) {
            native.push(clip);
            continue;
          }
        }
        if (curved && footprints.length && record) record.fallback = true;
        masks.push(...footprints);
      }
      return partitionReceiver(masks)
        .filter((c) => c.lit)
        .map((c) => {
          if (!atom) return c.uv;
          const s = group.face;
          let poly = c.uv;
          for (const m of atom.planes) {
            if (poly.length < 3) break;
            poly = split(poly, dot(m, s.axisU), dot(m, s.axisV), dot(m, sub(s.center, p)), 0, false)[0];
          }
          return poly;
        })
        .filter((poly) => poly.length >= 3);
    }
    for (const group of field.receivers[owner]) {
      if (!otherOwners.includes(group.owner)) continue;
      const { face } = group,
        h = dot(group.normal, sub(p, face.center));
      if (!h || !ids.some((i) => domains[i].members.has(group.owner))) continue;
      if (!group.sources.some((e) => e.side * h >= 0)) continue;
      const facing =
        dot(n, sub(face.center, p)) + Math.abs(dot(n, face.axisU)) + Math.abs(dot(n, face.axisV));
      if (facing <= 0) continue;
      const uniform = group.sources.some(
        (e) => e.kind === 'emission' && face.emission.every((t) => t.powers.every((v) => v === 0)),
      );
      const dynamicContours = [];
      const support = { fallback: false };
      const low = gate(group, 'outer', dynamicContours, support);
      let high;
      // Even one dimmer visible destination tightens the entire all-order
      // upper bound. A maximum keeps this valid across coincident footprints.
      const gaps = incomingMax.map((v, k) => v - domain.high[k].outgoing.get(group.owner));
      const clear = cosineMeasure(p, n, face, square);
      if (gaps.some((g, k) => Number.isFinite(g) && g * clear > deficit[k])) {
        const mass = low.reduce(
          (s, poly) =>
            s +
            (dynamicContours?.length
              ? curvedMeasure(p, n, face, poly, dynamicContours)[0]
              : cosineMeasure(p, n, face, poly)),
          0,
        );
        for (let k = 0; k < 3; k++)
          if (Number.isFinite(gaps[k])) deficit[k] = Math.max(deficit[k], mass * gaps[k]);
      }
      for (const e of group.sources) {
        if (e.side * h < 0) continue;
        const parts = (polys) =>
          e.poly === square
            ? polys
            : polys
                .map((poly) => (poly === square ? e.poly : intersection(e.poly, poly)))
                .filter((poly) => poly.length >= 3);
        const lowerParts = parts(low);
        if (e.kind === 'emission') {
          // A truncated contour is a comparison even when both floating endpoints agree.
          if (support.fallback || dynamicContours.length) exactEmission = false;
          if (uniform) {
            high ??= group.blockers.some((j) => pose.shapes[j].axes) ? gate(group, 'inner', []) : low;
            const sumMeasure = (polys, k) =>
              polys.reduce((z, poly) => {
                const v = curvedMeasure(p, n, face, poly, dynamicContours);
                if (v[0] !== v[1]) exactEmission = false;
                return z + v[k];
              }, 0);
            const lo = sumMeasure(lowerParts, 0),
              hi = sumMeasure(parts(high), 1),
              rgb = emission(face, face.center);
            for (let k = 0; k < 3; k++) {
              incidentLow[k] += rgb[k] * lo;
              emissionHigh[k] += rgb[k] * hi;
            }
            continue;
          }
          const reflected = (polys, k) =>
            polys.reduce((acc, poly) => {
              const interval = weightedAperture(p, n, face, poly, dynamicContours, field.areas[group.owner]);
              if (interval[0] !== interval[1]) exactEmission = false;
              return sum(acc, interval[k]);
            }, black());
          const v = reflected(lowerParts, 0);
          high ??= support.fallback ? gate(group, 'inner', []) : low;
          const upper = high === low && exactEmission ? v : reflected(parts(high), 1);
          for (let k = 0; k < 3; k++) {
            incidentLow[k] += v[k];
            emissionHigh[k] += upper[k];
          }
        } else {
          const masks = dynamicContours?.length ? [...e.contours, ...dynamicContours] : e.contours;
          for (const poly of lowerParts) {
            const measure = apertureMeasures(p, n, face, poly, masks, pose.lightPosition),
              mass = measure.cosine[0];
            if (!mass) continue;
            let farLamp2 = 0,
              farReceiver2 = 0,
              minCosine = Infinity;
            for (const [u, v] of poly) {
              const q = at(face, u, v),
                l = sub(q, pose.lightPosition),
                r = sub(q, p);
              farLamp2 = Math.max(farLamp2, dot(l, l));
              farReceiver2 = Math.max(farReceiver2, dot(r, r));
              minCosine = Math.min(minCosine, dot(n, r));
            }
            const floor = e.height / (farLamp2 * Math.sqrt(farLamp2));
            let weight = mass * floor;
            if (measure.solidAngle !== undefined && minCosine > 0) {
              const height = Math.abs(h) / Math.hypot(...group.normal);
              const minKernel = (height * minCosine) / (Math.PI * farReceiver2 * farReceiver2);
              weight += minKernel * Math.max(0, measure.solidAngle - floor * measure.area);
            }
            const joint = jointLampAperture(p, n, face, poly, masks, pose.lightPosition);
            if (joint) weight = Math.max(weight, joint.lower);
            for (let k = 0; k < 3; k++) incidentLow[k] += face.color[k] * pose.lampRGB[k] * weight;
          }
        }
      }
    }
  }
  const curvedOwners = otherOwners.filter((j) => pose.shapes[j].axes);
  const unknownEmission = [0, 1, 2].map((k) => Math.max(0, ...curvedOwners.map((j) => field.areas[j][1][k])));
  const incoming = bound.map((x, k) => (otherOwners.some((j) => pose.shapes[j].color[k] > 0) ? x : 0));
  const absorbedRatio = black(),
    angularCaps = new Float64Array(2 * pose.shapes.length);
  for (const j of otherOwners) {
    const q = pose.shapes[j],
      v = sub(q.center, p),
      extent = opticalExtent(q, n);
    const horizon = dot(n, v) + extent;
    if (horizon <= 0) continue;
    const dist = closestDistance(q, p);
    let angularLimit = 1,
      node = 2 * j;
    let cap = dist === 0 ? Infinity : 1 / (Math.PI * dist ** 2);
    if (!q.axes) {
      const m = field.supports.normals[j],
        offset = dot(m, v),
        height = Math.abs(offset);
      if (offset > 0) node++;
      angularLimit = (1 + Math.sign(offset) * dot(n, m)) / 2 + 64 * Number.EPSILON;
      if (!height) continue;
      cap = Math.min(cap, (height * horizon) / (Math.PI * dist ** 4));
    }
    angularCaps[node] = Math.min(
      field.supports.capacity[owner][j],
      angularLimit,
      field.supports.area[j] * cap * (1 + 128 * Number.EPSILON),
    );
    for (let k = 0; k < 3; k++)
      if (q.color[k] > 0)
        absorbedRatio[k] = Math.max(
          absorbedRatio[k],
          q.color[k] === 1 ? Infinity : (cap * q.color[k]) / (1 - q.color[k]),
        );
  }
  const budget = field.power[ids[0]].input[1];
  for (let k = 0; k < 3; k++)
    if (domain.signedFloor[k] >= 0 && budget[k] >= 0 && Number.isFinite(absorbedRatio[k]))
      incoming[k] = Math.min(incoming[k], budget[k] * absorbedRatio[k]);
  const indirectLower = mul(s.color, incidentLow);
  const indirectUpper = s.color.map((v, k) =>
    v === 0
      ? 0
      : v *
        (incoming[k] +
          (transport
            ? emissionHigh[k] + unknownEmission[k]
            : Math.max(...ids.map((i) => domains[i].emission[k])))),
  );
  for (let k = 0; k < 3; k++) {
    if (!s.color[k]) {
      indirectLower[k] = indirectUpper[k] = 0;
      continue;
    }
    const floor = s.color[k] * incomingMin[k] * fraction;
    indirectLower[k] = domain.signedFloor[k] < 0 ? floor : Math.max(indirectLower[k], floor);
    const allocated =
      incidentCeiling(domain.rank[k], angularCaps, domain.nodeHigh[k].outgoing, fraction) *
      (1 + 64 * angularCaps.length * Number.EPSILON);
    indirectUpper[k] = Math.min(
      indirectUpper[k],
      s.color[k] * allocated,
      s.color[k] * (fraction * incomingMax[k] - deficit[k]),
    );
  }
  const lower = sum(base, indirectLower),
    upper = sum(directUpper, indirectUpper);
  const terminal = s.color.every(
    (r, k) =>
      r === 0 ||
      ((transport ? exactEmission && unknownEmission[k] === 0 : domain.emission[k] === 0) &&
        otherOwners.every((j) => pose.shapes[j].color[k] === 0)),
  );
  return {
    domains: ids,
    direct: base,
    directUpper,
    indirectLower,
    indirectUpper,
    lower,
    upper,
    settled: terminal && lower.every((x, k) => x === upper[k]),
  };
}

// Outgoing radiance at the source and display are the same boundary function.
// The kernel maps its interval into a differential incident contribution at p.
export function transportDensityAt(field, receiver, source) {
  const k = geometryKernel(field, receiver.owner, receiver.p, receiver.n, source.owner, source.p, source.n);
  const light = evaluatePhysical(field, source.owner, source.p, source.n, { approach: source.approach });
  const support = boundarySectors(field, receiver.owner, receiver.p, receiver.n),
    direction = sub(source.p, receiver.p);
  const selected =
    receiver.approach && support?.measures?.filter((s) => dot(s.tangent, receiver.approach) > 0);
  const sides = selected?.length ? selected : support?.measures;
  const open = support?.cone
    ? [support.cone.every((f) => f.owner === receiver.owner || dot(f.normal, direction) > 0)]
    : sides?.map((s) => !s.atom || dot(s.atom.normal, direction) > 0);
  const lowerKernel = support?.unresolved || open?.includes(false) ? 0 : k,
    upperKernel = open?.length && open.every((v) => !v) ? 0 : k;
  const range = (v, fn) =>
    v.map((x) => (x === 0 ? 0 : fn(...[lowerKernel, upperKernel].map((m) => (m === 0 ? 0 : m * x)))));
  const lower = range(light.lower, Math.min);
  const upper = range(light.upper, Math.max);
  return {
    kernel: lowerKernel === upperKernel ? lowerKernel : null,
    kernelBounds: [lowerKernel, upperKernel],
    atoms:
      sides?.flatMap((s) => (s.atom ? [{ domain: s.domain, receiverTangent: s.tangent, ...s.atom }] : [])) ??
      [],
    ...(support?.cone
      ? {
          vertex: {
            remoteMass: support.cone.find((f) => f.owner === receiver.owner).remoteMass,
            directions: vertexDirections(support.cone, receiver.owner, receiver.approach),
          },
        }
      : {}),
    unresolvedContact: !!support?.unresolved,
    direct: range(light.direct, Math.min),
    directUpper: range(light.directUpper ?? light.direct, Math.max),
    lower,
    upper,
  };
}

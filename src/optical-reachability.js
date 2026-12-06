// Support of the positive diffuse resolvent. A negative result from a witness
// search never removes a possible exchange. No radiance is attached to a witness.
import { exact, addQ, divQ, dotQ, mulQ } from './authored-scalar.js';
import { point, dot, cross, plane, primitive } from './projective-geometry.js';
import {
  bindIncidence,
  excludesPolygon,
  materialSide,
  mutuallyObstructed,
  obstructed,
  zeroExchange,
} from './optical-incidence.js';
import { planeExtrema } from './shape-support.js';
import { subtractFootprint } from './optical-topology.js';
import { projectedIncidence } from './projected-incidence.js';
import { emissionAt } from './spatial-emission.js';

const channels = [0, 1, 2];
const mask = (test) => channels.reduce((bits, k) => bits | (test(k) ? 1 << k : 0), 0);
const coords = (p) => p.slice(0, 3).map((n) => ({ n, d: p[3] }));
const sideSign = (side) => (side ? -1n : 1n);
const opposite = (row) => row.map((n) => -n);
const towards = (a, b) => a.slice(0, 3).map((x, i) => b[i] * a[3] - x * b[3]);
const interior = (poly) => primitive(poly.reduce((s, p) => s.map((x, k) => x + p[k]), [0n, 0n, 0n, 0n]));

function hullFacets(points) {
  const [a, b] = points;
  if (!b) return [];
  const c = points.find((p) => cross(towards(a, b), towards(a, p)).some(Boolean));
  if (!c) return [];
  const face = (p, q, r) => plane(cross(towards(p, q), towards(p, r)), p);
  const base = face(a, b, c),
    d = points.find((p) => dot(base, p));
  if (!d) return [];
  const center = interior([a, b, c, d]);
  function triangle(p, q, r) {
    const row = face(p, q, r);
    return dot(row, center) > 0n ? { v: [p, q, r], row } : { v: [q, p, r], row: opposite(row) };
  }
  let hull = [
    [a, b, c],
    [a, b, d],
    [a, c, d],
    [b, c, d],
  ].map((v) => triangle(...v));
  for (const p of points) {
    const horizon = new Map();
    hull = hull.filter(({ v, row }) => {
      if (dot(row, p) >= 0n) return true;
      for (let i = 0; i < 3; i++) {
        const u = v[i],
          w = v[(i + 1) % 3],
          key = [u.join('/'), w.join('/')].sort().join('|');
        if (horizon.has(key)) horizon.delete(key);
        else horizon.set(key, [u, w]);
      }
      return false;
    });
    for (const [u, w] of horizon.values()) hull.push(triangle(u, w, p));
  }
  return [...new Map(hull.map(({ row }) => [row.join('/'), row])).values()];
}
// A third owner outside an inward facet cannot intercept positive solid
// angle from any receiver on two strictly separated source/receiver planes.
export function chordBlockers(geometry,i,j,first=geometry[i].vertices,second=geometry[j].vertices) {
  const a=geometry[i], b=geometry[j];
  const vertices=[...first,...second];
  const facets=hullFacets(vertices).filter(l=>l.slice(0,3).some(Boolean) && vertices.every(p=>dot(l,p)>=0n));
  return geometry.filter(g=>{
    if (g===a || g===b) return false;
    if (!g.sheet) return !facets.some(l=>planeExtrema(g.support,l)[1]<=0);
    const signs=vertices.map(p=>dot(g.sheet.support,p));
    if (signs.every(h=>h>=0n) || signs.every(h=>h<=0n)) return false;
    if (facets.some(l=>g.vertices.every(p=>dot(l,p)<=0n))) return false;
    return subtractFootprint(g.vertices,{edges:facets},g.sheet.support).inside.length>0;
  }).map(g=>g.owner);
}

const maskFromValue = (rgb) => mask((k) => rgb[k].n > 0n);
function mayEmit(law) {
  return mask((k) => (law.exactConstant ? law.exactConstant[k].n > 0n : law.terms.some((t) => t.rgb[k].n)));
}
// Restrict the authored cubic to the actual plane. A nonnegative,
// nonzero polynomial is positive on an open subset of every open patch.
function sheetEmission(law, g) {
  if (law.exactConstant || !g.sheet) return mayEmit(law);
  const row = g.sheet.support,
    k = row.slice(0, 3).findIndex((x) => x !== 0n),
    u = (k + 1) % 3,
    v = (k + 2) % 3;
  const q = (n) => ({ n, d: 1n }),
    zero = exact(0);
  const offset = addQ(dotQ(row.slice(0, 3).map(q), law.origin), q(row[3]));
  const expansion = [offset, q(row[u]), q(row[v])].map((x) => divQ(x, q(-row[k])));
  const coefficients = Array.from({ length: 16 }, () => channels.map(() => zero));
  for (const { powers, rgb } of law.terms) {
    // The exponent index is 4*i+j for the two free coordinates; the
    // authored total degree is at most three.
    let terms = new Map([[4 * powers[u] + powers[v], exact(1)]]);
    for (let n = 0; n < powers[k]; n++) {
      const next = new Map();
      for (const [index, value] of terms)
        for (const [t, shift] of [0, 4, 1].entries()) {
          const m = index + shift;
          next.set(m, addQ(next.get(m) ?? zero, mulQ(value, expansion[t])));
        }
      terms = next;
    }
    for (const [index, c] of terms)
      for (const channel of channels)
        coefficients[index][channel] = addQ(coefficients[index][channel], mulQ(c, rgb[channel]));
  }
  return mask((k) => coefficients.some((c) => c[k].n));
}
function components(n) {
  const parent = Array.from({ length: n }, (_, i) => i);
  function root(i) {
    while (parent[i] !== i) {
      parent[i] = parent[parent[i]];
      i = parent[i];
    }
    return i;
  }
  return {
    root,
    join: (a, b) => {
      parent[root(b)] = root(a);
    },
  };
}

// This graph contains every positive chord, even at a boundary position
// with the stated one-sided normal. An unpowered component is exactly dark
// under strict contraction. A possible chord is never used to prove light.
function possibleSupply(pose, geometry, topology, emissionMask, lamp, contractive) {
  const sides = geometry.map((g) => (g.sheet ? [0, 1] : [0]));
  const nodes = sides.flatMap((ss, i) => ss.map((side) => ({ owner: i, side })));
  const possible = nodes.map(({ owner, side }) => topology.halfspaceOwners[owner]?.[side]);
  const joins = channels.map(() => components(nodes.length));
  const rho = nodes.map(({ owner }) => mask((k) => pose.shapes[owner].color[k] > 0));
  const emit = nodes.map(({ owner }) => emissionMask[owner]);
  const excluded = new Map();
  const eye = point(pose.lightPosition);
  const supply = nodes.map(({ owner, side }, i) => {
    const g = geometry[owner],
      facing = !g.sheet || dot(g.sheet.support, eye) * sideSign(side) > 0n;
    const reaches = lamp && facing && (!g.sheet || !excludesPolygon(lamp, g.vertices, owner));
    return emit[i] | (reaches ? rho[i] & mask((k) => pose.lampRGB[k] > 0) : 0);
  });
  for (let i = 0; i < nodes.length; i++)
    for (let j = 0; j < i; j++) {
      const a = nodes[i].owner,
        b = nodes[j].owner;
      if (a === b || (possible[i] && !possible[i].includes(b)) || (possible[j] && !possible[j].includes(a)))
        continue;
      const pair = a * geometry.length + b;
      if (!excluded.has(pair)) excluded.set(pair, zeroExchange(geometry, a, b));
      if (excluded.get(pair)) continue;
      const both = rho[i] & rho[j];
      channels.forEach((k) => {
        if (both & (1 << k)) joins[k].join(i, j);
      });
      supply[i] |= rho[i] & emit[j];
      supply[j] |= rho[j] & emit[i];
    }
  const powered = joins.map(
    (g, k) => new Set(nodes.flatMap((_, i) => (supply[i] & (1 << k) ? [g.root(i)] : []))),
  );
  const dark = sides.map((ss) => ss.map(() => 0));
  nodes.forEach(({ owner, side }, i) => {
    dark[owner][side] = contractive & mask((k) => !powered[k].has(joins[k].root(i)));
  });
  const possibleClass = sides.map((ss) => ss.map(() => []));
  nodes.forEach(({ owner, side }, i) => {
    possibleClass[owner][side] = joins.map((g, k) => (rho[i] & (1 << k) ? g.root(i) : -1));
  });
  return { wholeDark: dark, possibleClass };
}

function slabPlanes(g) {
  return g.solid.rows.flatMap((axis, k) =>
    [-1n, 1n].map((sign) => [
      ...axis.slice(0, 3).map((x) => sign * x),
      axis[3] * sign - g.solid.core[k] - g.solid.radius,
    ]),
  );
}
function disjointNatives(a, b) {
  return [
    [a, b],
    [b, a],
  ].some(([g, h]) => slabPlanes(g).some((l) => planeExtrema(h.support, l)[0] > 0));
}
function clearSheet(g, sheet) {
  const [lo, hi] = planeExtrema(g.support, sheet.sheet.support);
  return (
    lo > 0 ||
    hi < 0 ||
    sheet.sheet.sides.some((l) => planeExtrema(g.support, l)[1] < 0) ||
    slabPlanes(g).some((l) => sheet.vertices.every((p) => dot(l, p) > 0n))
  );
}
function regularFirstHits(geometry, solids) {
  return solids.every(
    (g, j) =>
      solids.slice(0, j).every((h) => disjointNatives(g, h)) &&
      geometry.every(
        (s) =>
          !s.sheet ||
          clearSheet(g, s) ||
          (() => {
            // A plane cutting the interior cannot share positive area with a
            // smooth convex boundary. A possible tangent contact is left open.
            const [lo, hi] = planeExtrema(g.support, s.sheet.support);
            return lo < 0 && hi > 0;
          })(),
      ),
  );
}
function nativeAnchors(g, solids, geometry) {
  const sheets = geometry.filter((o) => o.sheet);
  if (!sheets.every((s) => clearSheet(g, s)) || !solids.every((h) => g === h || disjointNatives(g, h)))
    return false;
  // These sheets have positive projected area from every point of the native.
  const anchors = sheets.filter((s) => {
    const [lo, hi] = planeExtrema(g.support, s.sheet.support);
    return lo > 0 || hi < 0;
  });
  const pts = [...new Map(anchors.flatMap((o) => o.vertices.map((v) => [v.join('/'), v]))).values()];
  const hull = hullFacets(pts);
  return hull.length > 0 && hull.every((l) => planeExtrema(g.support, l)[0] > 0);
}

// A bounded air component whose entire planar boundary supports that
// component is a convex polyhedral enclosure. Inward facets are then a
// conservative cosine-law boundary with a uniform loss if an open facet
// absorbs in each channel. matchedRadiance checks that loss and the supply.
export function convexEnclosure(topology, geometry, owners, id) {
  if (id === topology.exterior || [...owners].some((i) => geometry[i].solid)) return false;
  const planes = [],
    vertices = [];
  for (const i of owners) {
    const traces = topology.traces[i].filter((t) => t.front === id || t.back === id);
    const front = traces.some((t) => t.front === id),
      back = traces.some((t) => t.back === id);
    if (front === back) return false;
    const row = geometry[i].sheet.support;
    planes.push(front ? row : opposite(row));
    for (const t of traces) vertices.push(...t.polygon);
  }
  return planes.length > 0 && planes.every((row) => vertices.every((p) => dot(row, p) >= 0n));
}

function inwardEdges(poly, normal) {
  const reference = interior(poly);
  return poly.map((v, i) => {
    const row = plane(cross(normal, towards(v, poly[(i + 1) % poly.length])), v);
    return dot(row, reference) > 0n ? row : opposite(row);
  });
}
function openOverlap(a, b) {
  return (
    !a.edges.some((l) => b.polygon.every((p) => dot(l, p) <= 0n)) &&
    !b.edges.some((l) => a.polygon.every((p) => dot(l, p) <= 0n))
  );
}
// Positive source area for an isotropic point lamp on a planar patch.
// A shadow meeting a receiver only on an edge cannot seed an area integral.
function opensToLamp(lamp, eye, g, side, polygon) {
  const row = g.sheet.support;
  if (!lamp || dot(row, eye) * sideSign(side) <= 0n) return false;
  let clear = [polygon];
  for (const h of lamp.groups) {
    if (h.owner === g.owner) continue;
    if (h.solid) return null;
    const b = h.bound;
    if (b.onPlane || polygon.every((p) => dot(b.behind, p) <= 0n)) continue;
    clear = clear.flatMap(
      (poly) => subtractFootprint(poly, { edges: [b.behind, ...b.sides] }, row).remainder,
    );
    if (!clear.length) return false;
  }
  return true;
}
export function opticalReachability(pose, geometry, topology, emission, domainValues) {
  const { shapes } = pose,
    solids = geometry.filter((g) => g.solid);
  const contractive = mask((k) => shapes.every((s) => s.color[k] < 1));
  const lamp = pose.lampRGB.some((x) => x > 0) ? bindIncidence(geometry, pose.lightPosition) : null;
  const firstHits = regularFirstHits(geometry, solids);
  const eye = point(pose.lightPosition);
  const emissionMask = geometry.map((g, i) => sheetEmission(emission[i], g));
  const { wholeDark, possibleClass } = possibleSupply(
    pose,
    geometry,
    topology,
    emissionMask,
    lamp,
    contractive,
  );
  const firstHitTargets = geometry.map((g, i) =>
    g.sheet
      ? topology.halfspaceOwners[i].map((list) => ({
          channels: firstHits
            ? contractive & mask((k) => shapes[i].color[k] > 0 && list.every((j) => shapes[j].color[k] > 0))
            : 0,
          native: list.some((j) => geometry[j].solid),
          sheets: list.filter((j) => geometry[j].sheet),
        }))
      : null,
  );
  const pieces = [],
    ports = [];
  const add = (owner, side, polygon, region, active, positions, dark, cell=null) => {
    const index = pieces.length,
      seeds = [];
    pieces.push({ owner, side, polygon, region, active, dark, positiveReturn: 0 });
    for (const { p, normal } of positions) {
      const q = coords(p),
        planeRow = plane(normal, p);
      const source = geometry[owner].sheet
        ? emissionMask[owner]
        : maskFromValue(emissionAt(emission[owner], q));
      const lit = lamp && dot(planeRow, eye) > 0n && !obstructed(lamp, q, owner);
      seeds.push({
        index,
        owner,
        p,
        q,
        plane: planeRow,
        cell,
        seed: source | mask((k) => lit && shapes[owner].color[k] > 0 && pose.lampRGB[k] > 0),
      });
    }
    ports.push(...seeds);
  };
  for (const g of geometry) {
    const i = g.owner;
    if (g.solid) {
      const active = firstHits && contractive & mask((k) => shapes.every((s) => s.color[k] > 0));
      const covers = active && nativeAnchors(g, solids, geometry);
      const positions = [];
      if (covers)
        for (let k = 0; k < 3; k++)
          for (const sign of [-1n, 1n]) {
            const f = g.support,
              h = mulQ({ n: sign, d: 1n }, addQ(f.core[k], f.radius));
            const p = point(f.center.map((x, j) => addQ(x, mulQ(h, f.dual[k][j]))));
            positions.push({ p, normal: g.solid.rows[k].slice(0, 3).map((x) => sign * x) });
          }
      add(i, 0, null, null, covers ? active : 0, positions, wholeDark[i][0]);
      continue;
    }
    const extent = solids.map((s) => planeExtrema(s.support, g.sheet.support));
    for (const t of topology.traces[i]) {
      const poly = t.polygon,
        p = interior(poly);
      // Arrangement cuts include all supporting planes. A finite sheet can
      // only touch the relative interior here if it overlaps coplanarly,
      // already rejected by preparation. Test native separation independently.
      const regular = solids.every((s, j) => {
        const [lo, hi] = extent[j];
        if (lo > 0 || hi < 0) return true;
        return s.solid.rows.some((row, k) =>
          [-1n, 1n].some((sign) => {
            const b = [
              ...row.slice(0, 3).map((x) => sign * x),
              row[3] * sign - s.solid.core[k] - s.solid.radius,
            ];
            return dot(b, p) > 0n && poly.every((v) => dot(b, v) >= 0n);
          }),
        );
      });
      for (const side of [0, 1]) {
        const region = side ? t.back : t.front,
          possible = topology.halfspaceOwners[i][side];
        const target = possible.some((j) => geometry[j].solid || dot(geometry[j].sheet.support, p) !== 0n);
        const dark = wholeDark[i][side] | mask((k) => domainValues[region]?.[k].n === 0n);
        const active = regular && target ? firstHitTargets[i][side].channels : 0;
        add(
          i,
          side,
          poly,
          region,
          active,
          regular && (active || emissionMask[i])
            ? [{ p, normal: g.sheet.support.slice(0, 3).map((x) => sideSign(side) * x) }]
            : [],
          dark,
          side ? t.backCell : t.frontCell,
        );
      }
    }
  }
  const baseCount = pieces.length,
    projectedPairs = [];
  // Exact completeness requires covering every possible incoming pair and
  // its supply. First-hit certificates can suffice without doing projection.
  const rho = shapes.map((s) => mask((k) => s.color[k] > 0));
  let exhaustive = contractive & mask((k) => !solids.length || !pose.lampRGB[k]);
  const needProjection = pieces.some((x) => x.polygon && rho[x.owner] & contractive & ~x.active & ~x.dark);
  if (!needProjection) exhaustive = 0;
  else
    for (const a of geometry)
      for (const b of geometry.slice(0, a.owner)) {
        const i = a.owner,
          j = b.owner,
          both = rho[i] & rho[j];
        const affected = contractive & (both | (rho[i] & emissionMask[j]) | (rho[j] & emissionMask[i]));
        if (!affected) continue;
        const cells = projectedIncidence(geometry, a, b);
        if (cells === null) {
          exhaustive &= ~affected;
          continue;
        }
        if (!cells.length) continue;
        const sides = [
          dot(a.sheet.support, b.vertices[0]) > 0n ? 0 : 1,
          dot(b.sheet.support, a.vertices[0]) > 0n ? 0 : 1,
        ];
        for (const polygons of cells) {
          const indices = [i, j].map((owner, d) => {
            const peer = d ? i : j,
              side = sides[d],
              polygon = polygons[d],
              index = pieces.length;
            const inflow = affected & rho[owner] & emissionMask[peer];
            pieces.push({
              owner,
              side,
              polygon,
              region: null,
              active: contractive & both,
              inflow,
              dark: wholeDark[owner][side],
              positiveReturn: 0,
              edges: inwardEdges(polygon, geometry[owner].sheet.support.slice(0, 3)),
            });
            return index;
          });
          projectedPairs.push(indices);
        }
      }
  const groups = channels.map(() => components(pieces.length));
  let witnesses = 0,
    tests = 0;
  for (let i = 0; i < ports.length; i++)
    for (let j = 0; j < i; j++) {
      const a = ports[i],
        b = ports[j],
        x = pieces[a.index],
        y = pieces[b.index];
      if (a.owner === b.owner || (x.region !== null && y.region !== null && x.region !== y.region)) continue;
      const common = x.active & y.active;
      if (
        !common ||
        !channels.some((k) => common & (1 << k) && groups[k].root(a.index) !== groups[k].root(b.index))
      )
        continue;
      if (dot(a.plane, b.p) <= 0n || dot(b.plane, a.p) <= 0n) continue;
      tests++;
      if (mutuallyObstructed(geometry, a.owner, a.q, b.owner, b.q)) continue;
      witnesses++;
      channels.forEach((k) => {
        if (common & (1 << k)) groups[k].join(a.index, b.index);
      });
    }
  // A source-only sheet still supplies an open set; it cannot relay
  // incident light through a channel in which its albedo vanishes.
  const sourcePorts = ports.filter((w) => w.seed & mask((k) => !shapes[w.owner].color[k]));
  for (const a of ports)
    for (const b of sourcePorts) {
      const powered = pieces[a.index].active & b.seed & mask((k) => !shapes[b.owner].color[k]);
      if (!powered || a.owner === b.owner || dot(a.plane, b.p) <= 0n || dot(b.plane, a.p) <= 0n) continue;
      if (!mutuallyObstructed(geometry, a.owner, a.q, b.owner, b.q)) a.seed |= powered;
    }
  const seeds = pieces.map((x) => (geometry[x.owner].sheet ? emissionMask[x.owner] : 0));
  const lampChannels = mask((k) => pose.lampRGB[k] > 0);
  for (let i = baseCount; i < pieces.length; i++) {
    const x = pieces[i];
    if (x.active & lampChannels && opensToLamp(lamp, eye, geometry[x.owner], x.side, x.polygon))
      seeds[i] |= x.active & lampChannels;
  }
  ports.forEach((w) => {
    seeds[w.index] |= w.seed;
  });
  function join(i, j) {
    const common = pieces[i].active & pieces[j].active;
    channels.forEach((k) => {
      if (common & (1 << k)) groups[k].join(i, j);
    });
  }
  projectedPairs.forEach(([i, j]) => join(i, j));
  for (let i = baseCount; i < pieces.length; i++) {
    const a = pieces[i];
    seeds[i] |= a.inflow;
    for (let j = 0; j < i; j++) {
      const b = pieces[j];
      if (a.owner !== b.owner || a.side !== b.side) continue;
      b.edges ??= inwardEdges(b.polygon, geometry[b.owner].sheet.support.slice(0, 3));
      if (!openOverlap(a, b)) continue;
      join(i, j);
      seeds[j] |= a.inflow;
      seeds[i] |= b.inflow ?? 0;
    }
  }
  // For a remaining undecided patch, pair its interior with an interior
  // of a physical opening in the adjacent air cell. Intersect this line
  // projectively with each candidate receiving plane. A strict open product
  // certifies the join; an air-cell connection on its own proves nothing.
  const poweredSets=()=>groups.map((g,k)=>new Set(seeds.flatMap((seed,i)=>seed&(1<<k)?[g.root(i)]:[])));
  let powered=poweredSets(), apertureJoins=0;
  const targetByOwner=geometry.map(()=>[[],[]]);
  for(const w of ports) if(geometry[w.owner].sheet) targetByOwner[w.owner][pieces[w.index].side].push(w.index);
  for(const a of ports) {
    const x=pieces[a.index], open=topology.openings.get(a.cell);
    if(!open) continue;
    const missing=()=>x.active & ~x.dark & ~exhaustive & mask(k=>!powered[k].has(groups[k].root(a.index)));
    if(!missing()) continue;
    for(const c of open) {
      if(dot(a.plane,c)<=0n) continue;
      for(const h of geometry) {
        if(!h.sheet || h.owner===a.owner) continue;
        const l=h.sheet.support, ha=dot(l,a.p), hc=dot(l,c);
        if(!hc || hc*(ha*c[3]-hc*a.p[3])<=0n) continue;
        const side=hc>0n?0:1, v=c.map((t,k)=>ha*t-hc*a.p[k]), y=primitive(v,v[3]<0n?-1n:1n);
        if(h.sheet.sides.some(l=>dot(l,y)<=0n)) continue;
        for(const j of targetByOwner[h.owner][side]){
          const b=pieces[j], common=missing() & b.active;
          if(!common || b.region!==x.region || !channels.some(k=>common&(1<<k) && groups[k].root(j)!==groups[k].root(a.index))) continue;
          b.edges??=inwardEdges(b.polygon,l.slice(0,3));
          if(b.edges.some(e=>dot(e,y)<=0n) || mutuallyObstructed(geometry,a.owner,a.q,h.owner,coords(y))) continue;
          join(a.index,j);apertureJoins++;powered=poweredSets();break;
        }
        if(!missing()) break;
      }
      if(!missing()) break;
    }
  }
  for (const [i, x] of pieces.entries()) {
    x.connected = groups.map((g, k) => (x.active & (1 << k) ? g.root(i) : -1));
    x.positiveReturn = (x.inflow ?? 0) | (x.active & mask((k) => powered[k].has(groups[k].root(i))));
    if (x.positiveReturn & x.dark) throw Error('Contradictory optical support certificates');
  }
  const projections = pieces.splice(baseCount);
  const noReturn = wholeDark.map((ss) => ss.map(() => exhaustive));
  for (const x of projections) noReturn[x.owner][x.side] &= ~x.positiveReturn;
  return {
    geometry,
    emission,
    wholeDark,
    possibleClass,
    firstHitTargets,
    pieces,
    projections,
    exhaustive,
    noReturn,
    lampChannels,
    tests,
    witnesses,
    apertureJoins,
  };
}

// Returns certified sign information on a regular, rational authored point.
// Null means that a contact or an exceptional chart trace needs its own law.
// Different lower labels alone never certify that an exchange vanishes.
export function regularSupportAt(support, owner, side, position) {
  const { geometry, emission } = support;
  const g = geometry[owner],
    p = point(position);
  if (materialSide(g, position) !== 0 || geometry.some((h) => h !== g && materialSide(h, position) <= 0))
    return null;
  const patches = support.pieces.filter((x) => x.owner === owner && x.side === side);
  if (!patches.length) return null;
  if (g.solid) {
    const { positiveReturn, dark, connected } = patches[0];
    return { positiveReturn, dark, connected };
  }
  if (g.sheet.sides.some((l) => dot(l, p) <= 0n)) return null;
  const first = support.firstHitTargets[owner][side];
  const seam =
    first.native || first.sheets.some((j) => dot(geometry[j].sheet.support, p)) ? first.channels : 0;
  let positiveReturn = 0,
    dark = support.wholeDark[owner][side],
    connected = [-1, -1, -1];
  const n = g.sheet.support.slice(0, 3);
  for (const patch of patches) {
    const v = patch.polygon;
    const h = v.map((a, i) => dot(n, cross(towards(a, v[(i + 1) % v.length]), towards(a, p))));
    if (h.some((x) => x < 0n) && h.some((x) => x > 0n)) continue;
    const covered = h.includes(0n) ? seam : 7;
    // If x belongs to X, its open equivalence class intersects each
    // certified neighboring interior that has x in its closure.
    positiveReturn |= patch.positiveReturn & covered;
    dark |= patch.dark;
    channels.forEach((k) => {
      if (patch.active & covered & (1 << k)) connected[k] = patch.connected[k];
    });
  }
  for (const x of support.projections) {
    if (x.owner !== owner || x.side !== side || x.edges.some((l) => dot(l, p) <= 0n)) continue;
    positiveReturn |= x.positiveReturn;
    channels.forEach((k) => {
      if (x.connected[k] >= 0) connected[k] = x.connected[k];
    });
  }
  const zeroReturn = support.exhaustive & ~positiveReturn;
  if (zeroReturn)
    dark |= zeroReturn & ~support.lampChannels & ~maskFromValue(emissionAt(emission[owner], position));
  return { positiveReturn, dark, connected, zeroReturn };
}

// Reciprocity classes describe the resolvent kernel between two positively
// reflecting regular endpoints, without its identity term.
export function regularExchangeSupport(support, a, b) {
  const A = regularSupportAt(support, a.owner, a.side, a.position),
    B = regularSupportAt(support, b.owner, b.side, b.position);
  if (!A || !B) return null;
  const ua = support.possibleClass[a.owner][a.side],
    ub = support.possibleClass[b.owner][b.side];
  const positive = mask((k) => A.connected[k] >= 0 && A.connected[k] === B.connected[k]);
  const zero = mask((k) => ua[k] < 0 || ub[k] < 0 || ua[k] !== ub[k]) | (support.exhaustive & ~positive);
  return { positive, zero };
}

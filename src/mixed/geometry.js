import { currentEdges, rectVertices } from '../sheet-geometry.js';
export { rectVertices };
// A convex face is also the angular domain seen from any point off its plane.
import { roundedBoxExtent } from '../rounded-box.js';
import { hitRoundedBox } from '../rounded-intersection.js';
import { roundedNormal } from './rounded-field.js';
import { roundedShadowKey, roundedShadows } from './rounded-shadow.js';
import { cross, dot, sub, unit } from '../cpu-geometry.js';
export { cross, dot, sub, unit };
export const scale = (v, s) => [v[0] * s, v[1] * s, v[2] * s];
export const add = (a, b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
export const at = (p, d, t) => [p[0] + d[0] * t, p[1] + d[1] * t, p[2] + d[2] * t];
export const mul = (a, b) => [a[0] * b[0], a[1] * b[1], a[2] * b[2]];
export const reflect = (v, n) => at(v, n, -2 * dot(v, n));
export const reflectPoint = (p, face) => at(p, face.n, -2 * dot(sub(p, face.center), face.n));
export const eps = 1e-8;
export function frame(n) {
  const u = unit(cross(Math.abs(n[1]) < 0.8 ? [0, 1, 0] : [1, 0, 0], n));
  return [u, cross(n, u)];
}
export function face(vertices, m, extra = {}) {
  const center = scale(vertices.reduce(add), 1 / vertices.length);
  const edges = vertices.map((a, i) => sub(vertices[(i + 1) % vertices.length], a));
  const n = unit(cross(edges[0], edges[1]));
  const sides = edges.map((e) => unit(cross(n, e)));
  const u = unit(edges[0]),
    v = cross(n, u);
  const ranges = [u, v].map((axis) => vertices.map((p) => dot(sub(p, center), axis)));
  return {
    vertices,
    center,
    n,
    sides,
    u,
    v,
    m,
    min: ranges.map((a) => Math.min(...a)),
    max: ranges.map((a) => Math.max(...a)),
    ...extra,
  };
}
// Keep at most the hulls belonging to a live scene revision. A reflected cut
// uses the mirror index and oriented plane; no source coordinate enters it.
const shadowsByPlanes=new WeakMap();
export function geometry(room, previousPlanes) {
  const shapes = [],
    regions = [],
    planes = new Map();
  let reusedPlanes = 0,
    builtPlanes = 0;
  const spectrum = (v, upper = Infinity) =>
    Array.isArray(v) && v.length === 3 && v.every((x) => Number.isFinite(x) && x >= 0 && x <= upper);
  if (room.lampRGB?.some((x) => x !== 0)) throw Error('The mixed field requires finite planar emission.');
  function authoredFace(vertices, m, extra) {
    if (vertices.length !== 4) throw Error('The packed material field requires quadrilateral faces.');
    if (vertices.some((p) => p.length !== 3 || p.some((x) => !Number.isFinite(x))))
      throw Error('Invalid material face vertex.');
    const key = JSON.stringify(vertices);
    let plane = previousPlanes?.get(key);
    if (plane) reusedPlanes++;
    else {
      plane = face(vertices);
      if (
        !plane.n.every(Number.isFinite) ||
        vertices.some((p) => Math.abs(dot(sub(p, plane.center), plane.n)) > 1e-9) ||
        plane.sides.some(
          (edge, i) =>
            !edge.every(Number.isFinite) || vertices.some((p) => dot(sub(p, vertices[i]), edge) < -1e-9),
        )
      )
        throw Error('The mixed field requires nondegenerate planar convex faces.');
      builtPlanes++;
    }
    planes.set(key, plane);
    return { ...plane, m, ...extra };
  }
  function insert(s) {
    const m = s.m;
    if (m.kind === 'diffuse' && !spectrum(m.color, 1)) throw Error('Invalid diffuse reflectance.');
    if ((m.kind === 'mirror' || m.kind === 'glossy') && !spectrum(m.reflectance, 1))
      throw Error('Invalid conductor reflectance.');
    if (m.kind === 'glossy' && !(m.roughness > 0 && m.roughness <= 1))
      throw Error('Invalid GGX slope roughness.');
    if (m.kind === 'thinGlass' && (!spectrum(m.transmittance, 1) || m.ior < 1))
      throw Error('Invalid thin glass transmittance or refractive index.');
    if (['thinGlass', 'dielectric'].includes(m.kind) && !(m.ior > 0 && Number.isFinite(m.ior)))
      throw Error('Invalid dielectric index.');
    if (!['diffuse', 'mirror', 'glossy', 'dielectric', 'thinGlass'].includes(m.kind))
      throw Error('Unsupported scattering law.');
    s.index = shapes.length;
    shapes.push(s);
    return s;
  }
  function region(m, bounds, facets, ball) {
    if (
      (m.phase !== undefined && m.phase !== 'isotropic') ||
      (m.anisotropy !== undefined && m.anisotropy !== 0)
    )
      throw Error('The mixed field requires an isotropic phase function.');
    if (!bounds.half.every((x) => x > 0 && Number.isFinite(x))) throw Error('Invalid optical region bounds.');
    const scattering = m.scattering ?? [0, 0, 0];
    if (!spectrum(m.absorption) || !spectrum(scattering)) throw Error('Invalid homogeneous medium.');
    const sigma = add(m.absorption, scattering);
    const r = {
      m,
      scattering,
      sigma,
      albedo: sigma.map((s, i) => (s ? scattering[i] / s : 0)),
      ...bounds,
      facets,
      ball,
      index: regions.length,
    };
    regions.push(r);
    return r;
  }
  for (const r of room.rectangles) {
    const m = r.material ?? { kind: 'diffuse', color: r.color };
    if (
      r.emission &&
      (r.emission.length !== 1 || r.emission[0].powers?.some((x) => x !== 0) || !spectrum(r.emission[0].rgb))
    )
      throw Error('The mixed field requires uniform emission on each finite source.');
    if (m.kind === 'dielectric') throw Error('A transmitting interface requires a closed solid.');
    const surface=insert(authoredFace(rectVertices(r), m, { name: r.id, le: r.emission?.[0].rgb }));
    const edges=currentEdges(r);
    if(edges){
      const axes=[r.axisU,r.axisV].map(a=>a.findIndex(v=>v!==0));
      if(axes.every((axis,i)=>axis>=0 && [r.axisU,r.axisV][i].every((v,k)=>k===axis||v===0)) && axes[0]!==axes[1]){
        surface.enclosureVertices=[[0,0],[1,0],[1,1],[0,1]].map(pair=>{
          const p=r.center.slice();for(let i=0;i<2;i++)p[axes[i]]=edges[i][pair[i]];return p;
        });
      }
    }
  }
  for (const b of room.roundedBoxes) {
    if (
      (!b.material || b.material.kind === 'diffuse') &&
      b.halfSize.every((h) => h > b.radius) &&
      b.radius > 0
    ) {
      // The author can replace the center or axes on a copied box. The
      // broad phase and the exact fillet must describe the same revision.
      const extent=roundedBoxExtent(b);
      const bounds={min:b.center.map((x,k)=>x-extent[k]),max:b.center.map((x,k)=>x+extent[k])};
      insert({
        name: b.id,
        center: b.center,
        axes: b.axes,
        halfSize: b.halfSize,
        fillet: b.radius,
        box: b,
        bounds,
        m: b.material ?? { kind: 'diffuse', color: b.color },
      });
      continue;
    }
    if (!b.halfSize.every((h) => h === b.radius) || b.material?.kind !== 'dielectric')
      throw Error('Expected a uniform dielectric sphere');
    if (b.material.scattering?.some((x) => x > 0))
      throw Error('The scattering volume basis requires planar boundaries.');
    const s = insert({ name: b.id, center: b.center, radius: b.radius, m: b.material });
    s.region = region(b.material, { center: b.center, half: b.halfSize }, null, s);
  }
  for (const solid of room.solids ?? []) {
    const facets = solid.faces.map((f) =>
      insert(
        authoredFace(
          f.map((i) => solid.vertices[i]),
          solid.material,
          { name: solid.id, closed: true },
        ),
      ),
    );
    const low = [0, 1, 2].map((k) => Math.min(...solid.vertices.map((v) => v[k]))),
      high = [0, 1, 2].map((k) => Math.max(...solid.vertices.map((v) => v[k])));
    if (solid.material.kind === 'dielectric') {
      const edges = new Map();
      for (const f of solid.faces)
        for (let j = 0; j < f.length; j++) {
          const a = f[j],
            b = f[(j + 1) % f.length],
            key = a + ',' + b;
          edges.set(key, (edges.get(key) ?? 0) + 1);
        }
      if (
        [...edges].some(([edge, count]) => count !== 1 || !edges.has(edge.split(',').reverse().join(','))) ||
        facets.some((f) => solid.vertices.some((p) => dot(f.n, sub(p, f.center)) > 1e-9))
      )
        throw Error('A dielectric solid must be closed, convex and consistently oriented.');
      const r = region(
        solid.material,
        { center: scale(add(high, low), 0.5), half: scale(sub(high, low), 0.5) },
        facets,
      );
      for (const s of facets) s.region = r;
    }
  }
  for (const m of room.media ?? []) region(m, { center: m.center, half: m.half });
  // Free air ends at the optical boundary of an immersed solid. Register only
  // intersecting bounds. The actual spherical or polyhedral chord determines
  // the displaced length in each query.
  for (const air of regions.filter((r) => !r.facets && !r.ball)) {
    const solids = regions.filter(
      (r) =>
        (r.facets || r.ball) &&
        r.center.every((x, k) => Math.abs(x - air.center[k]) < r.half[k] + air.half[k]),
    );
    if (solids.length) air.displacedBy = solids;
  }
  // Register the ordering of coincident optical interfaces at exact point contacts.
  // This keeps the limiting air gap when a sphere rests on an opaque face.
  for (const ball of shapes.filter((s) => s.radius)) {
    for (const f of shapes.filter((s) => s.vertices && s.m.kind === 'diffuse')) {
      const h = dot(sub(ball.center, f.center), f.n);
      if (Math.abs(Math.abs(h) - ball.radius) > 1e-13 * Math.max(1, ball.radius)) continue;
      const point = at(ball.center, f.n, -h),
        up = scale(f.n, Math.sign(h));
      if (f.sides.some((n, i) => dot(sub(point, f.vertices[i]), n) < 0)) continue;
      (ball.contacts ??= []).push({ other: f, point, dir: scale(up, -1) });
      (f.contacts ??= []).push({ other: ball, point, dir: up });
    }
  }
  const lamps = shapes.filter((s) => s.le),
    mirrors = shapes.filter((s) => s.m.kind === 'mirror');
  const edgeTemplates = new Map(), shadows=new Map();
  const mirrorKey=JSON.stringify(mirrors.map(m=>[m.index,m.n,m.center]));
  const previous=shadowsByPlanes.get(previousPlanes);
  let reusedShadows=0,builtShadows=0;
  for (const s of shapes) if (s.fillet) {
    const key=roundedShadowKey(s,s.fillet);
    const old=previous?.mirrorKey===mirrorKey?previous.shadows.get(key):undefined;
    if(old){s.shadow=old;reusedShadows++;}
    else{s.shadow=roundedShadows(s,mirrors,edgeTemplates);builtShadows++;}
    shadows.set(key,s.shadow);
  }
  shadowsByPlanes.set(planes,{mirrorKey,shadows});
  return {
    shapes,
    regions,
    lamps,
    mirrors,
    panes: shapes.filter((s) => s.m.kind === 'thinGlass'),
    planes,
    reusedPlanes,
    builtPlanes,
    reusedShadows,
    builtShadows,
  };
}
export function sphereSpan(p, d, b) {
  const off = sub(p, b.center),
    along = dot(off, d),
    perp = cross(off, d),
    disc = b.radius * b.radius - dot(perp, perp);
  if (disc <= 0) return null;
  const h = Math.sqrt(disc);
  return [-along - h, -along + h];
}
export function span(r, p, d, end) {
  let a = 0,
    b = end;
  if (r.ball) {
    const s = sphereSpan(p, d, r.ball);
    if (!s) return null;
    a = Math.max(a, s[0]);
    b = Math.min(b, s[1]);
  } else if (r.facets) {
    for (const f of r.facets) {
      const inward = dot(sub(f.center, p), f.n),
        slope = dot(d, f.n);
      if (Math.abs(slope) < 1e-14) {
        if (inward <= 0) return null;
        continue;
      }
      if (slope > 0) b = Math.min(b, inward / slope);
      else a = Math.max(a, inward / slope);
      if (b <= a) return null;
    }
  } else {
    for (let i = 0; i < 3; i++) {
      const delta = r.center[i] - p[i];
      if (Math.abs(d[i]) < 1e-14) {
        if (Math.abs(delta) >= r.half[i]) return null;
        continue;
      }
      const t = delta / d[i],
        h = Math.abs(r.half[i] / d[i]);
      a = Math.max(a, t - h);
      b = Math.min(b, t + h);
      if (b <= a) return null;
    }
  }
  return b > a ? [a, b] : null;
}
export function mediumLength(region, p, d, interval) {
  const [a, b] = interval;
  let length = b - a;
  for (const solid of region.displacedBy ?? []) {
    const cut = span(solid, p, d, b);
    if (cut) length -= Math.max(0, cut[1] - Math.max(a, cut[0]));
  }
  return Math.max(0, length);
}
export function firstHit(g, p, d, origin = -1) {
  const hit = (shape, point, t) => {
    const n = shape.fillet ? roundedNormal(shape, point) : (shape.n ?? unit(sub(point, shape.center)));
    return { shape, point, n, t, side: dot(n, d) < 0 ? 0 : 1 };
  };
  const prior = g.shapes[origin];
  for (const link of (prior?.index === origin && !g.interfacesOnly ? prior.contacts : null) ?? []) {
    if (dot(d, link.dir) > 0 && Math.hypot(...sub(p, link.point)) <= 2e-12)
      return hit(link.other, link.point, 0);
  }
  let t = Infinity,
    shape = null;
  for (const s of g.shapes) {
    let h;
    if (s.fillet) {
      if (s.index === origin) continue;
      const bounds = s.bounds;
      if (bounds) {
        let lo = 0,
          hi = t;
        for (let k = 0; k < 3; k++) {
          if (d[k] === 0) {
            if (p[k] < bounds.min[k] || p[k] > bounds.max[k]) {
              hi = -1;
              break;
            }
          } else {
            const a = (bounds.min[k] - p[k]) / d[k],
              b = (bounds.max[k] - p[k]) / d[k];
            lo = Math.max(lo, Math.min(a, b));
            hi = Math.min(hi, Math.max(a, b));
          }
        }
        if (hi < lo) continue;
      }
      h = hitRoundedBox(s.box, p, d, eps, t)?.t ?? Infinity;
    } else if (s.radius) {
      if (origin === s.index) {
        h = -2 * dot(sub(p, s.center), d);
      } else {
        const v = sphereSpan(p, d, s);
        if (!v) continue;
        h = v[0] > eps ? v[0] : v[1];
      }
    } else {
      if (s.index === origin) continue;
      const denom = dot(d, s.n);
      if (Math.abs(denom) < 1e-13) continue;
      h = dot(sub(s.center, p), s.n) / denom;
      if (h <= eps || h >= t) continue;
      const q = at(p, d, h);
      if (s.sides.some((n, i) => dot(sub(q, s.vertices[i]), n) < -1e-12)) continue;
    }
    if (h > eps && h < t) {
      t = h;
      shape = s;
    }
  }
  if (!shape) return null;
  const point = at(p, d, t);
  for (const link of (g.interfacesOnly ? null : shape.contacts) ?? []) {
    if (dot(d, link.dir) < 0 && Math.hypot(...sub(point, link.point)) <= 2e-12)
      return hit(link.other, link.point, t);
  }
  return hit(shape, point, t);
}

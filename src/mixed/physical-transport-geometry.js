// Read the authored primitives for continuous transfer. Do not request a
// lighting packet, medium basis, visibility directory or rounded shadow mesh.
import { face, rectVertices, at, dot, sub, add, scale } from './geometry.js';
import { roundedBoxExtent } from '../rounded-box.js';
export function physicalTransportGeometry(room, saved) {
  const shapes = [],
    regions = [];
  const put = (s) => {
    s.index = shapes.length;
    shapes.push(s);
    return s;
  };
  // These are geometric face frames on authored vertices. Keep only the
  // previous scene's physical faces. Rebind emission, material, contacts
  // and medium membership for every revision, even on a geometry match.
  const previous = saved?.faceGeometry ?? [],
    frames = [];
  const work = { faceFramesBuilt: 0, faceFramesReused: 0, coordinateComparisons: 0 };
  function putFace(vertices, material, extra) {
    const old = previous[frames.length];
    const same =
      old &&
      old.vertices.length === vertices.length &&
      vertices.every((p, i) =>
        p.every((v, k) => {
          work.coordinateComparisons++;
          return v === old.vertices[i][k];
        }),
      );
    let frame = old;
    if (!same) {
      work.faceFramesBuilt++;
      frame = face(vertices, undefined);
      if (saved) {
        for (const vec of [
          ...vertices,
          ...frame.sides,
          frame.center,
          frame.n,
          frame.u,
          frame.v,
          frame.min,
          frame.max,
        ])
          Object.freeze(vec);
        Object.freeze(vertices);
        Object.freeze(frame.sides);
        Object.freeze(frame);
      }
    } else work.faceFramesReused++;
    frames.push(frame);
    return put({ ...frame, m: material, ...extra });
  }
  const medium = (m, extra) => {
    if ((m.anisotropy ?? 0) !== 0 || (m.phase ?? 'isotropic') !== 'isotropic')
      throw Error('anisotropic medium');
    const scattering = m.scattering ?? [0, 0, 0],
      sigma = add(m.absorption, scattering);
    if (!sigma.every(Number.isFinite) || sigma.some((x) => x < 0)) throw Error('invalid extinction');
    const r = { ...extra, scattering, sigma };
    regions.push(r);
    return r;
  };
  for (const r of room.rectangles) {
    if (r.emission && (r.emission.length !== 1 || r.emission[0].powers?.some((v) => v !== 0)))
      throw Error('nonuniform emitter');
    putFace(rectVertices(r), r.material ?? { kind: 'diffuse', color: r.color }, {
      name: r.id,
      le: r.emission?.[0].rgb,
    });
  }
  for (const b of room.roundedBoxes) {
    const m = b.material ?? { kind: 'diffuse', color: b.color };
    if (b.halfSize.every((x) => x === b.radius) && m.kind === 'dielectric') {
      const ball = put({ name: b.id, center: b.center, radius: b.radius, m });
      ball.region = medium(m, { center: b.center, half: b.halfSize, ball });
    } else {
      const e = roundedBoxExtent(b);
      put({
        name: b.id,
        center: b.center,
        axes: b.axes,
        halfSize: b.halfSize,
        fillet: b.radius,
        m,
        bounds: { min: sub(b.center, e), max: add(b.center, e) },
      });
    }
  }
  for (const s of room.solids ?? []) {
    const facets = s.faces.map((f) =>
      putFace(
        f.map((i) => s.vertices[i].slice()),
        s.material,
        { name: s.id },
      ),
    );
    if (s.material.kind === 'dielectric' && facets.length) {
      const region = medium(s.material, { facets });
      for (const f of facets) f.region = region;
    }
  }
  for (const m of room.media ?? []) medium(m, { center: m.center, half: m.half });
  for (const ball of shapes.filter((s) => s.radius))
    for (const sheet of shapes.filter((s) => s.vertices && s.m.kind === 'diffuse')) {
      const h = dot(sheet.n, sub(ball.center, sheet.center));
      if (Math.abs(Math.abs(h) - ball.radius) > 2e-12) continue;
      const point = at(ball.center, sheet.n, -h);
      if (sheet.sides.every((n, i) => dot(n, sub(point, sheet.vertices[i])) >= 0))
        (ball.contacts ??= []).push({ other: sheet, point });
    }
  if (saved) saved.faceGeometry = frames;
  return { work, shapes, regions, lamps: shapes.filter((s) => s.le) };
}

import { coefficientBound } from './coefficient-bound.js';
import { lightWork } from '../../src/light-work.js';
import { cross, dot, unit } from '../../src/cpu-geometry.js';
import { compilePhysicalField } from './physical-field.js';
import { compileRoomResponse } from './room-response.js';
import { visibleAperture } from '../../src/angular-aperture.js';
import { projectedFootprint } from './aperture-partition.js';
const edgesOf = (poly) =>
  (poly.reduce((z, p, i) => {
    const q = poly[(i + 1) % poly.length];
    return z + p[0] * q[1] - p[1] * q[0];
  }, 0) < 0
    ? poly.toReversed()
    : poly
  ).map(([x, y], i, oriented) => {
    const [a, b] = oriented[(i + 1) % oriented.length];
    return [y - b, a - x, x * b - y * a];
  });
export function compileSurfaceLight(pose, inspect, resolved) {
  lightWork.sceneCompilations++;
  const field = compilePhysicalField(pose),
    response = compileRoomResponse(field, resolved);
  const shapes = pose.shapes,
    lamp = pose.lightPosition;
  const surfaces = shapes.map((s, i) => {
    const n = field.supports.normals[i];
    const axesUV =
      n &&
      [cross(s.axisV, n), cross(n, s.axisU)].map((a, k) => a.map((x) => x / dot(a, k ? s.axisV : s.axisU)));
    const lit =
      n &&
      visibleAperture(
        field.obstacles.map((o, j) => (shapes[j].axes ? null : o)),
        lamp,
        i,
        -1,
        s,
        undefined,
        'outer',
      ).map(edgesOf);
    const shadow = {
      eye: lamp,
      groups: field.shadows.groups.filter(
        (g, j) =>
          j !== i &&
          (!n || (shapes[j].axes && field.lampCones[j].outer.some((c) => projectedFootprint(s, c)))),
      ),
    };
    const sides = (n ? [0, 1] : [0]).map((side) => {
      const node = 2 * i + side;
      const region = (id) => {
        const d = field.domains[id];
        return {
          id,
          constant: d.constant,
          upper: d.nodeHigh.map((x) => x.outgoing.get(node) ?? x.global),
          lamp: field.topology.lampDomains.includes(id),
        };
      };
      const set = field.traceSets[i][side];
      const possibilities = field.possibleByOwner[i];
      const main = n
        ? region(set.main)
        : possibilities.length === 1
          ? region(possibilities[0])
          : {
              constant: null,
              upper: [0, 1, 2].map((k) => Math.max(...possibilities.map((id) => region(id).upper[k]))),
              lamp: possibilities.some((id) => region(id).lamp),
            };
      const groups = [];
      for (const j of response.incoming[node]) {
        const t = response.ports[j].target,
          bySupport = new Map();
        for (const r of [t, ...response.supplied[j]]) {
          if (!r.rgb.some((x) => x > 0)) continue;
          let g = bySupport.get(r.poly);
          if (!g) {
            g = {
              sourceOwner: response.ports[j].source.owner,
              edges: r.edges,
              n: t.law.n,
              offset: dot(t.law.n, t.law.origin),
              terms: [],
            };
            bySupport.set(r.poly, g);
            groups.push(g);
          }
          g.terms.push([
            ...r.anchor,
            r.scale,
            ...r.rgb.map((v) =>
              r.ratioHeight ? v / r.ratioHeight : (v * (r.factor ?? 1) * r.scale) / Math.sqrt(Math.PI),
            ),
            r.ratioHeight ?? 0,
          ]);
        }
      }
      return {
        region: main,
        cuts: n ? set.others.map((t) => ({ region: region(t.id), edges: edgesOf(t.uv) })) : [],
        lit,
        shadow,
        groups,
      };
    });
    return { n, axesUV, center: s.center, color: s.color, emission: s.emission ?? [], sides };
  });
  response.certificate.coefficientBound = coefficientBound(field, surfaces, response.cavity);
  inspect?.(field, response);
  const c = response.cavity;
  const cavity = c && {
    responses: c.responses,
    wallReturn: c.wallReturn,
    drive: c.drive,
    wallPower: c.wallPower,
    vertices: c.vertices,
    paperNode: c.paperNode,
    wallNode: c.wallNode,
    gap: c.gap,
  };
  return {
    pose,
    surfaces,
    cavity,
    lamp,
    lampRGB: pose.lampRGB,
    lampOn: pose.lampRGB.some((x) => x > 0),
    certificate: response.certificate,
    components: field.topology.components,
  };
}

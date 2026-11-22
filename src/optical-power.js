import { transferIntegral } from './light-work.js';
// Integrated balance for the same diffuse field. On an optical component,
// absorbed power plus escaped radiance equals authored and intercepted power.
import { cross, dot } from './cpu-geometry.js';
import { visibleAperture } from './angular-aperture.js';
import { apertureMeasures, projectedFillet } from './conic-aperture.js';
const zero = () => [0, 0, 0];
function binomial(n, k) {
  let v = 1;
  for (let i = 1; i <= k; i++) v *= (n + 1 - i) / i;
  return v;
}
export function planarPower(s, poly) {
  transferIntegral();
  const moment = Array.from({ length: 4 }, () => zero().concat(0));
  for (let e = 0; e < poly.length; e++) {
    const [u, v] = poly[e],
      [x, y] = poly[(e + 1) % poly.length],
      h = x - u,
      k = y - v;
    if (!k) continue;
    for (let i = 0; i <= 3; i++)
      for (let j = 0; i + j <= 3; j++) {
        let integrated = 0;
        for (let a = 0; a <= i + 1; a++)
          for (let b = 0; b <= j; b++)
            integrated +=
              (binomial(i + 1, a) * binomial(j, b) * u ** (i + 1 - a) * h ** a * v ** (j - b) * k ** b) /
              (a + b + 1);
        moment[i][j] += (k * integrated) / (i + 1);
      }
  }
  const scale = Math.sign(moment[0][0]) * Math.hypot(...cross(s.axisU, s.axisV)),
    rgb = zero();
  for (const term of s.emission) {
    let terms = [[0, 0, 1]];
    for (const [k, n] of term.powers.entries())
      for (let i = 0; i < n; i++)
        terms = terms.flatMap(([a, b, c]) => [
          [a + 1, b, c * s.axisU[k]],
          [a, b + 1, c * s.axisV[k]],
        ]);
    const mass = scale * terms.reduce((z, [a, b, c]) => z + c * moment[a][b], 0);
    for (let k = 0; k < 3; k++) rgb[k] += term.rgb[k] * mass;
  }
  return rgb;
}
// A centered offset box has zero odd moments. Reflection in each body axis
// diagonalizes its quadratic moment. Integrate the true flats, arcs and caps.
export function roundedPower(s, terms = s.emission ?? []) {
  transferIntegral();
  const r = s.radius,
    a = s.halfSize.map((v) => v - r),
    sphere = 4 * Math.PI * r * r;
  let area = sphere;
  const moment = a.map((v) => sphere * (v * v + v * r + (r * r) / 3));
  for (let i = 0; i < 3; i++) {
    const planar = 8 * a[(i + 1) % 3] * a[(i + 2) % 3],
      cylinder = 4 * Math.PI * r * a[i];
    area += planar + cylinder;
    for (let k = 0; k < 3; k++) {
      moment[k] += planar * (k === i ? (a[k] + r) ** 2 : a[k] ** 2 / 3);
      moment[k] += cylinder * (k === i ? a[k] ** 2 / 3 : a[k] ** 2 + (4 * a[k] * r) / Math.PI + (r * r) / 2);
    }
  }
  const rgb = zero();
  for (const term of terms) {
    const dims = term.powers.flatMap((power, i) => Array(power).fill(i));
    const mass =
      dims.length === 0
        ? area
        : dims.length === 2
          ? moment.reduce((z, m, i) => z + m * s.axes[i][dims[0]] * s.axes[i][dims[1]], 0)
          : 0;
    for (let k = 0; k < 3; k++) rgb[k] += term.rgb[k] * mass;
  }
  return rgb;
}
// The six charts parameterize all directions from the lamp exactly. They
// carry no light state. Within each, the solid angle escaping to infinity
// is the unblocked part of the chart beyond the entire finite scene.
function interceptedDirections(pose, obstacles) {
  const { lightPosition: eye, shapes } = pose;
  const size =
    1 +
    Math.max(
      1,
      ...shapes.flatMap((s) =>
        s.center.map(
          (x, k) =>
            Math.abs(x - eye[k]) +
            (s.axes ? s.halfSize.reduce((a, b) => a + b, 0) : Math.abs(s.axisU[k]) + Math.abs(s.axisV[k])),
        ),
      ),
    );
  const axis = (k) => [0, 1, 2].map((i) => +(i === k)),
    sky = [0, 0];
  for (let i = 0; i < 3; i++)
    for (const sign of [-1, 1]) {
      const n = axis(i).map((x) => x * sign),
        face = {
          center: eye.map((x, k) => x + size * n[k]),
          axisU: axis((i + 1) % 3).map((x) => x * size),
          axisV: axis((i + 2) % 3).map((x) => x * size),
        };
      const masks = [],
        remaining = obstacles.map((o, j) => {
          const clip = shapes[j].axes && projectedFillet(face, shapes[j], eye);
          if (clip) {
            masks.push(clip);
            return null;
          }
          return o;
        });
      for (const [k, kind] of ['outer', 'inner'].entries()) {
        const clear = visibleAperture(remaining, eye, -1, -1, face, undefined, kind);
        for (const poly of clear) {
          const m = apertureMeasures(eye, n, face, poly, masks, eye);
          sky[k] += m.solidAngle ?? Math.PI * m.cosine[k] * (k ? Math.sqrt(3) : 1);
        }
      }
    }
  return [Math.max(0, 4 * Math.PI - sky[1]), Math.min(4 * Math.PI, Math.max(0, 4 * Math.PI - sky[0]))];
}
export function componentPower(pose, topology, traces, possible, obstacles, emissionRange) {
  const power = Array.from({ length: topology.components }, () => ({
    emitted: [zero(), zero()],
    lampSteradians: [0, 0],
  }));
  for (const [i, s] of pose.shapes.entries()) {
    if (!s.emission?.length) continue;
    if (s.axes) {
      const rgb = roundedPower(s),
        area = roundedPower(s, [{ powers: [0, 0, 0], rgb: [1, 1, 1] }])[0];
      for (const id of possible[i])
        for (let k = 0; k < 3; k++) {
          power[id].emitted[0][k] +=
            possible[i].length === 1 ? rgb[k] : Math.min(0, emissionRange[i][0][k]) * area;
          power[id].emitted[1][k] +=
            possible[i].length === 1
              ? rgb[k]
              : emissionRange[i][0][k] >= 0
                ? Math.max(0, rgb[k])
                : Math.max(0, emissionRange[i][1][k]) * area;
        }
    } else
      for (const f of traces[i]) {
        const rgb = planarPower(s, f.uv);
        for (const id of [f.front, f.back])
          for (let j = 0; j < 2; j++) for (let k = 0; k < 3; k++) power[id].emitted[j][k] += rgb[k];
      }
  }
  if (pose.lampRGB.some((v) => v > 0)) {
    const directional = topology.lampDomains.includes(topology.exterior)
      ? interceptedDirections(pose, obstacles)
      : null;
    for (const id of topology.lampDomains)
      power[id].lampSteradians = id === topology.exterior ? directional : [0, 4 * Math.PI];
    if (topology.lampDomains.length === 1 && topology.lampDomains[0] !== topology.exterior)
      power[topology.lampDomains[0]].lampSteradians = [4 * Math.PI, 4 * Math.PI];
    if (topology.lampDomains.length > 1)
      for (const id of topology.lampDomains) power[id].lampSteradians[0] = 0;
  }
  for (const [id, d] of power.entries()) {
    d.input = d.emitted.map((rgb, j) => rgb.map((v, k) => v + d.lampSteradians[j] * pose.lampRGB[k]));
    if (id === topology.exterior) continue;
    const owners = pose.shapes.filter((s, i) => possible[i].includes(id));
    d.integratedEquilibrium = [0, 1, 2].map((k) => {
      const rho = owners[0]?.color[k];
      if (!(rho < 1) || owners.some((s) => s.color[k] !== rho)) return null;
      const incident = d.input.map((v) => v[k] / (1 - rho));
      return { incident, outgoing: d.emitted.map((e, i) => e[k] + rho * incident[i]) };
    });
  }
  return power;
}

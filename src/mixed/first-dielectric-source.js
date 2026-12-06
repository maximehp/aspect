import { interval as I, add, mul, div, sqrt } from '../elementary-interval.js';
import { exactBoxGeometry } from '../rounded-box.js';
const zeroRGB = () => [0, 0, 0];
const dot = (a, b) => a.reduce((s, q, j) => add(s, mul(q, b[j])), I(0));
const plus = (a, b, upper = false) => (a && b ? Math.max(0, add(I(a), I(b))[upper ? 1 : 0]) : a || b || 0);
// Compose independently tagged first-arrival radiances before the common
// dielectric and room return law is applied.
function dielectricDrive(room, index, external, service) {
  const wax = room.solids[index],
    response = wax && service.forOwner(room.rectangles.length + index);
  const ballIndex = room.roundedBoxes.findIndex(
    (b) => b.material?.kind === 'dielectric' && b.halfSize.every((x) => x === b.radius),
  );
  const ball = ballIndex >= 0 && exactBoxGeometry(room.roundedBoxes[ballIndex]),
    sphere = ball && service.forOwner(room.rectangles.length + room.solids.length + ballIndex);
  if (!response && !sphere) return;
  // A single enclosing pupil constrains total power on every face together.
  let waxBudget;
  if (response?.captureBudget) {
    const box = wax.vertices[0].map((_, j) => [
      Math.min(...wax.vertices.map((v) => v[j])),
      Math.max(...wax.vertices.map((v) => v[j])),
    ]);
    const centre = box.map(([l, h]) => I(l / 2 + h / 2));
    const radius = Math.max(
      ...wax.vertices.map(
        (v) =>
          sqrt(
            v.reduce((d, x, j) => {
              const h = add(I(x), [-centre[j][1], -centre[j][0]]);
              return add(d, mul(h, h));
            }, I(0)),
          )[1],
      ),
    );
    waxBudget = response.captureBudget(centre, I(radius));
  }
  const contribution = {
    powerCeiling: waxBudget?.upper,
    incidentOn(s) {
      const reader = s === wax ? response : s === room.roundedBoxes[ballIndex] ? sphere : undefined;
      return (
        reader && {
          range: [zeroRGB(), service.cap],
          components: [{ peak: service.cap }],
          at: (face, p, d) => reader.read(p, d),
        }
      );
    },
    collectInto(s, p, n, T) {
      if (!response || s !== wax) return;
      return response.prepareFace ? response.prepareFace(p, n, T) : response.collect(p, n, T);
    },
    incidentUpper: response?.upper,
    faceMeanUpper: response?.faceMean,
    outwardFrom: external.outwardFrom,
  };
  return {
    contribution,
    atWax: response?.read,
    atSphere(normal, wi) {
      if (!sphere) return;
      if (
        ![normal, wi].every(
          (v) => Array.isArray(v) && v.length === 3 && v.every(Number.isFinite) && v.some(Boolean),
        )
      )
        return;
      const d = wi.map(I),
        n = normal.map(I),
        length = sqrt(dot(n, n));
      if (length[0] <= 0 || dot(n, d)[0] <= 0) return;
      const P = ball.center.map((v, j) => add(I(v), mul(I(ball.radius), div(n[j], length))));
      return sphere.read(P, d);
    },
    sphere:
      sphere &&
      (sphere.prepareSphere
        ? sphere.prepareSphere(ball.center.map(I), I(ball.radius))
        : sphere.sphere(ball.center.map(I), I(ball.radius))),
    faceLimits: response?.limits,
    waxBudget,
    donors: service.donors,
    fullVolumes: service.fullVolumes,
    cap: service.cap,
  };
}

function combine(external, drives, powers) {
  const sum = (a, b, upper = false) => a.map((v, c) => plus(v, b[c], upper));
  const power =
    powers &&
    Object.fromEntries(
      ['entered', 'returned', 'redistributed', 'ceiling'].map((key) => [
        key,
        powers.map((p) => p[key]).reduce((a, b) => sum(a, b, key === 'ceiling')),
      ]),
    );
  if (power) power.rows = powers.flatMap((p) => p.rows);
  return {
    preparedPower: power,
    sphereEmitter: external.sphereEmitter,
    sphereReceiver: external.sphereReceiver,
    outwardFrom: external.outwardFrom,
    incidentOn(s) {
      const inputs = [external, ...drives].map((d) => d.incidentOn(s));
      if (!inputs.every(Boolean)) return;
      return {
        range: [zeroRGB(), inputs.map((d) => d.range[1]).reduce((a, b) => sum(a, b, true))],
        components: inputs.flatMap((d) => d.components),
        at(face, P, d) {
          return inputs
            .map((input) => input.at(face, P, d))
            .reduce((a, b) => [sum(a[0], b[0]), sum(a[1], b[1], true)]);
        },
      };
    },
  };
}

export function withFirstDielectricSource(room, index, body, base, external, service) {
  const drive = dielectricDrive(room, index, external, service);
  if (!drive) return;
  const { contribution, ...observations } = drive;
  const component = body.withWindow(contribution);
  if (!component) return;
  const source = combine(external, [contribution], [base.power, component.power]);
  return { ...observations, component, source, combined: body.withWindow(source) };
}

// The four disjoint first-arrival classes feed one material response.
// Assemble the incoming functions and their powers before constructing
// any internal redistribution, return to the room or outward field.
export function jointDielectricSource(room, index, body, external, services) {
  const contributions = [],
    drives = {};
  for (const [name, service] of Object.entries(services)) {
    if (!service) return;
    const drive = dielectricDrive(room, index, external, service);
    if (!drive) return;
    contributions.push(drive.contribution);
    if (drive.sphere) drives[name] = drive.sphere;
  }
  if (!body) return { source: combine(external, contributions), drives };
  const powers = [external, ...contributions].map((d) => body.fromWindow(d));
  if (!powers.every(Boolean)) return;
  const source = combine(external, contributions, powers);
  const wax = body.withWindow(source);
  if (wax) return { wax, source, drives };
}

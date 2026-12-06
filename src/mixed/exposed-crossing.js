// Integrate nonuniform finite-source exposure over a union of clear
// products. Keep the emitter restriction and both projected heights
// on the same positive measure through the last squared-distance moment.
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
import { finish, landingTransmission, readLanding } from './spatial-landing.js';
const axes = [0, 1, 2],
  zero = I(0),
  one = I(1);
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const width = ([l, h]) => sub(I(h), I(l));
function outside(box, cut, uv) {
  if (uv.some((j) => box[j][1] <= cut[j][0] || cut[j][1] <= box[j][0])) return [box];
  const result = [],
    core = box.slice();
  for (const j of uv) {
    const [l, h] = core[j],
      a = Math.max(l, cut[j][0]),
      b = Math.min(h, cut[j][1]);
    if (l < a) {
      const left = core.slice();
      left[j] = [l, a];
      result.push(left);
    }
    if (b < h) {
      const right = core.slice();
      right[j] = [b, h];
      result.push(right);
    }
    core[j] = [a, b];
  }
  return result;
}
// The swept proof excludes its own bright interiors. A different
// comparison may already have credited other strips of the same supply.
export function exposedDonors(sides) {
  const feet = new Map();
  for (const target of sides)
    for (const [i, { t }] of target.lamps.entries())
      for (const link of t.sheetDonors ?? []) {
        const foot = link.op.operands?.foot;
        if (foot?.swept) feet.set([link.id, link.side, i].join(','), foot);
      }
  const retained = new Map();
  return (side, i, p) => {
    const key = [side.id, side.side, i].join(',');
    const foot = feet.get(key);
    if (!foot) return [];
    if (!retained.has(key)) {
      const lit = side.lamps[i].t.lit;
      const rows = foot.swept().flatMap((source) => {
        let boxes = [source.box];
        for (const cut of lit) boxes = boxes.flatMap((b) => outside(b, cut.box, p.uv));
        return boxes.map((box) => ({ ...source, box }));
      });
      retained.set(key, rows);
    }
    return retained.get(key);
  };
}
function uniform(range) {
  const w = width(range),
    m = [w];
  let power = w;
  for (let j = 2; j <= 5; j++) {
    power = mul(power, w);
    m.push(div(power, I(j)));
  }
  return m;
}
// Raw powers relative to the left endpoint, weighted by the opposite
// projected height when it varies on this axis.
function moments(face, other, box, exposure) {
  const rows = [];
  for (const j of axes) {
    const [l, h] = box[j];
    let m =
      j === face.a
        ? [one, zero, zero, zero, zero]
        : j === exposure?.x
          ? exposure.restrict(box[j])
          : uniform(box[j]);
    if (!m) return;
    const plane = other;
    if (j === plane.a) {
      if (plane.sign > 0 ? l < plane.plane : h > plane.plane) return;
      const offset = mul(I(plane.sign), sub(I(l), I(plane.plane)));
      m = m.slice(0, -1).map((v, k) => add(mul(offset, v), mul(I(plane.sign), m[k + 1])));
    }
    rows.push(m);
  }
  return rows;
}

// Translate moments about the interval's lower end to world coordinates.
// Repeated application of (x+l) avoids an explicit binomial table.
function world(m, l, n) {
  const out = [m[0]];
  for (let i = 1; i <= n; i++) {
    m = m.slice(1).map((v, j) => add(v, mul(I(l), m[j])));
    out.push(m[0]);
  }
  return out;
}
function axisPair([a, b, c], y, k) {
  const [x, v, w] = y.slice(k);
  const mass = mul(a, x),
    first = mul(a, v),
    radius = mul(a, w);
  const distance = sub(add(mul(c, x), radius), mul(I(2), mul(b, v)));
  return { mass, first, radius, distance };
}
function row() {
  return Array(6).fill(zero);
}
function accumulate(out, m, w) {
  for (let j = 0; j < m.length; j++) out[j] = add(out[j], mul(w, m[j]));
}
function tensor() {
  return [row(), row(), row(), row()];
}
// Integrals of 1, |X-Y|², |Y|², Y under both projected heights.
// Carry the same six integrals times each Y coordinate. The next
// receiver's affine projected height can be bound without endpoints.
export function jointMoments(p, q, source, terms, work) {
  const result = tensor();
  for (const { Q, P, weight } of terms) {
    work.jointTerms = (work.jointTerms ?? 0) + 1;
    const a = moments(p, q, Q, source),
      b = moments(q, p, P);
    if (!a || !b) return;
    const pairs = axes.map((j) => {
      const x = world(a[j], Q[j][0], 2),
        y = world(b[j], P[j][0], 3);
      return [axisPair(x, y, 0), axisPair(x, y, 1)];
    });
    for (let k = 0; k <= 3; k++) {
      if (k === q.a + 1) continue;
      const r = pairs.map((v, j) => v[Number(k === j + 1)]);
      const v = row();
      v[0] = mul(mul(r[0].mass, r[1].mass), r[2].mass);
      for (const j of axes) {
        const w = mul(r[(j + 1) % 3].mass, r[(j + 2) % 3].mass);
        v[1] = add(v[1], mul(w, r[j].distance));
        v[2] = add(v[2], mul(w, r[j].radius));
        v[3 + j] = mul(w, r[j].first);
      }
      accumulate(result[k], v, I(weight));
    }
  }
  if (!(result[0][0][0] > 0)) return;
  result[q.a + 1] = result[0].map((v) => mul(v, I(q.plane)));
  return result;
}
export function retainJoint(inputs, m, unit) {
  if (!m) return;
  for (const c of axes)
    if (unit[c] > 0) {
      const target = (inputs[c] ??= tensor());
      m.forEach((r, j) => accumulate(target[j], r, I(unit[c])));
    }
}
export function exposedCrossing(m, sigma) {
  if (!m) return;
  const [total, squared] = m[0];
  const mean = div(squared, total);
  if (!(mean[1] > 0 && Number.isFinite(mean[1]))) return;
  const qMax = I(mean[1]),
    distance = sqrt(qMax),
    mass = div(total, mul(pi, mul(qMax, qMax)));
  return sigma.map((s) => {
    const lower = mul(mass, beerEnclosure(mul(s, distance)[1]))[0];
    return I(Number.isFinite(lower) ? Math.max(0, lower) : 0);
  });
}
// Include the new projected height BEFORE marginalizing either physical
// position. Both squared flight lengths enter a jointly log-convex kernel.
// Only the second length still depends on the new observation position.
export function jointLanding(group, target, sigma, work) {
  const { from, to, stops } = group;
  const sums = axes.map(row);
  const { a, sign, plane } = to.p;
  if (sign > 0 ? group.cut[a][0] < plane : group.cut[a][1] > plane) return [];
  for (const { input, weight } of group.inputs) {
    for (const c of axes) {
      const m = input[c];
      if (!m || !weight[c]) continue;
      const v = m[a + 1].map((x, j) => sub(x, mul(I(plane), m[0][j])));
      accumulate(sums[c], v, I(sign * weight[c]));
      work.jointBindings++;
    }
  }
  const height = { axis: from.p.a, sign: from.p.sign, plane: I(from.p.plane) };
  const rows = [];
  // The hull covers rounding of the centre only. Admission still requires
  // one complete physical opening at both observation and relaunch.
  const windows = [...stops];
  const hull = axes.map((j) =>
    windows.reduce(([l, h], b) => [Math.min(l, b[j][0]), Math.max(h, b[j][1])], [Infinity, -Infinity]),
  );
  for (const c of axes) {
    const [mass, firstDistance, radius, ...first] = sums[c];
    if (!(mass[0] > 0 && target.color[c] > 0 && group.color[c] > 0)) continue;
    const mean = first.map((v) => div(v, mass));
    const variance = sub(div(radius, mass), mean.map((v) => mul(v, v)).reduce(add));
    const q = I(div(firstDistance, mass)[1]);
    if (!(q[0] > 0 && Number.isFinite(q[0]))) continue;
    const T = beerEnclosure(mul(sigma[c], sqrt(q))[1]);
    const power = mul(mass, mul(I(group.color[c]), I(target.color[c])));
    const gain = div(mul(power, T), mul(mul(pi, pi), mul(q, q)));
    const law = finish(hull, height, mean, variance, gain, zero);
    if (law) rows.push({ law, c, sigma: sigma[c] });
  }
  return rows;
}
// The caller has already certified admission of the cell to this group.
export function readJoint({ law, sigma }, cell) {
  const value = readLanding(law, cell);
  return value ? Math.max(0, mul(I(value), landingTransmission(law, cell, sigma))[0]) : 0;
}
export function launchJoint(rows, box) {
  return rows.map(({ law, c, sigma }) => {
    const value = mul(I(law.gain), landingTransmission(law, box, sigma))[0];
    return { ...law, box, gain: 1, power: axes.map((j) => (j === c ? Math.max(0, value) : 0)) };
  });
}

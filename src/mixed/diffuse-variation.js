// Spatial total variation on oriented lines (two transverse coordinates,
// integrated in solid angle). Between opaque surfaces it is transported
// unchanged until first contact. A convex silhouette may add a jump of
// at most peak radiance. A Lambertian surface gradient g costs
// integral_hemisphere sqrt(1-(w.e)^2) dOmega |g| = pi² |g|/2,
// where e is tangent and perpendicular to g. The projected area factor
// cancels the grazing singularity. Incoming differentiation costs at
// most rho/pi times the incoming line variation, plus normal rotation.
import { interval as I, add, mul, div, sqrt, pi } from '../elementary-interval.js';
import { sheetChart } from '../sheet-geometry.js';
import { exactBoxGeometry } from '../rounded-box.js';
import { subQ } from '../authored-scalar.js';
const axes = [0, 1, 2],
  sum = (xs) => xs.reduce(add, I(0));
const norm = (v) => sqrt(sum(v.map((x) => mul(x, x))));
const product = (x, y) => (x && y ? mul(I(x), I(y))[1] : 0);
const plus = (x, y) => (x && y ? add(I(x), I(y))[1] : x || y);
const quotient = (x, y) => (x ? div(I(x), I(y))[1] : 0);
const pi2 = mul(pi, pi);
const separated = (a, b) => axes.some((j) => a[j][1] < b[j][0] || b[j][1] < a[j][0]);

export function squaredFrameNorm(columns) {
  // Gershgorin on the Gram matrix, including authored frame skew.
  return Math.max(
    ...columns.map(
      (u) =>
        sum(
          columns.map((v) => {
            const q = sum(u.map((x, j) => mul(x, v[j])));
            return I(Math.max(-q[0], q[1]));
          }),
        )[1],
    ),
  );
}

// At a single launch point the solid angle of any other convex owner
// is at most its largest projected box area divided by squared clearance.
// Only another reflecting owner can feed the gradient back into the group.
function returnFactor(row, active, boxes) {
  const a = boxes[row.id];
  let omega = 0;
  for (const target of active) {
    if (target === row) continue;
    const b = boxes[target.id];
    const gap = axes.map((j) =>
      I(Math.max(0, add(I(a[j][0]), I(-b[j][1]))[0], add(I(b[j][0]), I(-a[j][1]))[0])),
    );
    const d2 = sum(gap.map((x) => mul(x, x)))[0];
    if (!(d2 > 0)) return pi2[1] / 2;
    const span = b.map(([l, h]) => add(I(h), I(-l)));
    const area = norm(span.map((x, j) => mul(x, span[(j + 1) % 3])));
    omega = plus(omega, quotient(area[1], d2));
  }
  return Math.min(pi2[1] / 2, omega);
}

function surface(room, boxes, id) {
  const sheet = room.rectangles[id];
  const b = room.roundedBoxes?.[id - room.rectangles.length - (room.solids?.length ?? 0)];
  if (!sheet && !b) return;
  const m = (sheet ?? b).material ?? { kind: 'diffuse', color: (sheet ?? b).color };
  if (m.kind !== 'diffuse') return;
  if (sheet) {
    const chart = sheetChart(sheet);
    const perimeter = mul(I(4), add(norm(chart.axisU.map(I)), norm(chart.axisV.map(I))));
    return { rho: m.color, edge: mul(pi2, perimeter)[1], bend: 0 };
  }
  const columns = boxes[id].coreDirections;
  if (!columns) return;
  const shape = exactBoxGeometry(b),
    r = I(shape.radius);
  // The integral of projected perimeter over S² equals pi times
  // integrated summed curvature. Projection widths add for a Minkowski
  // sum. Bound the transformed ball by its enclosing radius.
  const scale = squaredFrameNorm(columns);
  const length = sum(columns.map((u, j) => mul(norm(u), I(subQ(shape.halfSize[j], shape.radius)))));
  const bend = mul(mul(I(4), pi), add(length, mul(I(2), mul(r, sqrt(I(scale))))));
  return { rho: m.color, edge: mul(pi, bend)[1], bend: bend[1] };
}

// A separating coordinate plane can leave an arbitrary returning
// radiance field on its far side. Its incoming spatial variation then
// remains an explicit operand. Never set it to zero for an open cut.
function group(room, boxes, gas, id, swept) {
  const all = boxes.map((b, i) => (i === id ? swept : b)).concat(gas);
  function admit(indices) {
    const rows = [];
    for (const i of indices) {
      const row = surface(room, boxes, i);
      if (!row || rows.some((r) => !separated(all[r.id], all[i]))) return;
      rows.push({ ...row, id: i });
    }
    return rows;
  }
  const whole = admit(all.map((_, i) => i));
  if (whole) return { rows: whole };
  let best;
  for (const axis of axes)
    for (const sign of [-1, 1]) {
      const ranges = all.map((box, i) => ({
        i,
        lo: sign * box[axis][sign > 0 ? 0 : 1],
        hi: sign * box[axis][sign > 0 ? 1 : 0],
      }));
      const ordered = ranges.slice().sort((a, b) => a.lo - b.lo);
      let high = ranges[id].hi;
      const indices = [];
      for (const r of ordered) {
        if (r.lo > high) break;
        high = Math.max(high, r.hi);
        indices.push(r.i);
      }
      const rows = admit(indices);
      const next = ordered[indices.length]?.lo;
      const edge = high / 2 + next / 2;
      if (rows && high < edge && edge < next && (!best || rows.length > best.rows.length))
        best = { rows, cut: { axis, sign, edge: sign * edge } };
    }
  return best;
}

export function diffuseVariation(room, boxes, gas, id, swept, velocity, rate, peak) {
  const domain = group(room, boxes, gas, id, swept);
  if (!domain) return;
  const { rows, cut } = domain,
    moved = rows.find((r) => r.id === id);
  const speed = norm(velocity)[1];
  const channels = axes.map((c) => {
    const active = rows.filter((r) => r.rho[c] > 0);
    const unrestricted = product(Math.max(...rows.map((r) => r.rho[c])), pi[1] / 2);
    const gain = Math.min(
      unrestricted,
      Math.max(0, ...active.map((r) => quotient(product(r.rho[c], returnFactor(r, active, boxes)), pi[0]))),
    );
    if (!(gain < 1)) return;
    const loss = add(I(1), I(-gain))[0];
    const jumps = rows.reduce((s, r) => plus(s, r.edge), 0);
    const normal = rows.reduce((s, r) => plus(s, product(r.rho[c], r.bend)), 0);
    const budget = product(peak[c], plus(jumps, product(pi2[1] / 4, normal)));
    // Compare the translated local response with the same incident
    // field on the enclosing vacuum boundary. At fixed output line the
    // contact moves along w by n.v/(n.w). The tangential derivative
    // integrates with factor pi |n.v|. Normal transport adds the local
    // curvature price a second time through tangential material motion.
    const rho = moved.rho[c];
    // Only the recurrent derivative is restricted. The intermediate
    // moving body can receive unrestricted output from the old solution.
    // T_hit <= B + gain T_hit, T_all <= B + unrestricted T_hit.
    const factor = gain === unrestricted ? quotient(1, loss) : plus(1, quotient(unrestricted, loss));
    const multiplier = product(product(speed, rho), factor);
    const rotation = product(product(speed, rho), product(pi[1], product(peak[c], moved.bend)));
    const switches = product(product(rate, peak[c]), plus(1, rho));
    const fixed = plus(switches, plus(rotation, product(multiplier, budget)));
    return { gain, unrestricted, fixed, incoming: cut ? multiplier : 0 };
  });
  return { owners: rows.length, conditional: Boolean(cut), cut, channels };
}

// Outward integer certificate for the emitted coefficients, even if the
// numerical overlap calculations used to obtain them were inaccurate.
// The candidate is defined with the physical supplied term B.
import { lampPowerUpper, sqrtUpper } from './lamp-power.js';
import { sheetChart } from '../../src/sheet-geometry.js';
import { exact, addQ, subQ, mulQ } from '../../src/authored-scalar.js';
const abs = (a) => ({ n: a.n < 0n ? -a.n : a.n, d: a.d });
const div = (a, b) => mulQ(a, { n: b.d, d: b.n });
const one = exact(1),
  zero = exact(0),
  piUpper = exact('355/113');
const sum = (a) => a.reduce(addQ, zero);
const dotQ = (a, b) => sum(a.map((x, k) => mulQ(exact(x), exact(b[k]))));
const mag = (v) => sum(v.map((x) => abs(exact(x))));
const ceil = (a) => (a.n + a.d - 1n) / a.d;
const unit = exact(1000000000);
const outward = (a) => ({ n: ceil(mulQ(unit, a)), d: unit.n });
const min = (a, b) => (subQ(a, b).n < 0n ? a : b);
const max = (a, b) => (subQ(a, b).n > 0n ? a : b);
function faceSupport(shape, chart, dual, g) {
  const s = sheetChart(shape);
  const translation = shape.center.map((x, k) => subQ(s.center[k], exact(x)));
  let poly = [
    [-1, -1],
    [1, -1],
    [1, 1],
    [-1, 1],
  ].map((p) => p.map(exact));
  for (const line of g.edges) {
    const a = chart.map((col) => addQ(mulQ(exact(line[0]), col[0]), mulQ(exact(line[1]), col[1])));
    const offset = addQ(exact(line[2]), sum(dual.map((v, k) => mulQ(exact(line[k]), dotQ(v, translation)))));
    const d = poly.map(([u, v]) => addQ(offset, addQ(mulQ(a[0], u), mulQ(a[1], v))));
    if (d.every((x) => x.n >= 0n)) continue;
    const keep = [];
    for (let i = 0; i < poly.length; i++) {
      const j = (i + 1) % poly.length,
        p = poly[i],
        q = poly[j],
        v = d[i],
        w = d[j];
      if (v.n >= 0n) keep.push(p);
      if (v.n * w.n < 0n) {
        const t = div(v, subQ(v, w));
        keep.push(p.map((x, k) => addQ(x, mulQ(t, subQ(q[k], x)))));
      }
    }
    poly = keep;
  }
  if (poly.length < 3) return null;
  const world = poly.map(([u, v]) =>
    s.center.map((x, k) => sum([exact(x), mulQ(u, exact(s.axisU[k])), mulQ(v, exact(s.axisV[k]))])),
  );
  const bbox = [0, 1, 2].map((k) => [
    world.reduce((a, p) => min(a, p[k]), world[0][k]),
    world.reduce((a, p) => max(a, p[k]), world[0][k]),
  ]);
  const height = world.reduce(
    (z, p) => max(z, subQ(sum(p.map((v, k) => mulQ(v, exact(g.n[k])))), exact(g.offset))),
    zero,
  );
  const jac = sum(
    [0, 1, 2].map((k) => {
      const i = (k + 1) % 3,
        j = (k + 2) % 3;
      return abs(
        subQ(mulQ(exact(s.axisU[i]), exact(s.axisV[j])), mulQ(exact(s.axisU[j]), exact(s.axisV[i]))),
      );
    }),
  );
  const area = div(
    mulQ(
      jac,
      abs(
        sum(
          poly.map(([x, y], i) => {
            const [u, v] = poly[(i + 1) % poly.length];
            return subQ(mulQ(x, v), mulQ(y, u));
          }),
        ),
      ),
    ),
    exact(2),
  );
  const dims = bbox.filter(([lo, hi]) => subQ(hi, lo).n).map(([lo, hi]) => subQ(hi, lo));
  return { area, height, bbox, stripWidth: dims.length === 2 ? min(...dims) : null };
}
// L1 masses of the actual stored correction coefficients, by oriented surface.
// Keep these separate from supplied illumination to test weighted physical laws.
export function coefficientMasses(pose, compiled, cavity) {
  const rows = () => Array.from({ length: 2 * pose.shapes.length }, () => [zero, zero, zero]);
  const emission = rows(),
    correction = rows();
  for (const [i, s] of pose.shapes.entries()) {
    if (s.axes) continue;
    const geometry = sheetChart(s);
    const area = mulQ(exact(4), mulQ(mag(geometry.axisU), mag(geometry.axisV)));
    for (const term of s.emission ?? []) {
      let power = area;
      for (let j = 0; j < 3; j++)
        for (let n = 0; n < term.powers[j]; n++)
          power = mulQ(
            power,
            sum([
              abs(subQ(geometry.center[j], exact(s.center[j]))),
              abs(geometry.axisU[j]),
              abs(geometry.axisV[j]),
            ]),
          );
      for (const node of [2 * i, 2 * i + 1])
        for (let k = 0; k < 3; k++)
          emission[node][k] = addQ(emission[node][k], mulQ(power, abs(exact(term.rgb[k]))));
    }
    const chart = [geometry.axisU, geometry.axisV].map((axis) =>
      compiled[i].axesUV.map((dual) => dotQ(axis, dual)),
    );
    const supportCache = new Map();
    for (const [sideId, side] of compiled[i].sides.entries())
      for (const g of side.groups) {
        const key = JSON.stringify([g.edges, g.n, g.offset]);
        if (!supportCache.has(key)) supportCache.set(key, faceSupport(s, chart, compiled[i].axesUV, g));
        const support = supportCache.get(key);
        if (!support) continue;
        const { area, height, bbox, stripWidth } = support;
        const H = correction[2 * i + sideId];
        for (const t of g.terms) {
          const s2 = exact(t[3]),
            h = exact(t[7]);
          // Integrate over either the full supporting plane or the bounded face.
          const d2 = sum(
            bbox.map(([lo, hi], k) => {
              const x = exact(t[k]),
                d = max(zero, max(subQ(lo, x), subQ(x, hi)));
              return mulQ(d, d);
            }),
          );
          const closest = addQ(s2, d2);
          let measure = min(div(piUpper, closest), div(area, mulQ(closest, closest)));
          if (h.n) {
            const h4 = mulQ(mulQ(h, h), mulQ(h, h));
            // ∫ (2h/(sqrt(4s+r²)+r))⁴ dA = 2π h⁴/(3s).
            measure = min(
              div(mulQ(exact(2), mulQ(piUpper, h4)), mulQ(exact(3), s2)),
              div(
                mulQ(exact(16), mulQ(area, h4)),
                mulQ(addQ(mulQ(exact(4), s2), d2), addQ(mulQ(exact(4), s2), d2)),
              ),
            );
          }
          if (stripWidth) {
            // Drop the two perpendicular distances and integrate over the
            // whole remaining line. t=2 sqrt(s) sinh(u) integrates the
            // fourth-power ratio exactly, including its cusp at t=0.
            const factor = h.n
              ? div(mulQ(exact(16), mulQ(mulQ(h, h), mulQ(h, h))), exact(15))
              : div(piUpper, exact(2));
            const line = div(mulQ(factor, sqrtUpper(div(one, s2))), s2);
            measure = min(measure, mulQ(line, stripWidth));
          }
          for (let k = 0; k < 3; k++)
            H[k] = addQ(H[k], outward(mulQ(height, mulQ(measure, abs(exact(t[4 + k]))))));
        }
      }
  }
  if (cavity) {
    const P = correction[cavity.paperNode],
      W = correction[cavity.wallNode];
    const paper = pose.shapes[cavity.paperNode >> 1],
      area = mulQ(exact(4), mulQ(mag(paper.axisU), mag(paper.axisV)));
    const envelope = (f) => sum(f.x.map((row, i) => mulQ(mag(row), mag(f.y[i]))));
    for (let k = 0; k < 3; k++) {
      for (const [i, f] of cavity.responses.entries()) {
        const bound = addQ(
          mulQ(abs(exact(f.scale[k])), envelope(f.source[k])),
          addQ(envelope(f.returned[k]), abs(exact(f.allowance[k]))),
        );
        P[k] = addQ(P[k], outward(mulQ(area, mulQ(i ? abs(exact(cavity.drive[i - 1][k])) : one, bound))));
      }
      // Each positive tangent is bounded by the physical kernel of its
      // corner. That kernel transfers at most unit mass onto the wall.
      W[k] = addQ(W[k], sum(cavity.wallPower[k].map((v) => abs(exact(v)))));
      const wall = pose.shapes[cavity.wallNode >> 1];
      const wallArea = mulQ(exact(4), mulQ(mag(wall.axisU), mag(wall.axisV)));
      W[k] = addQ(W[k], outward(mulQ(wallArea, envelope(cavity.wallReturn[k].polynomial))));
    }
  }
  return { emission, correction };
}
export function coefficientBound(field, compiled, cavity) {
  if (
    field.domains.some((d) => d.constant?.some((x) => x !== 0)) ||
    field.pose.shapes.some((s) => s.axes && s.emission?.length)
  )
    return null;
  const { emission, correction } = coefficientMasses(field.pose, compiled, cavity);
  const q = field.pose.lampRGB.map((_, k) => exact(Math.max(...field.pose.shapes.map((s) => s.color[k]))));
  const lamp = lampPowerUpper(field.pose);
  const B = lamp.map((x, k) => addQ(x, sum(emission.map((row) => row[k]))));
  const H = q.map((_, k) => sum(correction.map((row) => row[k])));
  return q.map((r, k) => {
    const bound = addQ(mulQ(r, B[k]), mulQ(addQ(one, r), H[k]));
    return {
      lampPowerCeiling: ceil(lamp[k]).toString(),
      residualCeiling: ceil(bound).toString(),
      // L-B = T L. This also bounds error without amplifying the norm
      // of every stored comparison coefficient by the resolvent factor.
      supplyAndCorrectionErrorCeiling:
        r.n < r.d ? ceil(addQ(div(mulQ(r, B[k]), subQ(one, r)), H[k])).toString() : null,
      errorCeiling: r.n < r.d ? ceil(div(bound, subQ(one, r))).toString() : null,
    };
  });
}

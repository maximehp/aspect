// Whole-surface residual of the published rational law, including Duffy
// Jacobians, finite-rule moment defects and the actual nodal algebra error.
import * as iv from './elementary-interval.js';
import { boxDistance } from './panel-moments.js';
import { panelRange } from './panel-observation.js';
const sum = (x, y) => iv.add([0, x], [0, y])[1],
  product = (x, y) => iv.mul([0, x], [0, y])[1];
const sq = (x) => iv.mul(x, x);
const unit = [1, 1, 1];
function neg(v) {
  return [-v[1], -v[0]];
}
function ellipse(length, r) {
  const q = iv.div([1, 1], [r, r]);
  const a = iv.mul(iv.add([r, r], q), [0.5, 0.5]),
    b = iv.mul(iv.add([r, r], neg(q)), [0.5, 0.5]);
  return {
    move: product(length, iv.add(a, [-1, -1])[1]),
    imag: product(length, b[1]),
    duffy: iv.mul(iv.add([1, 1], iv.add(a, b)), [0.5, 0.5])[1],
  };
}
function squaredGap(R, move, imag) {
  const d = iv.add([R, R], [-move, -move]);
  if (d[0] <= imag) return 0;
  return iv.add(sq(d), neg(sq([imag, imag])))[0];
}
function tail(r, n) {
  let x = iv.div([1, 1], [r, r]),
    z = [1, 1];
  for (let k = 0; k < 2 * n; k++) z = iv.mul(z, x);
  // |I-Q| of the omitted tail uses 1+sum(weights) <= 2+defect.
  return iv.div(iv.mul([4.00000004, 4.00000004], z), iv.add([1, 1], neg(x)))[1];
}
export function panelCertificate(geometry, pose, programs) {
  const { pieces } = geometry;
  const lamp = pose.lightPosition,
    targets = [...pieces, ...geometry.seams],
    residual = targets.map(() => [0, 0, 0]);
  targets.forEach((p, i) => {
    p.index = i;
  });
  for (const [i, p] of pieces.entries()) {
    p.lampDistance = boxDistance(p, { lo: lamp, hi: lamp });
    p.H = Math.max(...iv.add([lamp[p.axis], lamp[p.axis]], neg(p.planeValue)).map(Math.abs));
    p.mass = p.nodes.reduce((s, n) => sum(s, n.wr[1]), 0);
    p.amplitude = unit.map((_, k) => Math.max(...p.nodes.map((n) => n.coeff[k])));
    p.defect = [0, 0, 0];
    for (const n of p.nodes) {
      const value = panelRange(programs[p.owner], n.bounds, unit);
      if (!value) return null;
      let drive = [0, 0];
      if (p.lit) {
        let r2 = [0, 0];
        for (let k = 0; k < 3; k++) r2 = iv.add(r2, sq(iv.add([lamp[k], lamp[k]], neg(n.bounds[k]))));
        const h = iv.add([lamp[p.axis], lamp[p.axis]], neg(p.planeValue));
        drive = iv.div(p.sign > 0 ? h : neg(h), iv.mul(r2, iv.sqrt(r2)));
      }
      for (let k = 0; k < 3; k++) {
        const c = pose.shapes[p.owner].color[k];
        const d = iv.add(iv.add(value[k], iv.mul(drive, [c, c])), [-n.coeff[k], -n.coeff[k]]);
        p.defect[k] = Math.max(p.defect[k], -d[0], d[1]);
      }
    }
  }
  for (const src of pieces) {
    for (const e of src.links) e.opposite = e.b.links.find((f) => f.b === src).height;
    const outputs = [...src.links, ...(src.seamLinks ?? [])];
    for (const [axis, rule] of src.rule.entries()) {
      if (!outputs.length) continue;
      const best = outputs.map(() => [Infinity, Infinity, Infinity]);
      for (let j = 1; j < 233; j++) {
        const r = 1 + j / 8,
          { move, imag, duffy } = ellipse(src.length[axis], r);
        const gaps = outputs.map((e) => squaredGap(e.gap, move, imag));
        const lampGap = src.lit ? squaredGap(src.lampDistance, move, imag) : 1;
        if (!(lampGap > 0) || gaps.slice(0, src.links.length).some((d) => !(d > 0))) break;
        const caps = gaps.map((d, i) => {
          if (!(d > 0)) return Infinity;
          const e = outputs[i],
            num = product(e.height, sum(e.opposite, sum(move, imag)));
          return iv.div([0, num], iv.mul(iv.pi, sq([d, d])))[1];
        });
        const sup = unit.map((_, k) => {
          let v = src.lit
            ? iv.div([0, src.H], iv.mul([lampGap, lampGap], iv.sqrt([lampGap, lampGap])))[1]
            : 0;
          for (const [i, e] of src.links.entries())
            v = sum(v, product(caps[i], product(e.b.mass, e.b.amplitude[k])));
          return product(v, pose.shapes[src.owner].color[k]);
        });
        const jac = product(src.jac, src.triangle && axis === 0 ? duffy : 1);
        const loss = product(jac, product(1.00000002, sum(tail(r, rule.n), product(2, rule.defect))));
        for (const [i, cap] of caps.entries())
          for (let k = 0; k < 3; k++) best[i][k] = Math.min(best[i][k], product(product(loss, cap), sup[k]));
      }
      if (best.flat().some((v) => !Number.isFinite(v))) return null;
      for (const [i, e] of outputs.entries())
        for (let k = 0; k < 3; k++) {
          const v = residual[e.b.index];
          v[k] = sum(v[k], product(pose.shapes[e.b.owner].color[k], best[i][k]));
        }
    }
    for (const e of outputs) {
      const r = [e.gap, e.gap],
        cap = iv.div([0, product(e.height, e.opposite)], iv.mul(iv.pi, sq(sq(r))))[1];
      for (let k = 0; k < 3; k++) {
        const v = residual[e.b.index];
        v[k] = sum(
          v[k],
          product(pose.shapes[e.b.owner].color[k], product(cap, product(src.mass, src.defect[k]))),
        );
      }
    }
  }
  const max = (a, k, f) => Math.max(...a.map((p) => f(p, k)));
  const settled = unit.map((_, k) => {
    const [b, w] = geometry.groups.map((g) => max(g, k, (p) => residual[p.index][k]));
    const [u, v] = geometry.groups.map((g) => max(g, k, (p) => pose.shapes[p.owner].color[k]));
    const gap = iv.add([1, 1], neg(iv.mul([u, u], [v, v])));
    const left = iv.div([0, sum(b, product(u, w))], gap)[1];
    return [left, sum(w, product(v, left))];
  });
  return {
    residualRGB: pose.shapes.map((_, i) =>
      unit.map((_, k) => Math.max(...targets.filter((p) => p.owner === i).map((p) => residual[p.index][k]))),
    ),
    settledErrorRGB: pose.shapes.map((_, i) =>
      settled.map((e, k) =>
        Math.max(
          e[pieces.find((p) => p.owner === i).body ? 0 : 1],
          ...geometry.seams
            .filter((p) => p.owner === i)
            .map((p) => sum(residual[p.index][k], product(pose.shapes[i].color[k], e[1]))),
        ),
      ),
    ),
  };
}

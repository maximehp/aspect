// A projected interval can evaluate the Taylor enclosure of the same radial
// law. Coefficients are derivatives of the rational kernel at the chart
// center. They contain no display samples or additional equilibrium solves.
import * as iv from './elementary-interval.js';
const scale = (v, c) => iv.mul(v, [c, c]),
  square = (v) => iv.mul(v, v);
const delta = (a, b) => iv.add(a, [-b[1], -b[0]]);
const maximum = (v) => Math.max(-v[0], v[1]);
function radialLower(a, b) {
  let d = [0, 0];
  for (let k = 0; k < 3; k++) {
    const h = delta(a[k], b[k]),
      gap = Math.max(0, h[0], -h[1]);
    d = iv.add(d, square([gap, gap]));
  }
  return d[0];
}
function coefficients(group, center, axes) {
  const sums = Array.from({ length: 3 }, () => Array.from({ length: 10 }, () => [0, 0]));
  for (const node of group.terms) {
    const displacement = center.map((c, i) => delta(c, node.box[i]));
    let r2 = [0, 0];
    for (const d of displacement) r2 = iv.add(r2, square(d));
    if (!(r2[0] > 0)) return null;
    const f = iv.div([1, 1], r2),
      f2 = square(f);
    const [x, y] = axes.map((k) => iv.mul(displacement[k], f));
    const xx = square(x),
      yy = square(y),
      xy = iv.mul(x, y);
    // Monomials 1,x,y,xx,xy,yy,xxx,xxy,xyy,yyy relative to center.
    const a = [
      [1, 1],
      scale(x, -4),
      scale(y, -4),
      iv.add(scale(xx, 12), scale(f, -2)),
      scale(xy, 24),
      iv.add(scale(yy, 12), scale(f, -2)),
      iv.mul(x, iv.add(scale(f, 12), scale(xx, -32))),
      iv.mul(y, iv.add(scale(f, 12), scale(xx, -96))),
      iv.mul(x, iv.add(scale(f, 12), scale(yy, -96))),
      iv.mul(y, iv.add(scale(f, 12), scale(yy, -32))),
    ];
    for (let c = 0; c < 3; c++) {
      const m = iv.mul(node.wr[c], f2),
        row = sums[c];
      for (let j = 0; j < 10; j++) row[j] = iv.add(row[j], iv.mul(m, a[j]));
    }
  }
  return sums;
}
export function compileRadialTaylor(group, box, normalAxis, allowance) {
  if (group.gates || group.terms.length < 12) return null;
  const axes = [(normalAxis + 1) % 3, (normalAxis + 2) % 3];
  // Use an exactly fixed receiving coordinate (its authored plane interval).
  // The center has that same coordinate throughout the Taylor derivation.
  let cells = 0;
  function build(domain) {
    // A spatial index larger than the retained term list offers little reuse.
    if (++cells > 2 * group.terms.length) return null;
    const center = domain.map((v, k) => (k === normalAxis ? v : Array(2).fill((v[0] + v[1]) / 2)));
    const half = axes.map((k) => maximum(delta(domain[k], center[k])));
    const r2 = iv.add(square([0, half[0]]), square([0, half[1]]));
    const h4 = square(r2);
    let sum = 0;
    for (const n of group.terms) {
      const d = radialLower(domain, n.box);
      if (!(d > 0)) return null;
      const d4 = square(square([d, d]));
      sum = iv.add([0, sum], iv.div([0, Math.max(...n.wr.map((w) => w[1]))], d4))[1];
    }
    // Along any real unit line |coefficient_4| <= 35/r^8, since
    // (1-2zt+t²)^-2=(1-e^ia t)^-2(1-e^-ia t)^-2 with z=cos(a).
    const err = iv.mul(scale(h4, 35), [0, sum])[1];
    if (err <= allowance) {
      const coeff = coefficients(group, center, axes);
      return coeff && { center: axes.map((k) => center[k][0]), coeff, err };
    }
    const k = axes[Number(half[1] > half[0])],
      cut = center[k][0];
    if (!(domain[k][0] < cut && cut < domain[k][1])) return null;
    const left = domain.slice(),
      right = domain.slice();
    left[k] = [domain[k][0], cut];
    right[k] = [cut, domain[k][1]];
    const a = build(left);
    if (!a) return null;
    const b = build(right);
    return b && { k, cut, a, b };
  }
  // Degenerate numeric bounds or an unsupported separation leave the
  // original finite rational expression available.
  if (!(allowance > 0 && Number.isFinite(allowance))) return null;
  const node = build(box);
  return node && { axes, node, box };
}
export function taylorRange(tree, position) {
  if (tree.axes.some((k) => position[k][0] < tree.box[k][0] || position[k][1] > tree.box[k][1])) return null;
  function evaluate(n, v) {
    if (n.coeff) {
      const [x, y] = tree.axes.map((k, i) => delta(v[k], [n.center[i], n.center[i]]));
      return n.coeff.map((a) => {
        const x2 = iv.add(a[3], iv.add(iv.mul(x, a[6]), iv.mul(y, a[7])));
        const xy = iv.add(a[4], iv.mul(y, a[8]));
        const y2 = iv.add(a[5], iv.mul(y, a[9]));
        const xf = iv.add(a[1], iv.add(iv.mul(x, x2), iv.mul(y, xy)));
        const yf = iv.add(a[2], iv.mul(y, y2));
        const val = iv.add(a[0], iv.add(iv.mul(x, xf), iv.mul(y, yf)));
        return iv.add(val, [-n.err, n.err]);
      });
    }
    const [l, r] = v[n.k];
    if (r <= n.cut) return evaluate(n.a, v);
    if (l >= n.cut) return evaluate(n.b, v);
    const a = v.slice(),
      b = v.slice();
    a[n.k] = [l, n.cut];
    b[n.k] = [n.cut, r];
    const va = evaluate(n.a, a),
      vb = evaluate(n.b, b);
    return va.map(([l, r], k) => [Math.min(l, vb[k][0]), Math.max(r, vb[k][1])]);
  }
  return evaluate(tree.node, position);
}

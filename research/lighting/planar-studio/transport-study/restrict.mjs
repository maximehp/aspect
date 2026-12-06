// Exact polynomial pullback (up to arithmetic roundoff). A representational
// split inherits the settled trial function and adds no independent equations.
import { quadAt } from '../contact-charts.mjs';
function affineModes(p, mid, half) {
  const basis = [new Float64Array(p + 1)];
  basis[0][0] = 1;
  if (!p) return basis;
  basis.push(new Float64Array(p + 1));
  basis[1][0] = mid;
  basis[1][1] = half;
  for (let k = 2; k <= p; k++) {
    const a = new Float64Array(p + 1),
      x = basis[k - 1];
    for (let j = 0; j < k; j++) {
      a[j] += 2 * mid * x[j] - basis[k - 2][j];
      if (j === 0) a[1] += 2 * half * x[j];
      else {
        a[j - 1] += half * x[j];
        a[j + 1] += half * x[j];
      }
    }
    basis.push(a);
  }
  return basis;
}
export function restrictPacket(packet, splits) {
  const charts = [],
    coeff = [];
  for (const c of packet.charts) {
    const cut = c.dead ? null : splits(c);
    if (!cut) {
      charts.push({ ...c, off: coeff.length / 3 });
      if (!c.dead) coeff.push(...packet.coeff.slice(3 * c.off, 3 * (c.off + (c.degree + 1) ** 2)));
      continue;
    }
    const { axis } = cut,
      knots = [-1, ...(cut.knots ?? [cut.knot]), 1];
    if (![0, 1].includes(axis) || knots.some((v, j) => j > 0 && !(v > knots[j - 1])))
      throw Error('Invalid chart subdivision');
    for (let piece = 1; piece < knots.length; piece++) {
      const lo = knots[piece - 1],
        hi = knots[piece];
      const mid = (hi + lo) / 2,
        half = (hi - lo) / 2,
        m = c.degree + 1,
        g = { ...c, ...cut.metadata, off: coeff.length / 3 },
        basis = affineModes(c.degree, mid, half);
      if (c.endQuad || c.uvQuad && !c.polarSheet) {
        const shape = c.endQuad ?? c.uvQuad;
        const corner = (u, v) =>
          quadAt(shape, axis === 0 ? mid + half * u : u, axis === 1 ? mid + half * v : v);
        const quad = [corner(-1, -1), corner(1, -1), corner(1, 1), corner(-1, 1)];
        const x = quad.map((v) => v[0]),
          y = quad.map((v) => v[1]);
        g[c.endQuad ? "endQuad" : "uvQuad"] = quad;
        g[c.endQuad ? "localBounds" : "bounds"] = [Math.min(...x), Math.max(...x), Math.min(...y), Math.max(...y)];
      } else {
        const key = c.polarSheet ? 'polarLocal' : c.axes ? 'localBounds' : 'bounds',
          b = (c[key] ?? [-1, 1, -1, 1]).slice(),
          j = 2 * axis,
          f = (x) => (b[j] + b[j + 1] + x * (b[j + 1] - b[j])) / 2;
        g[key] = b.slice();
        g[key][j] = f(lo);
        g[key][j + 1] = f(hi);
      }
      if(!c.axes&&(c.uvQuad||c.polarSheet)&&(packet.jointSplines?.length||packet.materialProfiles?.length)){
        const box=(c.inheritedMaterialBounds??c.bounds).slice(),j=2*axis,left=box[j],right=box[j+1];
        box[j]=(left+right+(right-left)*lo)/2;box[j+1]=(left+right+(right-left)*hi)/2;g.inheritedMaterialBounds=box;
      }
      charts.push(g);
      function restrictCoefficients(source, offset){
      const out = new Float64Array(3 * m * m);
      for (let i = 0; i < m; i++)
        for (let j = 0; j < m; j++) {
          const n = axis === 0 ? i : j;
          for (let h = 0; h <= n; h++)
            for (let k = 0; k < 3; k++)
              out[3 * (axis === 0 ? h * m + j : i * m + h) + k] +=
                basis[n][h] * source[3 * (offset + i * m + j) + k];
        }
      return out;
      }
      coeff.push(...restrictCoefficients(packet.coeff,c.off));
      if(c.publishedResponse)g.publishedResponse=Array.from(restrictCoefficients(c.publishedResponse,0));
    }
  }
  return { ...packet, charts, coeff };
}

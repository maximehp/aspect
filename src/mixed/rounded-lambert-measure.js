// Surface-of-normals integrals for the affine image of one rounded box.
// The reference geometry uses local = A (point-center). Work in that same
// chart even when an authored floating frame is only nearly orthonormal.
import { exactBoxGeometry } from '../rounded-box.js';
import { dotQ, crossQ, absQ, subQ, divQ } from '../authored-scalar.js';
import { interval as I, add, mul, div, sqrt, pi, angle } from '../elementary-interval.js';

const axes = [0, 1, 2],
  one = I(1),
  sub = (a, b) => add(a, [-b[1], -b[0]]);
const abs = (v) => [Math.max(0, v[0], -v[1]), Math.max(-v[0], v[1])];
const sq = (v) => mul(abs(v), abs(v));
const dot = (a, b) => axes.reduce((v, j) => add(v, mul(a[j], b[j])), I(0));
const sum = (v) => v.reduce(add, I(0));
const length = (a) => sqrt(sum(a.map(sq)));
const positive = (v) => [Math.max(0, v[0]), Math.max(0, v[1])],
  negative = (v) => positive([-v[1], -v[0]]);
// Integral of two positive cosines over the common azimuthal lune.
// c is the length of the cross product and d is the dot product.
function lune(c, d) {
  let angular;
  if (d[0] > 0) angular = sub(pi, angle(div(c, d)));
  else if (d[1] < 0) angular = angle(div(c, [-d[1], -d[0]]));
  else if (c[0] > 0) angular = add(mul(I(0.5), pi), angle(div(d, c)));
  else angular = [0, pi[1]];
  const v = positive(add(c, mul(d, angular)));
  // Near antiparallelity c-|d|atan(c/|d|) loses relative precision.
  // Its integral is bounded by the integral of t²/d² from 0 to c.
  const D = abs(d);
  if (D[0] > 0) {
    const cubic = div(mul(c, sq(c)), mul(I(3), sq(D)));
    v[1] = Math.min(v[1], add(mul(pi, positive(d)), cubic)[1]);
  }
  return v;
}
export function roundedLambertMeasure(shape) {
  const { axes: chart, center, halfSize, radius } = exactBoxGeometry(shape);
  const dual = axes.map((i) => crossQ(chart[(i + 1) % 3], chart[(i + 2) % 3]));
  const det = dotQ(chart[0], dual[0]);
  if (!det.n || radius.n <= 0n || halfSize.some((h) => subQ(h, radius).n < 0n)) return;
  const J = div(one, I(absQ(det))),
    A = chart.map((row) => row.map(I));
  const B = dual.map((row) => row.map((v) => I(divQ(v, det))));
  const core = halfSize.map((h) => I(subQ(h, radius))),
    r = I(radius);
  const gram = chart.map((a) => chart.map((b) => I(dotQ(a, b))));
  const disk = mul(pi, sq(r));
  const flat = axes.map((j) => mul(I(4), mul(core[(j + 1) % 3], core[(j + 2) % 3])));
  const ring = core.map((a) => mul(I(2), mul(r, a)));
  const Q = axes.map((j) =>
    add(
      mul(I(2), flat[j]),
      add(mul(pi, add(ring[(j + 1) % 3], ring[(j + 2) % 3])), div(mul(I(4), disk), I(3))),
    ),
  );
  const bounds = gram.map((row, j) => {
    const radius = sum(row.filter((_, i) => i !== j).map(abs));
    return [sub(row[j], radius)[0], add(row[j], radius)[1]];
  });
  const singular = sqrt([
    Math.max(0, Math.min(...bounds.map((v) => v[0]))),
    Math.max(...bounds.map((v) => v[1])),
  ]);
  if (!(singular[0] > 0 && Number.isFinite(J[1]))) return;
  const inv = div(one, singular),
    mid = (inv[0] + inv[1]) / 2;
  const error = Math.max(sub(I(mid), I(inv[0]))[1], sub(I(inv[1]), I(mid))[1]);
  const area = mul(J, mul(singular, sum(Q)));
  const local = (v) => A.map((row) => dot(row, v));
  const quadratic = (v, w) => sum(Q.map((q, j) => mul(q, mul(v[j], w[j]))));
  function projected(v) {
    return mul(
      J,
      add(
        mul(disk, length(v)),
        sum(
          axes.map((j) =>
            add(
              mul(flat[j], abs(v[j])),
              mul(I(2), mul(ring[j], sqrt(add(sq(v[(j + 1) % 3]), sq(v[(j + 2) % 3]))))),
            ),
          ),
        ),
      ),
    );
  }
  function flux(source, into) {
    const s = local(source),
      p = local(into),
      image = projected(s);
    // Pair opposite normals. The remaining signed moment is the angular
    // covariance divided by |A^T n|, bounded over its singular interval.
    const drift = mul(I(mid), quadratic(s, p)),
      spread = mul(I(error), sqrt(mul(quadratic(s, s), quadratic(p, p))))[1];
    const hemisphere = add(mul(I(0.5), image), mul(I(0.25), mul(J, add(drift, [-spread, spread]))));
    return { projected: image, toward: [Math.max(0, hemisphere[0]), Math.min(image[1], hemisphere[1])] };
  }
  function scattering(source, into) {
    const a = local(source),
      b = local(into),
      v = axes.map((k) => {
        const j = (k + 1) % 3,
          h = (k + 2) % 3;
        return sub(mul(a[j], b[h]), mul(a[h], b[j]));
      });
    const planes = sum(
      axes.map((j) =>
        mul(flat[j], add(mul(positive(a[j]), positive(b[j])), mul(negative(a[j]), negative(b[j])))),
      ),
    );
    const curves = sum(
      axes.map((j) => {
        const h = (j + 1) % 3,
          k = (j + 2) % 3;
        return mul(mul(I(0.5), ring[j]), lune(abs(v[j]), add(mul(a[h], b[h]), mul(a[k], b[k]))));
      }),
    );
    const ball = mul(div(mul(I(2), sq(r)), I(3)), lune(length(v), dot(a, b)));
    return positive(mul(mul(J, inv), add(planes, add(curves, ball))));
  }
  // Average incoming directions affinely over the entire emitting sheet.
  // On a flat face this is the integral of one rectified affine form. On
  // the rounded part the signed covariance and its Cauchy remainder share
  // the same physical normal. Only one square root depends on the consumer.
  function finiteScattering(centerDirection, axisU, axisV) {
    const a = local(centerDirection),
      u = local(axisU),
      v = local(axisV);
    function meanPositive(x, B, C) {
      const b = abs(B),
        c = abs(C),
        width = add(b, c);
      if (add(x, width)[1] <= 0) return 0;
      if (sub(x, width)[0] >= 0) return x[1];
      const variance = div(add(sq(b), sq(c)), I(3));
      let cap = positive(mul(I(0.5), add(x, sqrt(add(sq(x), variance)))))[1];
      if (b[0] > 0 && c[0] > 0) {
        const cube = (z) => {
          const y = positive(z);
          return mul(y, sq(y));
        };
        const plus = add(x, b),
          minus = sub(x, b);
        const diff = sub(
          sub(cube(add(plus, c)), cube(sub(plus, c))),
          sub(cube(add(minus, c)), cube(sub(minus, c))),
        );
        cap = Math.min(cap, positive(div(diff, mul(I(24), mul(b, c))))[1]);
      }
      return cap;
    }
    const pos = a.map((x, j) => meanPositive(x, u[j], v[j])),
      neg = a.map((x, j) => meanPositive([-x[1], -x[0]], u[j], v[j]));
    const curve = axes.map((j) =>
      add(mul(pi, add(ring[(j + 1) % 3], ring[(j + 2) % 3])), div(mul(I(4), disk), I(3))),
    );
    const moment = sum(axes.map((j) => mul(curve[j], add(sq(a[j]), div(add(sq(u[j]), sq(v[j])), I(3))))));
    const signed = curve.map((q, j) => mul(q, a[j]));
    const scale = mul(J, inv);
    return (direction) => {
      const p = local(direction);
      const faces = sum(
        axes.map((j) => mul(flat[j], add(mul(I(pos[j]), positive(p[j])), mul(I(neg[j]), negative(p[j]))))),
      );
      const norm = sum(axes.map((j) => mul(curve[j], sq(p[j]))));
      const curved = mul(I(0.25), add(dot(p, signed), sqrt(mul(moment, norm))));
      return positive(mul(scale, add(faces, curved)))[1];
    };
  }
  const centre = center.map(I);
  function point(coreFraction, normal) {
    if (
      ![coreFraction, normal].every((v) => v?.length === 3 && v.every(Number.isFinite)) ||
      coreFraction.some((x, i) => Math.abs(x) > 1 || (normal[i] && Math.sign(normal[i]) !== coreFraction[i]))
    )
      return;
    const m = normal.map(I),
      len = length(m);
    if (!(len[0] > 0)) return;
    const u = core.map((a, i) => add(mul(I(coreFraction[i]), a), mul(r, div(m[i], len))));
    const grad = axes.map((j) => sum(axes.map((i) => mul(A[i][j], m[i]))));
    const metric = length(grad);
    if (!(metric[0] > 0)) return;
    return {
      cell: centre.map((a, j) => add(a, sum(axes.map((i) => mul(B[i][j], u[i]))))),
      normal: grad.map((x) => div(x, metric)),
    };
  }
  // Each open planar face is a real, disjoint part of the solid. Its central
  // half along the longer tangent leaves room for a common finite pupil.
  function flatFace(axis, sign) {
    const i = (axis + 1) % 3,
      j = (axis + 2) % 3;
    if (flat[axis][0] <= 0) return;
    const m = axes.map((k) => (k === axis ? sign : 0)),
      half = core[i][1] >= core[j][1] ? i : j;
    const corners = [-1, 1].flatMap((a) =>
      [-1, 1].map((b) => {
        const f = m.slice();
        f[i] = a;
        f[j] = b;
        f[half] *= 0.5;
        return point(f, m);
      }),
    );
    if (corners.some((v) => !v)) return;
    const cell = axes.map((k) => [
      Math.min(...corners.map((v) => v.cell[k][0])),
      Math.max(...corners.map((v) => v.cell[k][1])),
    ]);
    const world = dual[half].findIndex((q) => q.n),
      other = half === i ? j : i;
    const axisSpan =
      dual[half].filter((q) => q.n).length === 1 && !dual[other][world].n
        ? {
            axis: world,
            from: Math.min(...corners.map((p) => p.cell[world][1])),
            to: Math.max(...corners.map((p) => p.cell[world][0])),
          }
        : undefined;
    const limits = core.map((v, index) => mul(I(index === half ? 0.5 : 1), v)[0]);
    function sees(origin, wo) {
      const w = mul(I(sign), dot(A[axis], wo));
      if (w[0] <= 0) return false;
      const start = origin.map((v, k) => sub(v, centre[k]));
      const flight = div(sub(mul(I(sign), dot(A[axis], start)), I(halfSize[axis])), w);
      if (flight[0] <= 0) return false;
      return [i, j].every((k) => {
        const value = sub(dot(A[k], start), mul(flight, dot(A[k], wo)));
        return value[0] > -limits[k] && value[1] < limits[k];
      });
    }
    return {
      cell,
      normal: corners[0].normal,
      extremes: corners.map(p => p.cell),
      containsContact(cell) {
        const p = local(cell.map((q,k) => sub(q,centre[k])));
        return mul(I(sign),p[axis])[0]>0 && [i,j].every(k=>abs(p[k])[1]<limits[k]);
      },
      axisSpan,
      sees,
      area: mul(I(0.5), mul(flat[axis], mul(J, length(A[axis])))),
    };
  }
  function fullFlatFace(axis,sign) {
    if(flat[axis][0]<=0)return;
    const m=axes.map(k=>k===axis?sign:0), p=point(m,m);
    if(!p)return;
    return {...p,area:mul(flat[axis],mul(J,length(A[axis]))),
      tangents:axes.filter(k=>k!==axis).map(k=>B[k].map(v=>mul(core[k],v)))};
  }
  function blocksFrom(origin,forward,limit){
    const p=local(origin.map((v,j)=>sub(v,centre[j]))),d=local(forward);
    let lo=0,hi=limit[0];
    for(const j of axes){
      const a=(p[j][0]+p[j][1])/2,b=(d[j][0]+d[j][1])/2,H=I(halfSize[j])[1];
      if(!b){if(Math.abs(a)>H)return false;continue;}
      const x=(a-H)/b,y=(a+H)/b;
      lo=Math.max(lo,Math.min(x,y));hi=Math.min(hi,Math.max(x,y));
      if(lo>hi)return false;
    }
    const time=I(lo/2+hi/2);
    const distance=sum(axes.map((j)=>sq(positive(sub(abs(sub(p[j],mul(time,d[j]))),core[j])))));
    return time[0]>0&&time[1]<limit[0]&&distance[1]<sq(r)[0];
  }
  function missesFrom(origin,forward,limit) {
    const p=local(origin.map((v,j)=>sub(v,centre[j]))),d=local(forward);
    let a=0,b=limit[1];
    for(const i of axes){
      const h=I(halfSize[i])[1],s=d[i][0]>0?1:d[i][1]<0?-1:0;
      if(!s){
        const v=sub(p[i],mul([a,b],d[i]));
        if(v[0]>h||v[1]<-h)return true;
      }else{
        const t=div(mul(I(s),sub(p[i],[-h,h])),mul(I(s),d[i]));
        a=Math.max(a,t[0]);b=Math.min(b,t[1]);if(a>b)return true;
      }
    }
    return false;
  }
  return {
    area,blocksFrom,missesFrom,
    flux,
    scattering,
    finiteScattering,
    projectedArea: (q) => projected(local(q)),
    centre,
    point,
    flatFace,fullFlatFace,
  };
}

// Each native owner projects to an inclusive interval of columns on a camera
// row. The same projective coefficients give its depth and surface position.
import { boundSheet, materialSide } from './optical-incidence.js';
import { dot, point } from './projective-geometry.js';
import { roundedNumber, roundedRoot } from './authored-scalar.js';
import { quadraticField } from './quadratic-scalar.js';
import { rational, compare, affineValue } from './quadratic-real.js';
import * as range from './elementary-interval.js';
import { projectSolid } from './solid-projection.js';
const floor = (a, b) => (a >= 0n ? a / b : -((-a + b - 1n) / b));
const at = (l, x, y) => l[0] + x * l[1] + y * l[2];
function projectPlane(sheet, E, D, width) {
  const H = dot(sheet.support, E),
    W = D[9],
    bound = boundSheet(sheet, E);
  const direction = (l) => [0, 3, 6].map((k) => dot(l.slice(0, 3), D.slice(k, k + 3)));
  const sign = H > 0n ? -1n : 1n,
    absH = H > 0n ? H : -H;
  const forward = direction(sheet.support).map((v) => sign * v);
  let lines;
  const edges = sheet.sides.map((l) => ({ h: dot(l, E) * W, v: direction(l).map((v) => v * E[3]) }));
  if (H) lines = [[forward, true], ...bound.sides.map((l) => [direction(l), false])];
  else {
    lines = [
      [forward, false],
      [forward.map((v) => -v), false],
    ];
    for (const { h, v } of edges) {
      if (!h) lines.push([v, false]);
      if (h < 0n) {
        lines.push([v, true]);
        for (const e of edges) if (e.h >= 0n) lines.push([v.map((x, k) => e.h * x - h * e.v[k]), false]);
      }
    }
  }
  function span(y) {
    let lo = 0n,
      hi = BigInt(width - 1);
    for (const [[a, b, c], strict] of lines) {
      const h = a + c * BigInt(y) - (strict ? 1n : 0n);
      if (!b) {
        if (h < 0n) return [0, -1];
      } else if (b > 0n) {
        const v = -floor(h, b);
        if (v > lo) lo = v;
      } else {
        const v = floor(h, -b);
        if (v < hi) hi = v;
      }
      if (lo > hi) return [0, -1];
    }
    return [Number(lo), Number(hi)];
  }
  if (!H)
    return {
      span,
      edgeOn: true,
      hit(x, y) {
        let t = rational(0n);
        for (const e of edges)
          if (e.h < 0n) {
            const entry = rational(-e.h, at(e.v, BigInt(x), BigInt(y)));
            if (compare(t, entry) < 0) t = entry;
          }
        return { t };
      },
    };
  const denominator = forward.map((v) => E[3] * v),
    numerator = absH * W;
  const positions = [0, 1, 2].map((k) => forward.map((v, j) => E[k] * v + absH * D[k + 3 * j]));
  const normal = sheet.support.slice(0, 3),
    norm2 = dot(normal, normal);
  const n = normal.map((k) => (k * H < 0n ? -1 : 1) * roundedRoot({ n: k * k, d: norm2 }));
  const fixed = positions.map((l) => {
    const j = denominator.findIndex((v) => v);
    if (!l.every((v, k) => v * denominator[j] === l[j] * denominator[k])) return null;
    return denominator[j] > 0n ? { n: l[j], d: denominator[j] } : { n: -l[j], d: -denominator[j] };
  });
  const side = H > 0n ? 0 : 1;
  const oriented = normal.map((v) => ({ n: side ? -v : v, d: 1n }));
  const scale = denominator.reduce((m,x)=>m>(x<0n?-x:x)?m:(x<0n?-x:x),1n);
  const linear=[denominator,...positions].map(line=>line.map(v=>range.interval({n:v,d:scale})));
  const fixedBounds=fixed.map(v=>v&&range.interval(v));
  let cachedRow=-1, intercept;
  const maskCache=new WeakMap();
  return {
    span,
    numerator,
    denominator,
    shadowIntervals(masks,y,first,end){
      if(masks.some(m=>m.coplanar))return null;
      if(!maskCache.has(masks))maskCache.set(masks,masks.map(mask=>mask.inequalities.map(([row,strict])=>[
        denominator.map((v,k)=>row[3]*v+positions.reduce((a,l,j)=>a+row[j]*l[k],0n)),strict])));
      const result=[];
      for(const lines of maskCache.get(masks)){
        let l=BigInt(first),r=BigInt(end-1);
        for(const [[a,b,c],strict] of lines){
          const h=a+c*BigInt(y)-(strict?1n:0n);
          if(b>0n){const x=-floor(h,b);if(x>l)l=x;}
          else if(b<0n){const x=floor(h,-b);if(x<r)r=x;}
          else if(h<0n){r=l-1n;break;}
          if(l>r)break;
        }
        if(l<=r)result.push([Number(l),Number(r)+1]);
      }
      return result.sort((a,b)=>a[0]-b[0]);
    },
    pointBox(x,y){
      if(y!==cachedRow){
        cachedRow=y;
        intercept=linear.map(l=>range.add(l[0],range.mul([y,y],l[2])));
      }
      const at=i=>range.add(intercept[i],range.mul([x,x],linear[i][1]));
      const den=at(0);
      if(!(den[0]>0))return null;
      const box=fixedBounds.map((v,k)=>v??range.div(at(k+1),den));
      return box.every(([l,r])=>Number.isFinite(l)&&Number.isFinite(r))?{box,side}:null;
    },
    atPoint(X, Y, physical) {
      const den = at(denominator, X, Y),
        p = positions.map((l, k) => fixed[k] ?? { n: at(l, X, Y), d: den });
      return physical ? { p, n: oriented, side } : { p: p.map(roundedNumber), n };
    },
  };
}
export function projectSurfaces(geometry, eye, base, dx, dy, width, height) {
  const E = point(eye),
    D = point([...base, ...dx, ...dy]);
  for (const g of geometry)
    if (materialSide(g, eye) <= 0)
      throw Error('Camera lies on or inside material. Its optical trace is undefined.');
  const owners = geometry.map((g) =>
    g.sheet ? projectPlane(g.sheet, E, D, width) : projectSolid(g.solid, E, D, width),
  );
  const data = new Int32Array(geometry.length * height * 2);
  for (const [i, g] of owners.entries())
    for (let y = 0; y < height; y++) {
      const [first, last] = g.span(y),
        k = 2 * (geometry.length * y + i);
      data[k] = first;
      data[k + 1] = last;
    }
  let row = -1;
  const cache = new Map();
  function root(i, x, y) {
    if (row !== y) {
      cache.clear();
      row = y;
    }
    const key = i * width + x;
    if (!cache.has(key)) {
      const g = owners[i];
      cache.set(
        key,
        g.denominator ? { t: rational(g.numerator, at(g.denominator, BigInt(x), BigInt(y))) } : g.hit(x, y),
      );
    }
    return cache.get(key);
  }
  function nearer(i, j, x, y) {
    const a = owners[i],
      b = owners[j],
      X = BigInt(x),
      Y = BigInt(y);
    const diff =
      a.denominator && b.denominator
        ? a.numerator * at(b.denominator, X, Y) - b.numerator * at(a.denominator, X, Y)
        : compare(root(i, x, y).t, root(j, x, y).t);
    return diff < 0 || (!diff && i < j);
  }
  function surfaceAt(x, y, i, physical = false) {
    const g = owners[i],
      X = BigInt(x),
      Y = BigInt(y);
    if (g.denominator) return g.atPoint(X, Y, physical);
    if (g.edgeOn) throw Error('The visible edge-on sheet has no unique oriented radiance.');
    const hit = root(i, x, y);
    if (physical) {
      const t = hit.t,
        extension = t.s ? quadraticField(t.d) : undefined;
      const affine = (a, b, w) => {
        const den = w * t.c,
          constant = { n: a * t.c + b * t.a, d: den };
        return extension ? { a: constant, b: { n: b * t.s, d: den } } : constant;
      };
      const p = [0, 1, 2].map((k) =>
        affine(E[k] * D[9], E[3] * (D[k] + X * D[k + 3] + Y * D[k + 6]), E[3] * D[9]),
      );
      const sign = hit.flip ? -1n : 1n;
      const n = hit.g0.map((v, k) => affine(sign * v, sign * hit.g1[k], 1n));
      return { p, n, side: 0, extension };
    }
    const p = [0, 1, 2].map((k) =>
      affineValue(hit.t, E[k] * D[9], E[3] * (D[k] + X * D[k + 3] + Y * D[k + 6]), E[3] * D[9]),
    );
    return { p, n: g.normal(hit) };
  }
  return { data, nearer, surfaceAt, planeBox:(x,y,i)=>owners[i].pointBox?.(x,y), shadowIntervals:(i,...args)=>owners[i].shadowIntervals?.(...args), kinds: Int32Array.from(owners, (o) => (o.denominator ? 0 : 1)) };
}

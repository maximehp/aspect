// Whole-boundary verification. A sheet receives lamp power proportional to
// the solid angle on which it is the first hit. Signed plane forms clip this
// domain before the solid angle is read from its actual boundary vertices.
import { exact, addQ, absQ, dotQ, crossQ } from '../../src/authored-scalar.js';
import {supportForm,planeExtrema} from '../../src/shape-support.js';
import { point, dot, cross,plane, primitive, abs } from '../../src/projective-geometry.js';
import { sheetForms, sheetVertices, boundSheet, overlappingSheets } from '../../src/optical-incidence.js';
import { roundedPositive } from '../../src/rounded-elementary.js';
const zero = exact(0);
export function cut(poly, heights) {
  const inside = [],
    outside = [];
  for (const [i, p] of poly.entries()) {
    const j = (i + 1) % poly.length,
      q = poly[j],
      a = heights[i],
      b = heights[j];
    if (a >= 0n) inside.push(p);
    if (a <= 0n) outside.push(p);
    if (a * b < 0n) {
      const r = p.map((x, k) => a * q[k] - b * x);
      const v = primitive(r, r[3] < 0n ? -1n : 1n);
      inside.push(v);
      outside.push(v);
    }
  }
  return [inside, outside];
}
export function removeShadow(poly, forms) {
  const signs = forms.map((l) => poly.map((p) => dot(l, p)));
  if (signs.some((h) => h.every((x) => x <= 0n))) return [poly];
  const outside = [];
  for (const l of forms) {
    const h = poly.map((p) => dot(l, p));
    if (h.every((x) => x >= 0n)) continue;
    if (h.every((x) => x <= 0n)) {
      outside.push(poly);
      break;
    }
    const [keep, pass] = cut(poly, h);
    outside.push(pass);
    poly = keep;
  }
  return outside;
}
const bits = new DataView(new ArrayBuffer(8));
function adjacent(x, up) {
  if (!x) return up ? Number.MIN_VALUE : 0;
  bits.setFloat64(0, x);
  bits.setBigUint64(0, bits.getBigUint64(0) + (up ? 1n : -1n));
  return bits.getFloat64(0);
}
function triangleCoefficients(a, b, c) {
  const rays = [a, b, c],
    D = absQ(dotQ(a, crossQ(b, c)));
  if (!D.n) return null;
  const norm2 = rays.map((v) => dotQ(v, v)),
    pair = rays.map((v, i) => dotQ(v, rays[(i + 1) % 3]));
  return {norm2,pair,D};
}
function triangleInterval({norm2,pair,D},{from,sqrt,times,acute,add}){

    const lengths = norm2.map((x) => sqrt(from(x)));
    let N = lengths.reduce(times);
    for (let i = 0; i < 3; i++) N = add(N, times(from(pair[i]), lengths[(i + 2) % 3]));
    const d = from(D);
    if (!d[0]) return null;
    // Norm of N+iD equals sqrt(2*(|a||b|+a.b)*(|b||c|+b.c)*(|c||a|+c.a)).
    const sq = N[0] < 0n && N[1] > 0n ? [0n, times(N, N)[1]] : times(N, N);
    const den = add(sqrt(add(sq, times(d, d))), N);
    if (den[0] <= 0n) return null;
    return acute(d, den).map((x) => 4n * x);
}
function triangle(a,b,c){
  const t=triangleCoefficients(a,b,c);
  return t?roundedPositive(ops=>triangleInterval(t,ops)):0;
}
export function planarLampAngles(pose) {
  const eye = point(pose.lightPosition);
  const sheets = pose.shapes.flatMap((s, i) =>
    s.axes ? [] : [{ id: s.id, owner: i, forms: sheetForms(s), vertices: sheetVertices(s) }],
  );
  if (
    sheets.some((a, i) =>
      sheets
        .slice(i + 1)
        .some((b) =>
          overlappingSheets(
            { sheet: a.forms, vertices: a.vertices },
            { sheet: b.forms, vertices: b.vertices },
          ),
        ),
    )
  )
    return null;
  const barriers = sheets
    .map((s) => boundSheet(s.forms, eye))
    .map((b) => (b.onPlane ? null : [b.behind, ...b.sides]));
  const dir = (p) => {
    const d = p.slice(0, 3).map((x, k) => x * eye[3] - eye[k] * p[3]);
    const w = d.reduce((v, x) => (abs(x) > v ? abs(x) : v), 0n);
    return d.map((n) => exact({ n, d: w }));
  };
  return sheets.map((s, i) => {
    let parts = dot(s.forms.support, eye) ? [s.vertices] : [];
    for (const [j, forms] of barriers.entries())
      if (j !== i && forms) parts = parts.flatMap((p) => removeShadow(p, forms));
    let lower = zero,
      upper = zero,
      count = 0;
    for (const poly of parts) {
      const rays = poly.map(dir);
      for (let j = 2; j < rays.length; j++) {
        const angle = triangle(rays[0], rays[j - 1], rays[j]);
        if (angle === 0) {
          // An exactly degenerate triangle has zero mass. A positive
          // subnormal solid angle can also round to zero.
          if (!dotQ(rays[0], crossQ(rays[j - 1], rays[j])).n) continue;
        }
        lower = addQ(lower, exact(adjacent(angle, false)));
        upper = addQ(upper, exact(adjacent(angle, true)));
        count++;
      }
    }
    return { owner: s.owner, id: s.id, lower, upper, triangles: count };
  });
}

// Cancel interior oriented edges, including partial overlaps. What survives
// is a finite boundary expression for the actual angular union on this chart.
export function orientedBoundary(axis,pieces){
  const lines=new Map(),u=(axis+1)%3,v=(axis+2)%3;
  function insert(poly,sign){
    for(const [i,p] of poly.entries()){
      const q=poly[(i+1)%poly.length],l=cross([p[u],p[v],p[3]],[q[u],q[v],q[3]]);
      const pivot=l.find(x=>x);
      if(!pivot)continue;
      const key=primitive(l,pivot<0n?-1n:1n).join('/');
      if(!lines.has(key))lines.set(key,new Map());
      const events=lines.get(key),k=l[1]?u:v,dir=q[k]*p[3]-p[k]*q[3];
      const weight=sign*(dir<0n?-1:1);
      function add(point,count){
        const t=exact({n:point[k],d:point[3]}),id=t.n+'/'+t.d;
        const value=events.get(id)??{p:point,t,count:0};value.count+=count;events.set(id,value);
      }
      add(dir<0n?q:p,weight);add(dir<0n?p:q,-weight);
    }
  }
  for(const [poly,sign] of pieces)insert(poly,sign);
  const edges=[];
  for(const events of lines.values()){
    const ordered=[...events.values()].filter(v=>v.count).sort((a,b)=>a.t.n*b.t.d<b.t.n*a.t.d?-1:1);
    let weight=0,last;
    for(const e of ordered){
      if(weight)edges.push({start:last,end:e.p,weight});
      weight+=e.count;last=e.p;
    }
    if(weight)throw Error('Unbalanced angular contour');
  }
  return edges;
}
function unionBoundary(axis,side,full,open){
  const origin=[0n,0n,0n];origin[axis]=side;
  const terms=[];
  for(const edge of orientedBoundary(axis,[[full,1],...open.map(p=>[p,-1])])){
    const a=edge.start.slice(0,3),b=edge.end.slice(0,3),orientation=dot(origin,cross(a,b))*side;
    if(orientation)terms.push({weight:edge.weight*(orientation<0n?-1:1),rays:[origin,primitive(a),primitive(b)]});
  }
  return terms;
}
export function solidAngleValue(terms,gain=exact(1),constant=zero) {
  const laws=terms.map(({weight,rays})=>{
    const d=rays.map(v=>{const m=v.reduce((n,x)=>abs(x)>n?abs(x):n,0n);return v.map(n=>exact({n,d:m}));});
    return {weight:BigInt(weight),coefficients:triangleCoefficients(...d)};
  });
  return roundedPositive(ops=>{
    let sum=[0n,0n];
    for(const {weight,coefficients} of laws){
      const v=triangleInterval(coefficients,ops);
      if(!v)return null;
      sum=ops.add(sum,(weight<0n?[v[1],v[0]]:v).map(x=>weight*x));
    }
    return ops.add(ops.from(constant),ops.times(sum,ops.from(gain)));
  });
}
// Certify that adding the curved owners cannot add any intercepted lamp
// directions. Clip the six projective direction charts by all sheet cones.
// For each remaining open angular component, separate every true solid from
// that cone by an exact support plane. Grazing boundaries have zero measure.
export function certifyInterceptedDirections(pose) {
  const eye=point(pose.lightPosition);
  const forms=pose.shapes.filter(s=>!s.axes).map(s=>boundSheet(sheetForms(s),eye)).filter(b=>!b.onPlane)
    .map(b=>[b.behind,...b.sides].map(l=>[...l.slice(0,3),0n]));
  const solids=pose.shapes.filter(s=>s.axes).map(s=>supportForm(s));
  let clearCones=0,unresolved=0;const terms=[];
  for(let k=0;k<3;k++) for(const side of [-1n,1n]){
    const polygon=[[-1n,-1n],[1n,-1n],[1n,1n],[-1n,1n]].map(([u,v])=>{
      const w=[0n,0n,0n,1n];w[k]=side;w[(k+1)%3]=u;w[(k+2)%3]=v;return w;
    });
    let open=[polygon];
    for(const cone of forms)open=open.flatMap(p=>removeShadow(p,cone));
    terms.push(...unionBoundary(k,side,polygon,open));
    for(const p of open){
      if(p.length<3)continue;
      const d=p.map(q=>q.slice(0,3));
      const inward=d.flatMap((a,i)=>{
        const axis=cross(a,d[(i+1)%d.length]);
        const first=d.map(v=>dot(axis,v)).find(v=>v!==0n);
        if(!first)return [];
        return [plane(first<0n?axis.map(x=>-x):axis,eye)];
      });
      if(!inward.length)continue;
      clearCones++;
      for(const s of solids)if(!inward.some(l=>planeExtrema(s,l)[1]<=0))unresolved++;
    }
  }
  return {clearCones,unresolved,complete:unresolved===0,terms};
}

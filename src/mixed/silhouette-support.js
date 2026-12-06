// Receiver coordinates are normalized to [-1,1] on each axis of a material
// patch. Each ideal projected clipping line is affine in these coordinates.
// For two lines supporting a corner, its signed distance from a third is a
// 3-by-3 determinant divided by the determinant of the supporting normals.
// Form each polynomial before bounding it so the shared receiver cancels.
const absolute = (range) => Math.max(Math.abs(range[0]), Math.abs(range[1]));
const det2 = (a, b) => a[0] * b[1] - a[1] * b[0];
const det3 = (a, b, c) =>
  det2(a,b)*c[2] + det2(b,c)*a[2] + det2(c,a)*b[2];

export function affineSupport(lines, error) {
  const coefficients = Array.from({length:4}, () => [0,0,0]);
  for(let j=0;j<lines.length;j++) {
    for(let k=0;k<4;k++) {
      const weight = k === 0 || ((j >> (k-1)) & 1) ? 1/lines.length : -1/lines.length;
      for(let c=0;c<3;c++) coefficients[k][c] += weight*lines[j][c];
    }
  }
  return {coefficients, error};
}
export function constantSupport(line, error=0) {
  return {coefficients:[line], error};
}
const powers = [0,1,4,16];
// On [-1,1] the four cubic Bernstein coefficients enclose a polynomial.
// Apply the tensor basis in the two directions with the largest variation.
// The narrow remaining receiver coordinate retains its interval enclosure.
const bernstein=[
  [1,1,1,1],[-1,-1/3,1/3,1],[1,-1/3,-1/3,1],[-1,1,-1,1],
];
const tensor=Array.from({length:16},(_,power)=>Array.from({length:16},(_,i)=>
  bernstein[power%4][i%4]*bernstein[power>>2][i>>2]));
function polynomialBounds(coeff,lo,hi){
  const influence=[0,0,0];let nonlinear=0;
  for(let i=1;i<coeff.length;i++){
    const a=Math.abs(coeff[i]);if(!a)continue;
    const x=i&3,y=(i>>2)&3,z=i>>4;
    if(x)influence[0]+=a;if(y)influence[1]+=a;if(z)influence[2]+=a;
    if(x+y+z>=2)nonlinear+=a;
  }
  if(nonlinear<1e-5*(hi-lo))return [lo,hi];
  const narrow=influence.indexOf(Math.min(...influence)),u=(narrow+1)%3,v=(narrow+2)%3;
  const patch=new Float64Array(16);
  let lower=0,upper=0;
  for(let i=0;i<coeff.length;i++){
    const a=coeff[i];if(!a)continue;
    if(((i>>(2*narrow))&3)!==0){
      if(i&21){lower-=Math.abs(a);upper+=Math.abs(a);}
      else{lower+=Math.min(a,0);upper+=Math.max(a,0);}
      continue;
    }
    const row=tensor[((i>>(2*u))&3)+4*((i>>(2*v))&3)];
    for(let j=0;j<16;j++)patch[j]+=a*row[j];
  }
  return [Math.max(lo,Math.min(...patch)+lower),Math.min(hi,Math.max(...patch)+upper)];
}
function determinant(a,b,c) {
  const coeff = new Float64Array(c ? 64 : 48);
  const aa = a.coefficients, bb=b.coefficients, cc=c?.coefficients;
  let magnitude=0;
  for(let i=0;i<aa.length;i++) for(let j=0;j<bb.length;j++) {
    const degree=powers[i]+powers[j];
    if(cc) for(let k=0;k<cc.length;k++) {
      const term=det3(aa[i],bb[j],cc[k]);
      coeff[degree+powers[k]]+=term;
      // Include cancellation inside the determinant, as well as summation.
      magnitude += aa[i].reduce((s,x)=>s+Math.abs(x),0) *
        bb[j].reduce((s,x)=>s+Math.abs(x),0) * cc[k].reduce((s,x)=>s+Math.abs(x),0);
    } else {
      coeff[degree]+=det2(aa[i],bb[j]);
      magnitude+=Math.abs(aa[i][0]*bb[j][1])+Math.abs(aa[i][1]*bb[j][0]);
    }
  }
  let lower=coeff[0],upper=lower;
  for(let i=1;i<coeff.length;i++) {
    const v=coeff[i];
    if((i & 21)===0){lower+=Math.min(v,0);upper+=Math.max(v,0);}
    else {lower-=Math.abs(v);upper+=Math.abs(v);}
  }
  const e=1e-12*(1+magnitude);
  const [lo,hi]=polynomialBounds(coeff,lower,upper);
  return [lo-e,hi+e];
}
// Reconvergent clipping histories reuse the same physical line operands.
const pairRanges = new WeakMap();
const tripleRanges = new WeakMap();
function cachedDeterminant(a,b,c) {
  const top=c?tripleRanges:pairRanges;
  let right=top.get(a);
  if(!right){right=new WeakMap();top.set(a,right);}
  if(!c){
    let range=right.get(b);
    if(!range){range=determinant(a,b);right.set(b,range);}
    return range;
  }
  let last=right.get(b);
  if(!last){last=new WeakMap();right.set(b,last);}
  let range=last.get(c);
  if(!range){range=determinant(a,b,c);last.set(c,range);}
  return range;
}
const difference=(a,b)=>a.map((v,k)=>v-b[k]);
const vectorProduct=(a,b)=>a.map((_,k)=>a[(k+1)%3]*b[(k+2)%3]-a[(k+2)%3]*b[(k+1)%3]);
const inner=(a,b)=>a.reduce((sum,v,k)=>sum+v*b[k],0);
const same=(a,b)=>a.every((x,k)=>x===b[k]);
function productRange(a,b) {
  const values=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];
  return [Math.min(...values),Math.max(...values)];
}
function sharedVertexDistance(a,b,line) {
  const e=a.line.world,f=b.line.world;
  if(!e || !f || e.points!==f.points)return null;
  const v=[e.a,e.b].find(p=>same(p,f.a)||same(p,f.b));
  if(!v)return null;
  const {u:U,v:V,w:W,du,dv}=e.axes;
  const normal=vectorProduct(difference(e.b,e.a),difference(f.b,f.a));
  const depth=[],face=[],ideal=[],radial=[];
  const l=line.world;
  if(!l && line.coefficients.length!==1)return null;
  const orientation=(V===(U+1)%3?1:-1)*e.sign*f.sign*du*dv;
  for(const p of e.points){
    const r=difference(v,p),z=e.lamp.c[W]-p[W];
    depth.push(r[W]);face.push(orientation*inner(r,normal));
    if(!r[W])return null;
    const t=z/r[W];radial.push(t);
    if(l){
      ideal.push(l.sign*inner(vectorProduct(difference(l.a,p),difference(l.b,p)),r));
    }else{
      const q=[(p[U]-e.lamp.c[U]+t*r[U])/du,(p[V]-e.lamp.c[V]+t*r[V])/dv,1];
      ideal.push(inner(line.coefficients[0],q));
    }
  }
  const ext=v=>[Math.min(...v),Math.max(...v)];
  // n1 x n2 = (v-p) times det(v-p,edge1,edge2). Both factors of
  // the projected denominator are affine over the entire receiver cell.
  const denominator=productRange(ext(depth),ext(face));
  const size=Math.max(1,...e.points.flat().map(Math.abs),...v.map(Math.abs),
    ...e.a.map(Math.abs),...e.b.map(Math.abs),...f.a.map(Math.abs),...f.b.map(Math.abs),
    ...(l?[...l.a,...l.b]:line.coefficients[0]).map(Math.abs));
  const round=2e-13*(1+size)**4*(1+Math.abs(du*dv));
  if(denominator[0]<=round && denominator[1]>=-round)return null;
  const den=Math.min(...denominator.map(Math.abs))-round;
  // For a third physical edge the tetrahedron determinant is affine in p.
  // For a constant source line its distance is a ratio of affine forms,
  // with a fixed-sign denominator and extrema at receiver vertices.
  const d=l?productRange(ext(radial),ext(ideal)):ext(ideal);
  const err=(a.error*absolute(cachedDeterminant(b.line,line))+
    b.error*absolute(cachedDeterminant(a.line,line)))/den+line.error+
    round*(1+Math.max(...radial.map(Math.abs)))*(1+1/Math.min(...depth.map(Math.abs)));
  return [d[0]-err,d[1]+err];
}
export function determinantDistance(corner, line) {
  const [a,b]=corner.support ?? [];
  if(!a || !b) return null;
  const related=sharedVertexDistance(a,b,line);
  const den=cachedDeterminant(a.line,b.line);
  if(den[0]<=0 && den[1]>=0) return related;
  const num=cachedDeterminant(a.line,b.line,line);
  const e=a.error*absolute(cachedDeterminant(b.line,line)) + b.error*absolute(cachedDeterminant(a.line,line));
  const q=[num[0]-e,num[1]+e].flatMap(v=>den.map(d=>v/d));
  const general=[Math.min(...q)-line.error,Math.max(...q)+line.error];
  if(!related)return general;
  const lo=Math.max(related[0],general[0]),hi=Math.min(related[1],general[1]);
  return lo<=hi?[lo,hi]:general;
}
export function rectangleSupports(poly) {
  const edges = poly.map((p,i)=>{
    const k=1-(i%2),next=poly[(i+1)%4];
    const lo=Math.min(p[k][0],next[k][0]),hi=Math.max(p[k][1],next[k][1]);
    const row=[Number(k===0),Number(k===1),-(lo+hi)/2];
    return {line:constantSupport(row),error:(hi-lo)/2 + 1e-12};
  });
  return poly.map((v,i)=>Object.assign(v.slice(),{support:[edges[(i+3)%4],edges[i]]}));
}
export function supportedClip(clip, vertices, plane) {
  const support=plane.support;
  if(!support)return clip(vertices,plane);
  const result=clip(vertices,plane,(v,interval)=>{
    if(interval[0]>0 || interval[1]<0)return interval;
    const tight=determinantDistance(v,support);
    if(!tight)return interval;
    const lo=Math.max(tight[0],interval[0]),hi=Math.min(tight[1],interval[1]);
    return lo<=hi?[lo,hi]:interval;
  });
  if(!result?.inside) return result;
  // A rounded interpolation moves a corner by at most a few float32 ulps
  // of the source unit square. Bound the old common edge and the new line.
  const residual=line=>4e-6*(1+line.coefficients.reduce((s,v)=>s+v.reduce((q,x)=>q+Math.abs(x),0),0));
  for(let i=0;i<vertices.length;i++) {
    const j=(i+1)%vertices.length;
    if(result.inside[i]===result.inside[j])continue;
    const q=result.vertices[result.starts[i]+Number(result.inside[i])];
    const common=vertices[i].support?.find(a=>vertices[j].support?.some(b=>b.line===a.line));
    const incident=common && vertices[j].support.find(b=>b.line===common.line);
    q.support=[{line:support,error:support.error+residual(support)}];
    if(common)q.support.push({line:common.line,error:Math.max(common.error,incident.error)+residual(common.line)});
  }
  return result;
}

// On a parallel rectangle the projection of a gate coordinate g onto the
// emitter satisfies A(p) q + B(p) = 0. Both coefficients are affine in
// the *same* receiver p as every hull support. Source-edge saturation
// replaces that line by q = +/-1. Keep a constant enclosure at a change
// of saturation. Verify the actual rounded inputs once per aperture.
export function portalSupports(points,gate,lamp,axes,input) {
  const old=rectangleSupports(input),rows=[];
  const coord=[axes.u,axes.v],stride=[axes.du,axes.dv],w=axes.w;
  const evaluate=(v,p)=>v[3]+p.reduce((s,x,k)=>s+x*v[k],0);
  for(let i=0;i<4;i++){
    const dim=1-(i%2),k=coord[dim],d=stride[dim];
    const upper=i===1||i===2;
    const g=(upper===(d>0)?gate.hi:gate.lo)[k],G=gate.c[w],L=lamp.c[w],c=lamp.c[k];
    const a=[0,0,0,G*d],b=[0,0,0,c*G-g*L];
    a[w]=-d;b[w]=g-c;b[k]=L-G;
    const projected=points.map(p=>-evaluate(b,p)/evaluate(a,p));
    const lo=Math.min(...projected),hi=Math.max(...projected);
    if(lo>1 || hi< -1){
      // The pre-existing enclosure is already constant on a saturated side.
      rows.push(null);continue;
    }
    if(lo< -1||hi>1){rows.push(null);continue;}
    const den=Math.max(...points.map(p=>Math.abs(evaluate(a,p))));
    const A=a.map(x=>Math.fround(x/den)),B=b.map(x=>Math.fround(x/den));
    const coeffs=points.map(p=>{
      const l=[0,0,evaluate(B,p)];l[dim]=evaluate(A,p);return l;
    });
    const size=points.reduce((m,p)=>Math.max(m,...[A,B].map(v=>Math.abs(v[3])+p.reduce((s,x,k)=>s+Math.abs(x*v[k]),0))),0);
    const allowed=0.00001*(1+size),err=allowed+0.000002*(1+size);
    const line=affineSupport(coeffs,0);
    const h={line,error:err};
    old[i].support[1]=h;old[(i+1)%4].support[0]=h;
    rows.push({A,B,allowed,dim});
  }
  return {input:old,rows};
}

// Tangent of the actual three-support incidence polynomial over this receiver
// patch. The split only localizes the proof. Every daughter recomputes its
// enclosing bounds, including the linearization and device guard bands.
export function receiverEvent(corner,cut,lo,hi){
  const [a,b]=corner.support??[];
  if(!a||!b||!cut.support)return null;
  const coeffs=[a.line,b.line,cut.support].map(l=>l.coefficients);
  const c=coeffs.map(l=>l[0]),zero=[0,0,0];
  const g=[0,1,2].map(k=>det3(coeffs[0][k+1]??zero,c[1],c[2])+det3(c[0],coeffs[1][k+1]??zero,c[2])+det3(c[0],c[1],coeffs[2][k+1]??zero));
  const dim=hi.map((x,k)=>x-lo[k]);
  const n=g.map((v,k)=>dim[k]>.001?2*v/dim[k]:0);
  const size=Math.hypot(...n);if(size<1e-10)return null;
  const center=hi.map((x,k)=>(lo[k]+x)/2);
  const w=det3(...c)-n.reduce((s,x,k)=>s+x*center[k],0);
  return [...n,w].map(x=>Math.fround(x/size));
}

// Enclose every line of a convex film patch through a homogeneous sphere.
// The cross-product discriminant stays well conditioned at ordinary incidence.
// A failed enclosure leaves the existing finite-face construction in charge.
import {add,mul,div,sqrt,interval} from '../elementary-interval.js';
const C=interval,neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b));
const fixed=p=>p.map(C),sum=(p,q)=>p.map((v,k)=>add(v,q[k]));
const minus=(p,q)=>p.map((v,k)=>sub(v,q[k]));
const scaled=(p,x)=>p.map(v=>mul(v,x));
const dot=(p,q)=>p.reduce((a,v,k)=>add(a,mul(v,q[k])),C(0));
const axisDot=(p,v)=>dot(p,fixed(v));
const cross=(p,q)=>p.map((_,k)=>{const i=(k+1)%3,j=(k+2)%3;return sub(mul(p[i],q[j]),mul(p[j],q[i]));});
function length(p){
  const squares=p.map(x=>{const a=mul(x,x);return [Math.max(0,a[0]),a[1]];});
  return sqrt(squares.reduce(add));
}
function normalized(p){const l=length(p);return p.map(v=>div(v,l));}

export function patchDirections(view,poly){
  const bounds=[0,1].map(k=>[Math.min(...poly.map(p=>p[k])),Math.max(...poly.map(p=>p[k]))]);
  return normalized(sum(fixed(view.d),sum(scaled(fixed(view.r),bounds[0]),scaled(fixed(view.v),bounds[1]))));
}

export function spherePatchBundle(view,poly,ball,order){
  const d=patchDirections(view,poly);
  const off=minus(fixed(view.p),fixed(ball.c)),v=cross(off,d);
  const disc=sub(mul(C(ball.r),C(ball.r)),dot(v,v));
  if(!(disc[0]>0))return;
  const depth=sub(neg(dot(off,d)),sqrt(disc));
  if(!(depth[0]>2e-6))return;
  const q=sum(off,scaled(d,depth)),n=normalized(q),cos=neg(dot(n,d));
  if(order<0)return {p:sum(q,fixed(ball.c)),d:sum(d,scaled(n,mul(C(2),cos)))};
  if(!(cos[0]>0))return;
  const eta=C(1/ball.mat[3]),ct2=sub(C(1),mul(mul(eta,eta),sub(C(1),mul(cos,cos))));
  if(!(ct2[0]>0))return;
  const ct=sqrt(ct2),chord=mul(C(2*ball.r),ct);
  let p=q,inside=sum(scaled(d,eta),scaled(n,sub(mul(eta,cos),ct)));
  for(let j=0;j<=order;j++){
    p=sum(p,scaled(inside,chord));
    const normal=normalized(p);
    if(j===order)return {p:sum(p,fixed(ball.c)),
      d:sum(scaled(inside,C(ball.mat[3])),scaled(normal,sub(cos,mul(C(ball.mat[3]),ct))))};
    inside=sum(inside,scaled(normal,mul(C(-2),ct)));
  }
}

// Bound the first transverse hit itself when a whole depth slab straddles
// an end. The silhouette of a rounded rectangle consists of four finite
// line segments and four quarter circles. Every forward first hit lies on
// a front-facing segment or the near root of one of the circles.
export function lateralCoverage({p,d},{s,k}){
  const rel=minus(p,fixed(s.c)),pos=s.v.slice(0,3).map(n=>axisDot(rel,n)),dir=s.v.slice(0,3).map(n=>axisDot(d,n));
  const u=(k+1)%3,v=(k+2)%3,r=-s.r,core=s.half.map(h=>h-r);
  const pad=1e-4*Math.max(1,...s.c.map(Math.abs),...s.half);
  const ds=add(mul(dir[u],dir[u]),mul(dir[v],dir[v]));
  if(!(ds[0]>1e-10))return false;
  const at=(axis,t)=>add(pos[axis],mul(t,dir[axis]));
  const central=t=>{
    const z=at(k,t);
    return z[0]>-core[k]+pad && z[1]<core[k]-pad;
  };
  // Exclude a missed body before considering its possible end features.
  let first=0,last=Infinity;
  for(const j of [u,v]){
    const speed=dir[j],sign=speed[0]>0?1:speed[1]<0?-1:0;
    if(!sign)continue;
    const q=mul(pos[j],C(sign)),slope=mul(C(sign),speed);
    first=Math.max(first,div(sub(C(-s.half[j]-pad),q),slope)[0]);
    last=Math.min(last,div(sub(C(s.half[j]+pad),q),slope)[1]);
  }
  if(first>last)return true;
  if(!(first>2e-6 && Number.isFinite(last)))return false;
  if(central([first,last]))return true;
  for(const [j,h] of [[u,v],[v,u]])for(const sign of [-1,1]){
    const speed=mul(C(-sign),dir[j]);if(speed[1]<=0)continue;
    if(speed[0]<=0)return false;
    const t=div(sub(mul(C(sign),pos[j]),C(s.half[j])),speed);
    if(t[1]<first || t[0]>last)continue;
    const other=at(h,t);
    if(other[0]>core[h]+pad || other[1]<-core[h]-pad)continue;
    if(!central(t))return false;
  }
  for(const a of [-1,1])for(const b of [-1,1]){
    const x=sub(pos[u],C(a*core[u])),y=sub(pos[v],C(b*core[v]));
    const moment=sub(mul(x,dir[v]),mul(y,dir[u]));
    const disc=sub(mul(C(r*r),ds),mul(moment,moment));
    if(disc[1]<0)continue;
    const proj=add(mul(x,dir[u]),mul(y,dir[v]));
    const t=div(sub(neg(proj),sqrt([Math.max(0,disc[0]),disc[1]])),ds);
    if(t[1]<first || t[0]>last)continue;
    if(mul(C(a),sub(at(u,t),C(a*core[u])))[1]<-pad ||
        mul(C(b),sub(at(v,t),C(b*core[v])))[1]<-pad)continue;
    if(!central(t))return false;
  }
  return true;
}

export function bundleInExterior(bundle,region,bands,sections){
  if(!bundle)return false;
  const {p,d}=bundle,{n,gate}=region,den=axisDot(d,n);
  if(!(den[0]>1e-5))return false;
  const h=axisDot(minus(p,fixed(gate.c)),n);
  const at=depth=>{
    const t=div(sub(C(depth),h),den);
    return t[0]>2e-6?sum(p,scaled(d,t)):null;
  };
  const aperture=at(0);
  if(!aperture || !gate.sides.every((side,i)=>axisDot(minus(aperture,fixed(gate.v[i])),side)[0]>1e-4))return false;
  const withinBands=bands.every(b=>b.tangent && [b.near,b.far].every(z=>{
    const end=at(z);if(!end)return false;
    const along=axisDot(end,b.axis),pad=Math.max(1e-4,1e-4*b.scale);
    return along[0]>b.lo+pad && along[1]<b.hi-pad;
  }));
  return withinBands || Boolean(sections && bands.every(b=>b.tangent) && sections.every(s=>lateralCoverage(bundle,s)));
}

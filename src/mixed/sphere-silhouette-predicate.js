// Centered mean-value form of a rounded extrusion's signed silhouette.
// Operands are the incident camera direction. The incident sphere point,
// normals, and Snell map are eliminated during compilation. The derivative
// enclosure and a bound on every Hessian entry bound its error at each read.
import * as I from '../elementary-interval.js';
const point=x=>[x,x],minus=x=>[-x[1],-x[0]],width=x=>x[1]-x[0];
const zero=point(0),one=point(1);
// Carry the value at the box center through the same arithmetic. Tighten
// each natural interval by its mean-value enclosure before the next step.
const absmax=v=>Math.max(Math.abs(v[0]),Math.abs(v[1]));
const maxGradient=a=>Math.max(...a.gradient.map(absmax));
const components=fn=>[0,1,2].map(fn);
function enclosed(value,gradient,anchor,reach,curvature){
  if(reach){
    const delta=gradient.map((v,k)=>I.mul(v,[-reach[k],reach[k]])).reduce(I.add);
    const centered=I.add(anchor,delta);
    value=[Math.max(value[0],centered[0]),Math.min(value[1],centered[1])];
  }
  return {value,gradient,anchor,reach,curvature:curvature*(1+1e-14)+Number.MIN_VALUE};
}
function constant(x){
  return {value:point(x),gradient:[zero,zero,zero],anchor:point(x),reach:null,curvature:0};
}
const add=(a,b)=>enclosed(I.add(a.value,b.value),components(i=>I.add(a.gradient[i],b.gradient[i])),
  I.add(a.anchor,b.anchor),a.reach??b.reach,a.curvature+b.curvature);
const neg=a=>({...a,value:minus(a.value),gradient:a.gradient.map(minus),anchor:minus(a.anchor)});
const sub=(a,b)=>add(a,neg(b));
const mul=(a,b)=>enclosed(I.mul(a.value,b.value),
  components(i=>I.add(I.mul(a.gradient[i],b.value),I.mul(a.value,b.gradient[i]))),
  I.mul(a.anchor,b.anchor),a.reach??b.reach,
  a.curvature*absmax(b.value)+b.curvature*absmax(a.value)+2*maxGradient(a)*maxGradient(b));
const sqrt=a=>{
  const root=I.sqrt(a.value),g=a.gradient.map(v=>I.div(v,I.mul(point(2),root)));
  return enclosed(root,g,I.sqrt(a.anchor),a.reach,(a.curvature+2*Math.max(...g.map(absmax))**2)/(2*root[0]));
};
const div=(a,b)=>{
  const value=I.div(a.value,b.value);
  const g=components(i=>I.div(I.add(a.gradient[i],minus(I.mul(value,b.gradient[i]))),b.value));
  return enclosed(value,g,I.div(a.anchor,b.anchor),a.reach??b.reach,
    (a.curvature+absmax(value)*b.curvature+2*Math.max(...g.map(absmax))*maxGradient(b))/b.value[0]);
};
const vec=p=>p.map(constant),dot=(p,q)=>p.map((v,i)=>mul(v,q[i])).reduce(add);
const sum=(p,q)=>p.map((v,i)=>add(v,q[i])),scale=(p,s)=>p.map(v=>mul(v,s));
const unit=p=>{const l=sqrt(dot(p,p));return p.map(v=>div(v,l));};
const cross=(p,q)=>p.map((_,k)=>{const i=(k+1)%3,j=(k+2)%3;return sub(mul(p[i],q[j]),mul(p[j],q[i]));});
function transmitted(d,n,ratio){
  const c=neg(dot(n,d));
  if(!(c.value[0]>0 && c.value[1]<1))return;
  const eta=constant(ratio),sin2=mul(mul(eta,eta),sub(constant(1),mul(c,c)));
  if(!(sin2.value[1]<1))return;
  return sum(scale(d,eta),scale(n,sub(mul(eta,c),sqrt(sub(constant(1),sin2)))));
}
function sphereRay(origin,ranges,s,through,base,reach){
  // A binary32 direction encodes an oriented line. Restore unit length
  // before using the unit-direction sphere discriminant and Fresnel cosine.
  const launch=ranges.map((value,i)=>({value,gradient:components(j=>i===j?one:zero),anchor:point(base[i]),reach,curvature:0}));
  const d=unit(launch);
  const c=vec(s.c),off=vec(origin).map((x,k)=>sub(x,c[k])),v=cross(off,d);
  const sq=sub(mul(constant(s.r),constant(s.r)),dot(v,v));if(!(sq.value[0]>0))return;
  let p=sum(off,scale(d,sub(neg(dot(off,d)),sqrt(sq)))),n=unit(p);
  if(!through)return {p:sum(c,p),d:sum(d,scale(n,mul(constant(-2),dot(d,n))))};
  const inside=transmitted(d,n,1/s.mat[3]);if(!inside)return;
  p=sum(p,scale(inside,mul(constant(-2),dot(p,inside))));
  n=unit(p).map(neg);
  const out=transmitted(inside,n,s.mat[3]);if(out)return {p:sum(c,p),d:out};
}
const sign=x=>x[0]>0?1:x[1]<0?-1:0;
function gap(ray,shape){
  const k=shape.half.indexOf(Math.max(...shape.half)),u=(k+1)%3,v=(k+2)%3;
  const rel=ray.p.map((x,i)=>sub(x,constant(shape.c[i])));
  const A=vec(shape.v[u]),B=vec(shape.v[v]),x=dot(rel,A),y=dot(rel,B),dx=dot(ray.d,A),dy=dot(ray.d,B);
  const m=sub(mul(x,dy),mul(y,dx)),sx=sign(dx.value),sy=sign(dy.value),sm=sign(m.value);
  if(!sx || !sy || !sm)return;
  const r=-shape.r,a=shape.half[u]-r,b=shape.half[v]-r;
  const g=sub(sub(sub(mul(constant(sm),m),mul(constant(a*sy),dy)),mul(constant(b*sx),dx)),
    mul(constant(r),sqrt(add(mul(dx,dx),mul(dy,dy)))));
  return {g,corner:Number(sm*sy>0)+2*Number(-sm*sx>0)};
}
// The packet carries binary32 geometry. Retain the author's low bits only
// when this is the same primitive under the ordinary packet serialization.
// Standalone packet callers keep their packet's own physical coordinates.
export function bindSilhouetteGeometry(shapes,room){
  if(!room?.roundedBoxes || !room.rectangles)return;
  const matches=(v,packed)=>v.length===packed.length && v.every((x,k)=>Math.fround(x)===packed[k]);
  room.roundedBoxes.forEach((box,i)=>{
    const s=shapes[room.rectangles.length+i];if(!s || !s.r || !matches(box.center,s.c) || Math.fround(box.radius)!==Math.abs(s.r))return;
    if(s.r>0){
      const eta=box.material?.ior;
      if(s.kind===3 && Math.fround(eta)===s.mat[3] && box.halfSize.every(v=>v===box.radius))
        s.silhouetteGeometry={c:[...box.center],r:box.radius,mat:[0,0,0,eta]};
    }else if(matches(box.halfSize,s.half) && box.axes.every((v,k)=>matches(v,s.v[k])))
      s.silhouetteGeometry={c:[...box.center],r:-box.radius,half:[...box.halfSize],v:box.axes.map(a=>[...a])};
  });
}
export function silhouettePredicates(origin,axis,ranges,s,through,groups,shapes,store,work){
  // Evaluate at a representable anchor and bound all derivatives on the
  // enclosing box. The shader verifies membership for its actual inputs.
  const base=axis.map(Math.fround),reach=ranges.map((v,k)=>Math.fround(1.01*Math.max(Math.abs(v[0]-base[k]),Math.abs(v[1]-base[k]))+5e-7));
  if(reach.some(x=>!(x<.002)))return -1;
  const start=performance.now(),origin32=origin.map(Math.fround),domain=base.map((x,k)=>[x-reach[k],x+reach[k]]);
  s=s.silhouetteGeometry??s;
  const rays=[sphereRay(origin32,domain,s,through,base,reach),sphereRay(origin32,base.map(point),s,through,base,null)];
  let address=-1;
  if(rays.every(Boolean)){
    const entries=[];
    for(const g of groups)for(const id of g.ids){
      const shape=shapes[id].silhouetteGeometry??shapes[id];
      const f=gap(rays[0],shape);
      const guard=1e-5*(1+Math.hypot(...shape.c.map((v,k)=>v-origin32[k])));
      if(!f || !f.g.value.every(Number.isFinite) || f.g.value[0]>guard || f.g.value[1]< -guard)continue;
      const anchor=gap(rays[1],shape);if(!anchor || anchor.corner!==f.corner)continue;
      const coeff=[anchor.g.value,...anchor.g.gradient].map(v=>Math.fround(v[0]+width(v)/2));
      const errors=f.g.gradient.map((v,i)=>Math.fround(1.001*Math.max(Math.abs(v[0]-coeff[i+1]),Math.abs(v[1]-coeff[i+1]))+1e-12));
      const err0=Math.fround(width(anchor.g.value)+Math.abs(coeff[0]-anchor.g.value[0])+1e-14);
      const slopes=anchor.g.gradient.map((v,i)=>Math.fround(1.001*Math.max(Math.abs(v[0]-coeff[i+1]),Math.abs(v[1]-coeff[i+1]))+1e-14));
      const curvature=Math.fround(.501*f.g.curvature);
      if(![...coeff,...errors,...slopes,curvature,err0].every(Number.isFinite))continue;
      entries.push([id,f.corner,0,0],coeff,[err0,...errors],[curvature,...slopes]);
    }
    if(entries.length){address=store.intern([[...base,entries.length/4],[...reach,0],...entries]);
      work.silhouettePredicates=(work.silhouettePredicates??0)+entries.length/4;}
  }
  work.silhouetteSetupMs=(work.silhouetteSetupMs??0)+performance.now()-start;
  return address;
}

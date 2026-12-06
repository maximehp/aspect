// Combine fixed physical silhouette arcs on a certified material region.
// Coefficients are Taylor coefficients, obtained from the actual vertices.
// Each scalar coefficient carries an outward roundoff enclosure.
import {along,minus,cross,dot} from './region-geometry.js';

const eps=Number.EPSILON;
const zero=[0,0];
const ball=(v,e=0)=>v===0 && e===0?zero:[v,e];
const add=(a,b)=>a===zero?b:b===zero?a:[a[0]+b[0],a[1]+b[1]+4*eps*(Math.abs(a[0])+Math.abs(b[0])+a[1]+b[1])];
const neg=a=>a===zero?zero:[-a[0],a[1]];
function mul(a,b){
  if(a===zero || b===zero)return zero;
  const v=a[0]*b[0],e=Math.abs(a[0])*b[1]+Math.abs(b[0])*a[1]+a[1]*b[1];
  return [v,e+8*eps*(Math.abs(v)+e)];
}
function inv(a){
  const d=Math.abs(a[0])-a[1];
  if(!(d>0))return [0,Infinity];
  const z=1/a[0];return [z,(Math.abs(z)*a[1]/d+4*eps*Math.abs(z))*(1+8*eps)];
}
function sqrt(a){
  if(!(a[0]>a[1]))return [0,Infinity];
  const z=Math.sqrt(a[0]);
  return [z,(a[1]/z+4*eps*z)*(1+8*eps)];
}
// Bounded real atan2 for the constant term. Reduce to atan(t) at |t|<=.415,
// integrate the alternating geometric series, and enclose the first omitted term.
function angle(y,x){
  if(!(y[0]>y[1]))return ball(0,Infinity);
  const ax=ball(Math.abs(x[0]),x[1]),swap=ax[0]<y[0],z=mul(swap?ax:y,inv(swap?y:ax));
  const t=mul(z,inv(add(ball(1),sqrt(add(ball(1),mul(z,z))))));
  let term=t,out=t;
  const ratio=neg(mul(t,t));
  for(let k=1;k<22;k++){term=mul(term,ratio);out=add(out,mul(term,ball(1/(2*k+1),eps/(2*k+1))));}
  out=ball(out[0],out[1]+(Math.abs(t[0])+t[1])**45/45);
  out=mul(out,ball(2));
  const pi=ball(Math.PI,2*eps*Math.PI);
  if(swap)out=add(mul(pi,ball(.5)),neg(out));
  if(x[0]<0)out=add(pi,neg(out));
  if(Math.abs(x[0])<=x[1])out=ball(out[0],out[1]+2*x[1]/(y[0]-y[1]));
  return out;
}
function algebra(degree){
  const powers=[];
  for(let k=0;k<=degree;k++)for(let y=0;y<=k;y++)powers.push([k-y,y]);
  const product=powers.map(([x,y])=>powers.map(([u,v])=>powers.findIndex(p=>p[0]===x+u && p[1]===y+v)));
  const poly=(v=0)=>powers.map((_,i)=>i?ball(0):ball(v));
  const sum=(a,b)=>a.map((v,i)=>add(v,b[i]));
  const scale=(p,s)=>p.map(v=>mul(v,s));
  function times(a,b){
    const out=poly();
    for(let i=0;i<a.length;i++){
      if(a[i]===zero)continue;
      for(let j=0;j<b.length;j++){
        const k=product[i][j];if(k<0)break;
        if(b[j]!==zero)out[k]=add(out[k],mul(a[i],b[j]));
      }
    }
    return out;
  }
  function binomial(p,exponent,constant){
    const delta=p.slice();delta[0]=ball(0);
    const t=scale(delta,inv(p[0]));
    let power=poly(1),out=poly(1),c=1;
    for(let i=1;i<=degree;i++){
      power=times(power,t);c*=(exponent-i+1)/i;
      out=sum(out,scale(power,ball(c)));
    }
    return scale(out,constant);
  }
  const reciprocal=p=>binomial(p,-1,inv(p[0]));
  const inverseLength=v=>{
    const p=inner(v,v);return binomial(p,-.5,inv(sqrt(p[0])));
  };
  const inner=(a,b)=>sum(sum(times(a[0],b[0]),times(a[1],b[1])),times(a[2],b[2]));
  const determinant=(a,b)=>[0,1,2].map(i=>{
    const j=(i+1)%3,k=(i+2)%3;return sum(times(a[j],b[k]),times(a[k],b[j]).map(neg));
  });
  const withNormal=(a,n)=>a.reduce((s,p,i)=>sum(s,scale(p,ball(n[i]))),poly());

  function angleSeries(y,x){
    const rotate=(a,b)=>sum(scale(x,a),scale(y,b));
    const num=rotate(neg(y[0]),x[0]);num[0]=ball(0);
    const z=times(num,reciprocal(rotate(x[0],y[0])));
    const out=sum(z,scale(times(times(z,z),z),ball(-1/3,eps)));
    const extended=degree===5?sum(out,scale(times(times(times(z,z),times(z,z)),z),ball(.2,eps))):out;
    extended[0]=angle(y[0],x[0]);return extended;
  }
  const vector=p=>p.map(v=>poly(v));
  function direction(point,center,U,V){
    return point.map((v,i)=>{
      const p=poly(v-center[i]);
      p[0]=ball(v-center[i],8*eps*(Math.abs(v)+Math.abs(center[i])+Math.abs(U[i])+Math.abs(V[i])+1));
      p[1]=ball(-U[i],8*eps*(1+Math.abs(U[i])));
      p[2]=ball(-V[i],8*eps*(1+Math.abs(V[i])));
      return p;
    });
  }
  return {degree,powers,poly,sum,scale,times,inner,determinant,vector,angleSeries,withNormal,direction,inverseLength,binomial,reciprocal};
}
const cubic=algebra(3),quintic=algebra(5);
// For a complex displacement z along any real unit vector, the squared
// distance to a fixed point has two roots of modulus d. On |z|=R<d its
// modulus is at least (d-R)^2. Integrating the oriented edge kernel
// n·((A-P)×(B-A))/|A+t(B-A)-P|² over t gives its raw solid-angle arc.
// Cauchy's estimate bounds the tail in every real direction in the box.
function tail(d,numerator,slope,rho,degree,other=d){
  const R=.6*Math.min(d,other),ratio=rho/R;
  if(!(R>0 && ratio<1))return Infinity;
  return (numerator+R*slope)/((d-R)*(other-R))*ratio**(degree+1)/(1-ratio);
}
function coefficients(w,r,arcs,ends){
  const box=r.box,mid=[0,1].map(k=>(box[k]+box[k+2])*.5),half=[0,1].map(k=>(box[k+2]-box[k])*.5);
  if(half.some(h=>h<1e-6))return;
  const axis=[1,3].map(k=>minus(w.receiver.v[k],w.receiver.v[0]));
  const center=along(along(w.receiver.v[0],axis[0],mid[0]),axis[1],mid[1]);
  const [U,V]=axis.map((a,k)=>a.map(x=>x*half[k]));
  // Include the expanded selector bounds used by the contour proof.
  const packedMargin=2e-7*(Math.hypot(...axis[0])+Math.hypot(...axis[1]));
  const rho=(Math.max(Math.hypot(...along(U,V,1)),Math.hypot(...along(U,V,-1)))+packedMargin)*(1+1e-9)+1e-12;
  const n=w.n,C=w.anchor.c,cr=minus(C,center),dC=Math.hypot(...cr);
  const sumAbs=v=>v.reduce((s,x)=>s+Math.abs(x),0);
  const caps=[];
  const geometryScale=Math.max(1,...center.map(Math.abs),...C.map(Math.abs),...arcs.flatMap(s=>[...s.A,...s.B].map(Math.abs)));
  const error=256*eps*geometryScale,normalLength=Math.hypot(...n)*(1+8*eps);
  for(const {A,B} of arcs){
    const E=minus(B,A),a=minus(A,center),l=Math.hypot(...E);
    if(l<=error)return;
    const t=Math.max(0,Math.min(1,-dot(a,E)/dot(E,E)));
    const d=Math.hypot(...along(a,E,t))-error;
    caps.push([d,Math.abs(dot(n,cross(a,E)))+error*normalLength*(l+Math.hypot(...a)+error),(l+error)*normalLength,d,1]);
  }
  for(const {point,m} of ends){
    const v=minus(point,center),e=minus(point,C),l=Math.hypot(...e);
    caps.push([Math.hypot(...v)-error,Math.abs(dot(n,cross(cr,e)))+error*normalLength*(l+dC+error),
      (l+error)*normalLength,dC-error,Math.abs(m)]);
  }
  const tolerance=2*Math.PI*2e-8/Math.max(1,...w.lamp.emission.map(Math.abs));
  const remainder=degree=>caps.reduce((s,[d,num,slope,other,m])=>s+m*tail(d,num,slope,rho+error,degree,other),0);
  const model=remainder(3)<tolerance*.75?cubic:quintic;
  const {degree,powers,poly,sum,scale,times,inner,determinant,vector,angleSeries,withNormal,direction,inverseLength,binomial,reciprocal}=model;
  let bound=remainder(degree);
  if(!(bound<tolerance))return;
  const cache=new Map();
  const ray=p=>{if(!cache.has(p))cache.set(p,direction(p,center,U,V));return cache.get(p);};
  let total=poly();
  for(const {A,B,sign} of arcs){
    const a=ray(A),b=ray(B),edge=vector(minus(B,A));
    edge.forEach((p,i)=>{p[0]=ball(p[0][0],4*eps*(Math.abs(B[i])+Math.abs(A[i])));});
    const normal=determinant(a,edge),norm2=inner(normal,normal);
    const length=binomial(norm2,.5,sqrt(norm2[0]));
    const arc=times(withNormal(normal,n),times(angleSeries(length,inner(a,b)),reciprocal(length)));
    total=sum(total,scale(arc,ball(sign)));
  }
  const c=ray(C),ic=inverseLength(c);
  for(const {point,m} of ends){
    const v=ray(point);
    const value=times(withNormal(determinant(c,v),n),times(ic,inverseLength(v)));
    total=sum(total,scale(value,ball(-m)));
  }
  const coeff=total.map(c=>Math.fround(c[0]));
  const arithmetic=total.reduce((s,c,i)=>s+c[1]+Math.abs(c[0]-coeff[i]),0);
  // UV is shared with the exact contour. Enclose float32 centering,
  // scaling and Horner arithmetic on the selected material rectangle.
  const coordinateError=half.map((h,k)=>4*2**-23*(1+Math.abs(mid[k]))/h);
  const derivative=coeff.reduce((s,c,i)=>s+Math.abs(c)*(powers[i][0]*coordinateError[0]+powers[i][1]*coordinateError[1]),0);
  const growth=(1+Math.max(...coordinateError))**degree;
  bound+=growth*(arithmetic+derivative+40*2**-24*sumAbs(coeff))*(1+1e-8);
  if(!(bound<tolerance))return;
  return {degree,coeff,mid,half,bound:(1+1e-10)*bound/(2*Math.PI)};
}
function active(line,r){
  return line.guards.every(g=>r.guard && g.every((v,k)=>v===r.guard[k]) ||
    g[2]+g[0]*r.box[g[0]>0?0:2]+g[1]*r.box[g[1]>0?1:3]>2.2e-6*g.reduce((n,x)=>n+Math.abs(x),0));
}
function overlaps(a,b){
  if(a.guard && b.guard && a.guard.slice(0,3).every((v,j)=>v===-b.guard[j]))return false;
  return [0,1].every(k=>Math.max(a.box[k],b.box[k])<Math.min(a.box[k+2],b.box[k+2]));
}
export function prepareArcPolynomials(w,points,litPencil){
  if(!w.rules?.length || !points.length)return;
  const candidates=[];
  for(const r of w.rules){
    const arcs=[],ends=new Map(),remaining=[],replaced=[];
    for(const e of r.edges){
      if(!e.arcs?.length || !e.corners || !active(w.lines[e.id],r)){remaining.push(e);continue;}
      const keep=[],remove=[];
      for(const pair of e.arcs){
        const [a,b]=pair.map(id=>e.corners.get(id));
        if(a===undefined || b===undefined || a===b){keep.push(pair);continue;}
        const sign=e.g?-1:1;
        arcs.push({A:points[a],B:points[b],sign,line:e.id});remove.push(pair);
        for(const [id,m] of [[a,-sign],[b,sign]])ends.set(id,(ends.get(id)??0)+m);
      }
      if(keep.length)remaining.push({...e,arcs:keep});
      if(remove.length)replaced.push({...e,arcs:remove});
    }
    // Only nonempty exposed blocker edges qualify. Sealed and unobstructed
    // regions retain their exact source support.
    if(arcs.length>=8)candidates.push({r,arcs,ends:[...ends].filter(([,m])=>m).map(([id,m])=>({point:points[id],m})),remaining,replaced});
  }
  const selected=[];
  for(const c of candidates.sort((a,b)=>b.arcs.length-a.arcs.length || a.r.cost-b.r.cost)){
    if(selected.some(r=>overlaps(r,c.r)))continue;
    const law=coefficients(w,c.r,c.arcs,c.ends);if(!law)continue;
    const lit=litPencil(c.r,c.arcs,law.bound);if(!lit)continue;
    c.r.polynomial={...law,lit,remaining:c.remaining,replaced:c.replaced,arcCount:c.arcs.length,endpointCount:c.ends.length};
    selected.push(c.r);
  }
  // Disjoint approximation domains have an exact collar at their boundary.
  // Exact contour proofs can overlap freely behind this directory.
  w.rules.sort((a,b)=>Number(!!b.polynomial)-Number(!!a.polynomial) || a.cost-b.cost);
}
export function arcPolynomial(law,uv){
  const [x,y]=uv.map((v,k)=>(v-law.mid[k])/law.half[k]),c=law.coeff;
  const low=((c[6]*x+c[3]+c[7]*y)*x+c[1]+(c[4]+c[8]*y)*y)*x+((c[9]*y+c[5])*y+c[2])*y+c[0];
  if(c.length===10)return low;
  const x2=x*x,y2=y*y,x3=x*x2,y3=y*y,x4=x2*x2,y4=y2*y2;
  return low+x4*(c[10]+x*c[15]+y*c[16])+x3*y*(c[11]+y*c[17])+x2*y2*(c[12]+y*c[18])+
    x*y3*(c[13]+y*c[19])+y4*(c[14]+y*c[20]);
}
export function arcWeight(r,uv){
  const t=Math.min(...uv.map((v,k)=>1-Math.abs((v-r.polynomial.mid[k])/r.polynomial.half[k])));
  const g=r.guard,side=g?(g[0]*uv[0]+g[1]*uv[1]+g[2]-g[3])/(32*g[3]):1;
  return Math.max(0,Math.min(1,64*t,side));
}

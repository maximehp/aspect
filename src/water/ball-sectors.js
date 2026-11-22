// Displacement cells bounded by planes through the origin. Radial distance
// separates, and Green's identity on the unit sphere reduces Cartesian
// volume moments to great-circle edge integrals.
import { cross, dot, length, normalise, plus, scale } from './geometry.js';

export function octants() {
  const cells=[];
  for(const x of [-1,1]) for(const y of [-1,1]) for(const z of [-1,1]) {
    const a=[x,0,0], b=[0,y,0], c=[0,0,z];
    cells.push(x*y*z>0 ? [a,b,c] : [a,c,b]);
  }
  return cells;
}

function edgesOf(loop) {
  return loop.map((a,i)=>{
    const b=loop[(i+1)%loop.length], axis=cross(a,b), sine=length(axis);
    if(!(sine>64*Number.EPSILON)) return null;
    const inward=scale(axis,1/sine), tangent=cross(inward,a), cosine=dot(a,b);
    return {a,b,inward,tangent,sine,cosine,angle:Math.atan2(sine,cosine)};
  });
}

export function splitSector(loop,normal) {
  const eps=64*Number.EPSILON*length(normal), sides=[[],[]];
  const sign=x=>x>eps ? 1 : x< -eps ? -1 : 0;
  let hasPositive=false,hasNegative=false;
  for(let i=0;i<loop.length;i++) {
    const a=loop[i], b=loop[(i+1)%loop.length], u=dot(a,normal),v=dot(b,normal);
    const sa=sign(u),sb=sign(v);
    if(sa>0) hasPositive=true;
    if(sa<0) hasNegative=true;
    if(sa<=0) sides[0].push(a);
    if(sa>=0) sides[1].push(a);
    if(sa*sb<0) {
      const cut=normalise(plus(scale(a,Math.abs(v)),b,Math.abs(u)));
      sides[0].push(cut); sides[1].push(cut);
    }
  }
  return hasPositive && hasNegative && sides.every(s=>s.length>=3) ? sides : null;
}

function arcMoment(edge) {
  const {a,tangent,sine,cosine,angle}=edge;
  const trig=new Map(),cache=new Map();
  function integral(m,n) {
    const key=8*m+n;
    if(trig.has(key)) return trig.get(key);
    let value;
    if(n>=2) value=((n-1)*integral(m,n-2)-sine**(n-1)*cosine**(m+1))/(m+n);
    else if(n===1) {
      let sum=1;
      for(let k=0;k<m;k++) sum=1+cosine*sum;
      value=sine*sine/(1+cosine)*sum/(m+1);
    } else if(!m) value=angle;
    else if(m===1) value=sine;
    else value=(sine*cosine**(m-1)+(m-1)*integral(m-2,0))/m;
    trig.set(key,value); return value;
  }
  return p=>{
    const key=p[0]+8*p[1]+64*p[2];
    if(cache.has(key)) return cache.get(key);
    let poly=[1];
    for(let j=0;j<3;j++) for(let k=0;k<p[j];k++) {
      const next=Array(poly.length+1).fill(0);
      poly.forEach((v,i)=>{next[i]+=a[j]*v; next[i+1]+=tangent[j]*v;});
      poly=next;
    }
    const d=poly.length-1, value=poly.reduce((s,c,i)=>s+c*integral(d-i,i),0);
    cache.set(key,value); return value;
  };
}

export function ballSector(loop) {
  const edges=edgesOf(loop);
  if(edges.some(e=>!e)) return null;
  const mid=scale(normalise(loop.reduce((a,b)=>plus(a,b),[0,0,0])),.5);
  function maximum(v) {
    const size=length(v);
    if(edges.every(e=>dot(e.inward,v)>=-64*Number.EPSILON*size)) return size;
    let best=Math.max(0,...loop.map(p=>dot(v,p)));
    for(const {a,b,inward} of edges) {
      const p=plus(v,inward,-dot(v,inward)),tol=64*Number.EPSILON*size;
      if(dot(cross(a,p),inward)>=-tol && dot(cross(p,b),inward)>=-tol) best=Math.max(best,length(p));
    }
    return best;
  }
  function classify(c,eps) {
    const v=c.slice(1);
    if(Math.abs(c[0])<=eps) {
      const values=loop.map(p=>dot(v,p));
      const min=Math.min(...values),max=Math.max(...values);
      if(min>=-eps && max<=eps) return 0;
      if(min>=-eps) return 1;
      if(max<=eps) return -1;
      return {split:v};
    }
    if(c[0]-maximum(scale(v,-1))>=-eps) return 1;
    if(c[0]+maximum(v)<=eps) return -1;
    return null;
  }
  let area=0;
  for(let i=1;i+1<loop.length;i++) {
    const [a,b,c]=[loop[0],loop[i],loop[i+1]];
    area+=2*Math.atan2(dot(a,cross(b,c)),1+dot(a,b)+dot(a,c)+dot(b,c));
  }
  if(!(area>128*Number.EPSILON)) return null;
  const cache=new Map([[0,area]]),arcs=edges.map(arcMoment);
  function sphere(p) {
    const key=p[0]+8*p[1]+64*p[2];
    if(cache.has(key)) return cache.get(key);
    const d=p[0]+p[1]+p[2];
    let value=0;
    for(let i=0;i<3;i++) if(p[i]) {
      const q=[...p]; q[i]--;
      for(const [j,edge] of edges.entries()) value+=p[i]*edge.inward[i]*arcs[j](q);
      if(q[i]) {q[i]--; value+=p[i]*(p[i]-1)*sphere(q);}
    }
    value/=d*(d+1); cache.set(key,value); return value;
  }
  return {mid,classify,moment:p=>sphere(p)/(3+p[0]+p[1]+p[2])};
}

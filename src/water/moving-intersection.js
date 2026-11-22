// Vertices of A ∩ (B-Rz) are affine in z wherever the clipping decisions
// are fixed. Every edge is the intersection of two planes of fixed normal,
// so its direction is constant although its endpoints move. Work on an
// entire displacement box at once and reject an ambiguous decision.
import { cross, dot, length, normalise, plus, scale, sub } from './geometry.js';
import { axes, coordinate } from './volume-moments.js';

const zero=()=>[0,0,0];
const monomial=[0,1,8,64];
const diff=(a,b)=>a.map((v,i)=>sub(v,b[i]));

function clipFamily(block,planes,radius,mid,half,sector) {
  const frame=block.A, factor=radius/frame.length, unique=new Map();
  let nextId=0;
  function vertex(coeff) {
    const p=mid.reduce((s,x,i)=>plus(s,coeff[i+1],x),coeff[0]);
    return {id:nextId++,coeff,p};
  }
  let faces=block.a.polygons.map(poly=>poly.map(p=>{
    const key=p.join(',');
    if(!unique.has(key)) unique.set(key,vertex([scale(sub(p,frame.center),1/frame.length),zero(),zero(),zero()]));
    return unique.get(key);
  }));
  for(const {point,normal} of planes) {
    const origin=scale(sub(point,frame.center),1/frame.length);
    const info=new Map();
    let inside=false,outside=false;
    for(const a of new Set(faces.flat())) {
      const c=[dot(sub(a.coeff[0],origin),normal),...a.coeff.slice(1).map((v,i)=>dot(v,normal)+factor*normal[i])];
      const center=c[0]+dot(c.slice(1),mid), extent=sector ? length(c.slice(1)) : dot(c.slice(1).map(Math.abs),half);
      const eps=48*Number.EPSILON*(length(a.p)+length(origin)+factor+extent);
      let side;
      if(sector) {
        side=sector.classify(c,eps);
        if(typeof side!=='number') return side;
      } else if(Math.abs(center)+extent<=eps) side=0;
      else if(center-extent>=-eps) side=1;
      else if(center+extent<=eps) side=-1;
      else return null;
      if(side<0) inside=true;
      if(side>0) outside=true;
      info.set(a,{side,c});
    }
    if(!outside) continue;
    if(!inside) return [];
    const cap=new Set(), crossings=new Map();
    function crossing(a,b) {
      if(a.id>b.id) [a,b]=[b,a];
      const key=a.id+','+b.id;
      if(!crossings.has(key)) {
        const direction=sub(b.p,a.p), divisor=dot(normal,direction);
        if(Math.abs(divisor)<=64*Number.EPSILON*length(direction)) return null;
        const c=info.get(a).c;
        crossings.set(key,vertex(a.coeff.map((v,k)=>plus(v,direction,-c[k]/divisor))));
      }
      return crossings.get(key);
    }
    const kept=[];
    for(const face of faces) {
      const loop=[];
      for(let i=0;i<face.length;i++) {
        const a=face[i],b=face[(i+1)%face.length], sa=info.get(a).side,sb=info.get(b).side;
        if(sa<=0) loop.push(a);
        if(!sa) cap.add(a);
        if(sa*sb<0) {
          const cut=crossing(a,b);
          if(!cut) return null;
          loop.push(cut); cap.add(cut);
        }
      }
      if(loop.length>=3) kept.push(loop);
    }
    if(cap.size<3) return null;
    const ring=[...cap],center=scale(ring.reduce((s,a)=>plus(s,a.p),zero()),1/ring.length);
    const axis=axes.reduce((a,b)=>Math.abs(dot(a,normal))<Math.abs(dot(b,normal)) ? a : b);
    const u=normalise(cross(axis,normal)),v=cross(normal,u);
    const angle=a=>Math.atan2(dot(sub(a.p,center),v),dot(sub(a.p,center),u));
    ring.sort((a,b)=>angle(a)-angle(b)); kept.push(ring);
    faces=kept;
  }
  return faces;
}

function product(a,b) {
  const c=new Map();
  for(const [i,x] of a) for(const [j,y] of b) if(x && y) c.set(i+j,(c.get(i+j) ?? 0)+x*y);
  return c;
}
function accumulate(out,p,multiplier=1) {
  for(const [k,x] of p) if(x) out.set(k,(out.get(k) ?? 0)+multiplier*x);
}
function component(coeff,i) {
  return coeff.flatMap((v,k)=>v[i] ? [[monomial[k],v[i]]] : []);
}

export function movingFamily(region,lo,hi,sector) {
  const mid=sector ? sector.mid : lo.map((v,i)=>(v+hi[i])/2);
  const half=sector ? null : hi.map((v,i)=>(v-lo[i])/2);
  return clipFamily(region.block,region.planes,region.radius,mid,half,sector);
}

export function familyMoments(block,faces) {
  const moments=Array.from({length:51},()=>new Map());
  if(!faces.length) return moments;
  const origin=faces[0][0];
  const world=block.A.length**3/6;
  for(const loop of faces) for(let j=1;j+1<loop.length;j++) {
    const corners=[origin,loop[0],loop[j],loop[j+1]];
    if(new Set(corners).size<4) continue;
    const [a,b,c]=corners.slice(1).map(p=>diff(p.coeff,origin.coeff));
    const vol=new Map();
    for(let i=0;i<3;i++) {
      const k=(i+1)%3,l=(i+2)%3,minor=product(component(b,k),component(c,l));
      accumulate(minor,product(component(b,l),component(c,k)),-1);
      accumulate(vol,product(component(a,i),minor),world);
    }
    accumulate(moments[0],vol);
    // If both endpoints use the same affine field, its extension depends
    // only on displacement and the actual overlap volume suffices.
    if(block.A===block.B && !block.probe) continue;
    const sums=axes.map(()=>new Map());
    const values=corners.map(p=>axes.map((_,i)=>component(p.coeff,i)));
    for(let i=0;i<3;i++) {
      for(const v of values) accumulate(sums[i],v[i]);
      accumulate(moments[coordinate[i]],product(vol,sums[i]),.25);
      for(let k=0;k<=i;k++) {
        const second=product(sums[i],sums[k]);
        for(const v of values) accumulate(second,product(v[i],v[k]));
        accumulate(moments[coordinate[i]+coordinate[k]],product(vol,second),.05);
      }
    }
  }
  return moments;
}

// The reference sections are translating parallelograms. At separation r,
// every point of a surviving chord must lie in the intervening sections.
// In each transverse coordinate the admissible starting interval has length
// one minus the range of a scalar cubic on that chord.
import { cross, dot, length, normalise, plus, scale, sub } from './geometry.js';
import { convexSupport } from './volume-support.js';
import { volumeEdges } from './volume-touch.js';
import { gauss } from './ball-sections.js';

const lerp=(a,b,t)=>plus(a,sub(b,a),t);
export function blossom(c,a,b,d) {
  const x=lerp(c[0],c[1],a),y=lerp(c[1],c[2],a),z=lerp(c[2],c[3],a);
  return lerp(lerp(x,y,b),lerp(y,z,b),d);
}
export function restrict(c,a,b) {
  return [blossom(c,a,a,a),blossom(c,a,a,b),blossom(c,a,b,b),blossom(c,b,b,b)];
}

export function cubicAt(c,t) {
  const s=1-t;
  return c[0].map((x,i)=>s*s*(s*x+3*t*c[1][i])+t*t*(3*s*c[2][i]+t*c[3][i]));
}

export function chartPrism(record) {
  const {s,owner}=record,n=normalise(s.coordinate);
  const shape=convexSupport(owner.shapes);
  if(!shape) return null;
  const eps=shape.tolerance,verts=shape.vertices;
  const distances=verts.map(p=>dot(n,sub(p,owner.center)));
  const lo=Math.min(...distances),hi=Math.max(...distances),height=hi-lo;
  const base=shape.hull.find(f=>f.points.length===4 && f.points.every(p=>Math.abs(dot(n,sub(p,owner.center))-lo)<=eps));
  if(!base || verts.length!==8 || height<=4*eps) return null;
  const [a,b,c,d]=base.points,U=sub(b,a),V=sub(d,a);
  if(length(sub(sub(c,d),U))>4*eps) return null;
  const bottom=plus(plus(a,U,.5),V,.5);
  const top=verts.filter((_,i)=>hi-distances[i]<=eps);
  if(top.length!==4) return null;
  const W=top.reduce((x,p)=>plus(x,sub(p,bottom),.25),[0,0,0]);
  if(base.points.some(p=>!top.some(q=>length(sub(sub(q,p),W))<=4*eps))) return null;
  const area=dot(U,cross(V,n));
  if(!area || Math.abs(Math.abs(area)*height-owner.volume)>4096*Number.EPSILON*owner.volume) return null;
  const dual=[scale(cross(V,n),1/area),scale(cross(n,U),1/area)];
  const e=normalise(U),f=cross(n,e);
  const t0=dot(s.coordinate,sub(bottom,s.origin)),dt=dot(s.coordinate,W);
  // Convert the displacement to powers in the actual occupied depth.
  const powers=dual.map(v=>{
    const [a,b,c,d]=s.displacement.map(x=>dot(v,x));
    const p=3*(b-a),q=3*((c-b)-(b-a)),r=(d-c)-2*(c-b)+(b-a);
    return [dot(v,W)+dt*(p+2*q*t0+3*r*t0*t0),dt**2*(q+3*r*t0),dt**3*r];
  });
  return {shape,U,V,W,n,e,f,dual,height,area:Math.abs(area),bottom,t0,dt,powers};
}

// Extrema of b*l + c*l² + d*l³ over [0,1], including both ends.
function stationaryPoints(b,c,d,visit) {
  const extremum=x=>{ if(x>0 && x<1) visit(x); };
  if(!d) { if(c) extremum(-b/(2*c)); }
  else {
    const disc=c*c-3*d*b;
    if(disc>=0) {
      const q=-c-(c>=0 ? 1 : -1)*Math.sqrt(disc);
      if(q) { extremum(q/(3*d)); extremum(b/q); }
    }
  }
}

function polynomialRange(b,c,d) {
  let lo=Math.min(0,b+c+d),hi=Math.max(0,b+c+d);
  stationaryPoints(b,c,d,x=>{ const v=x*(b+x*(c+x*d)); lo=Math.min(lo,v); hi=Math.max(hi,v); });
  return [lo,hi];
}

export function cubicExtrema([a,b,c,d]) {
  const points=[{t:0,value:a},{t:1,value:d}];
  stationaryPoints(3*(b-a),3*((c-b)-(b-a)),(d-c)-2*(c-b)+(b-a),t=>{
    const u=1-t;
    points.push({t,value:u*u*(u*a+3*t*b)+t*t*(3*u*c+t*d)});
  });
  return points;
}

export function chordWidth(b,c,d) {
  const [lo,hi]=polynomialRange(b,c,d);
  return Math.max(0,1-(hi-lo));
}

// At each material depth, extrema of a linear observation lie on the
// boundary edges of the reference polyhedron's planar section. Along
// those edges the observation after the displacement is a scalar cubic.
export function chartBox(shape,s) {
  const lo=[Infinity,Infinity,Infinity],hi=lo.map(v=>-v);
  const power=lo.map((_,i)=>{
    const [a,b,c,d]=s.displacement.map(v=>v[i]);
    return [3*(b-a),3*((c-b)-(b-a)),(d-c)-2*(c-b)+(b-a)];
  });
  for(const [a,edge] of volumeEdges(shape)) {
    const t=dot(s.coordinate,sub(a,s.origin)),span=dot(s.coordinate,edge),start=plus(a,cubicAt(s.displacement,t));
    for(let i=0;i<3;i++) {
      const [b,c,d]=chordPolynomial(power[i],t,span),[min,max]=polynomialRange(edge[i]+b,c,d);
      lo[i]=Math.min(lo[i],start[i]+min); hi[i]=Math.max(hi[i],start[i]+max);
    }
  }
  const scale=Math.max(...s.displacement.map(length),...lo.map(Math.abs),...hi.map(Math.abs));
  return {lo,hi,eps:shape.tolerance+128*Number.EPSILON*scale};
}

function chordPolynomial([p,q,r],start,span) {
  return [span*(p+start*(2*q+3*r*start)),span*span*(q+3*r*start),span**3*r];
}

export function chartMetric(frame,s,radius,order,extension,size) {
  const {n,e,f,dual,height,area,t0,dt,powers}=frame;
  const gram=Array.from({length:size},()=>new Float64Array(size));
  const angle=Math.asin(Math.min(1,height/radius)),rule=gauss(order);
  // The half ball counts unordered endpoint pairs once. Use elevation for
  // its normal coordinate to remove the polar square-root endpoint.
  const directions=[];
  for(let quadrant=0;quadrant<4;quadrant++) for(const [v,w] of rule) {
    const phi=Math.PI*(quadrant+v)/2;
    const dir=plus(scale(e,Math.cos(phi)),f,Math.sin(phi));
    directions.push({dir,x:dot(dual[0],dir),y:dot(dual[1],dir),weight:w*Math.PI/2});
  }
  const row=new Float64Array(size);
  for(const [z,wz] of rule) {
    const gamma=z*angle,depth=radius*Math.sin(gamma),disk=radius*Math.cos(gamma),span=depth/height;
    const normal=scale(n,depth),w0=wz*angle*disk**3*(1-span)*height*area;
    for(const [u,wu] of rule) {
      const t=u*(1-span),a=chordPolynomial(powers[0],t,span),b=chordPolynomial(powers[1],t,span);
      const jump=sub(cubicAt(s.velocity,t0+dt*(t+span)),cubicAt(s.velocity,t0+dt*t));
      for(const {dir,x,y,weight} of directions) for(const [v,wv] of rule) {
        const l=disk*v,wx=chordWidth(a[0]-l*x,a[1],a[2]),wy=chordWidth(b[0]-l*y,b[1],b[2]);
        const w=w0*wu*weight*wv*v*wx*wy;
        if(!w) continue;
        extension(plus(normal,dir,l),jump,row);
        for(let i=0;i<size;i++) {
          const wi=w*row[i];
          for(let j=0;j<=i;j++) gram[i][j]+=wi*row[j];
        }
      }
    }
  }
  for(let i=0;i<size;i++) for(let j=0;j<i;j++) gram[j][i]=gram[i][j];
  return gram;
}

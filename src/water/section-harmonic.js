// A single-valued harmonic velocity potential is determined by its trace.
// A compressive material seam can disappear if both incident potentials
// can be given matching traces there. Pressure subtracts the same trace
// from either side, and the normal projection equates their normal speeds.
import { cross2, dot2, plus2, sub2 } from './section-boundary.js';
import { solve } from './section-linear.js';

const magnitude = v => Math.hypot(v[0],v[1]);

export function joinedPotential(components,velocity,active,panelLength) {
  const origin=components[0].outline[0].a;
  const byId=new Map(components.map(c=>[c.id,c]));
  const offsets=new Map([[components[0],0]]);
  const queue=[components[0]], exterior=new Map();
  for(const cell of queue) {
    const v=velocity(cell);
    for(const p of cell.panels) if(p.body || (p.twin && !active[p.index])) return null;
    for(const e of cell.outline) {
      const neighbor=byId.get(e.neighbor);
      if(!neighbor) {
        if(exterior.has(e.a)) return null;
        exterior.set(e.a,{...e,cell});
        continue;
      }
      const d=sub2(v,velocity(neighbor)), edge=sub2(e.b,e.a);
      const disagreement=dot2(d,edge);
      const dotScale=Math.abs(d[0]*edge[0])+Math.abs(d[1]*edge[1]);
      if(Math.abs(disagreement)>32*Number.EPSILON*dotScale) return null;
      const delta=dot2(d,sub2(e.a,origin)), expected=offsets.get(cell)+delta;
      if(!offsets.has(neighbor)) {
        offsets.set(neighbor,expected);
        queue.push(neighbor);
      } else {
        const scale=Math.abs(delta)+Math.abs(offsets.get(cell))+Math.abs(offsets.get(neighbor));
        if(Math.abs(offsets.get(neighbor)-expected)>64*components.length*Number.EPSILON*scale) return null;
      }
    }
  }
  if(queue.length!==components.length || !exterior.size) return null;
  const start=[...exterior.keys()].reduce((a,b)=>b[0]<a[0] || (b[0]===a[0] && b[1]<a[1]) ? b : a);
  const points=[], potential=[];
  let current=start;
  do {
    const e=exterior.get(current);
    if(!e) return null;
    exterior.delete(current);
    const d=sub2(e.b,e.a), count=Math.ceil(magnitude(d)/panelLength);
    for(let i=0;i<count;i++) {
      const p=plus2(e.a,d,i/count);
      points.push(p);
      potential.push(dot2(velocity(e.cell),sub2(p,origin))+offsets.get(e.cell));
    }
    current=e.b;
  } while(current!==start);
  if(exterior.size) return null; // A hole or another free boundary needs its own trace.
  return {points,potential};
}

// Mean velocity follows from integrating grad(phi) by parts. The boundary
// trace is linear along each directed edge of the material polygon.
export function surfaceMoments(points,potential) {
  const origin=points[0], gauge=potential[0];
  let twiceArea=0, weighted=[0,0], momentum=[0,0];
  for(let i=0;i<points.length;i++) {
    const j=(i+1)%points.length, a=sub2(points[i],origin), b=sub2(points[j],origin);
    const cross=cross2(a,b), e=sub2(b,a);
    weighted=plus2(weighted,plus2(a,b),cross);
    twiceArea+=cross;
    const f=((potential[i]-gauge)+(potential[j]-gauge))/2;
    momentum=plus2(momentum,[e[1],-e[0]],f);
  }
  if(!(twiceArea>0 && Number.isFinite(twiceArea))) throw RangeError('The free boundary must enclose positive oriented area.');
  return {area:twiceArea/2,center:plus2(origin,weighted,1/(3*twiceArea)),mean:momentum.map(x=>2*x/twiceArea)};
}

// Nine Gauss–Legendre nodes integrate polynomials through degree seventeen.
// On a straight edge H_j times the normal derivative of H_k has degree
// at most j+k-1. The supported harmonic orders therefore need no volume mesh.
const quadrature=[[.5,.3302393550012598/2]];
for(const [node,weight] of [[.3242534234038089,.3123470770400029],[.6133714327005904,.2606106964029354],
  [.8360311073266358,.1806481606948574],[.9681602395076261,.0812743883615744]]) {
  for(const sign of [-1,1]) quadrature.push([(1+sign*node)/2,weight/2]);
}

export function harmonicField(points,potential,order) {
  if(!Number.isInteger(order) || order<1 || order>8) throw RangeError('Harmonic order must be an integer from one to eight.');
  const {center,mean,area}=surfaceMoments(points,potential);
  const length=points.reduce((l,p)=>Math.max(l,magnitude(sub2(p,center))),0);
  const f=potential.map((v,i)=>v-potential[0]-dot2(mean,sub2(points[i],points[0])));
  if(f.every(v=>v===0)) {
    const at=p=>({velocity:[...mean],potential:dot2(mean,sub2(p,center)),stream:cross2(mean,sub2(p,center))});
    return {at,mean,area,quality:()=>({traceRms:0,velocityRmsBound:0})};
  }
  const n=2*order, rows=Array.from({length:n},()=>new Float64Array(n)), rhs=new Float64Array(n);
  function basis(p) {
    const x=(p[0]-center[0])/length, y=(p[1]-center[1])/length;
    const value=[], derivative=[], conjugate=[];
    let re=1, im=0;
    for(let k=1;k<=order;k++) {
      derivative.push([k*re,-k*im],[k*im,k*re]);
      [re,im]=[re*x-im*y,re*y+im*x];
      value.push(length*re,length*im);
      conjugate.push(length*im,-length*re);
    }
    return {value,derivative,conjugate};
  }
  for(let i=0;i<points.length;i++) {
    const j=(i+1)%points.length, edge=sub2(points[j],points[i]), normal=[edge[1],-edge[0]];
    for(const [t,w] of quadrature) {
      const {value,derivative}=basis(plus2(points[i],edge,t));
      const trace=f[i]+t*(f[j]-f[i]);
      for(let a=0;a<n;a++) {
        const factor=w*dot2(derivative[a],normal);
        rhs[a]+=factor*trace;
        for(let b=0;b<n;b++) rows[a][b]+=factor*value[b];
      }
    }
  }
  const coefficients=rhs.every(x=>x===0) ? new Float64Array(n) : solve(rows,rhs);
  function at(p) {
    const {value,derivative,conjugate}=basis(p), r=sub2(p,center);
    let velocity=[...mean], psi=dot2(mean,r), stream=cross2(mean,r);
    for(let i=0;i<n;i++) {
      velocity=plus2(velocity,derivative[i],coefficients[i]);
      psi+=value[i]*coefficients[i];
      stream+=conjugate[i]*coefficients[i];
    }
    return {velocity,potential:psi,stream};
  }
  // An observable of representation loss. Measure the squared trace error
  // on whole edges, with the arbitrary constant removed. This measures
  // potential error on the boundary, not a bound on pointwise speed.
  function quality() {
    let perimeter=0, first=0, second=0, liftEnergy=0;
    let fan=true;
    const gauge=at(points[0]).potential-potential[0];
    for(let i=0;i<points.length;i++) {
      const j=(i+1)%points.length, edge=sub2(points[j],points[i]), l=magnitude(edge);
      const radial=sub2(points[i],center), det=cross2(radial,edge);
      if(!(det>0)) fan=false;
      perimeter+=l;
      for(const [t,weight] of quadrature) {
        const w=l*weight;
        const field=at(plus2(points[i],edge,t));
        const slope=potential[j]-potential[i];
        const residual=field.potential-(potential[i]+t*slope)-gauge;
        first+=w*residual;
        second+=w*residual*residual;
        // Extend the edge residual to the fan triangle as s*residual(t),
        // with s running from the center to the edge. Its radial and edge
        // derivatives determine its gradient. The harmonic error minimizes
        // Dirichlet energy among all extensions with this same boundary.
        if(fan) {
          const z=plus2(radial,edge,t), derivative=dot2(field.velocity,edge)-slope;
          const gx=edge[1]*residual-z[1]*derivative, gy=z[0]*derivative-edge[0]*residual;
          liftEnergy+=weight*(gx*gx+gy*gy)/(2*det);
        }
      }
    }
    return {traceRms:Math.sqrt(Math.max(0,second/perimeter-(first/perimeter)**2)),
      velocityRmsBound:fan ? Math.sqrt(liftEnergy/area) : null};
  }
  return {at,mean,area,quality};
}

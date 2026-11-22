// For a displacement Rz the admissible first endpoints form A ∩ (B-Rz).
// Across a box of z values, shifting B's half-spaces by their extremal
// offsets encloses every such fiber between two ordinary convex polyhedra.
import { clipHull, cross, dot, length, normalise, scale, sub } from './geometry.js';
import { axes, coordinate } from './volume-moments.js';
import { ballMomentCache, cartesianMoments } from './ball-moments.js';
import { displacementForms, momentMetric } from './volume-displacement.js';
import { familyMoments, movingFamily } from './moving-intersection.js';
import { ballSector, octants, splitSector } from './ball-sectors.js';
import { factorSystem } from './section-linear.js';

const digits=i=>[i%5,Math.floor(i/5)%5,Math.floor(i/25)];

function secondMoments(polygons,owner) {
  const result=new Float64Array(51);
  if(!polygons.length) return result;
  const o=polygons[0][0], start=scale(sub(o,owner.center),1/owner.length);
  for(const face of polygons) for(let i=1;i+1<face.length;i++) {
    const p=[face[0],face[i],face[i+1]], d=p.map(v=>sub(v,o));
    const volume=dot(d[0],cross(d[1],d[2]))/6;
    if(!(volume>0)) continue;
    const v=[start,...p.map(q=>scale(sub(q,owner.center),1/owner.length))];
    const sum=axes.map((_,j)=>v.reduce((s,r)=>s+r[j],0));
    result[0]+=volume;
    for(let j=0;j<3;j++) {
      result[coordinate[j]]+=volume*sum[j]/4;
      for(let k=0;k<=j;k++) result[coordinate[j]+coordinate[k]]+=volume*
        (sum[j]*sum[k]+v.reduce((s,r)=>s+r[j]*r[k],0))/20;
    }
  }
  return result;
}

function planes(block) {
  return block.polygons.flatMap(p=>{
    const normal=[0,0,0];
    for(let i=1;i+1<p.length;i++) {
      const a=cross(sub(p[i],p[0]),sub(p[i+1],p[0]));
      for(let j=0;j<3;j++) normal[j]+=a[j];
    }
    return length(normal) ? [{point:p[0],normal:normalise(normal)}] : [];
  });
}

export function displacementDomain(block,radius) {
  const {a,b,A,B}=block;
  const lo=a.max.map((v,i)=>Math.max(-1,(b.min[i]-v)/radius));
  const hi=a.min.map((v,i)=>Math.min(1,(b.max[i]-v)/radius));
  // Rewrite the right endpoint coordinate Y in terms of X and z. The
  // extension still contains at most one endpoint coordinate before squaring.
  const diff=sub(A.center,B.center);
  const forms=displacementForms(A,B,axes,radius,block.probe).map(form=>{
    const terms=new Map();
    const add=(x,z,v)=>{const k=x+125*z; terms.set(k,(terms.get(k) ?? 0)+v);};
    for(const [k,v] of form) {
      const x=k%125,y=Math.floor(k/125)%125,z=Math.floor(k/15625);
      if(!y) add(x,z,v);
      else {
        const i=coordinate.indexOf(y);
        add(x,z,v*diff[i]/B.length);
        add(x+coordinate[i],z,v*A.length/B.length);
        add(x,z+coordinate[i],v*radius/B.length);
      }
    }
    return [...terms].filter(([,v])=>v!==0);
  });
  return {block,radius,lo,hi,forms,planes:planes(b),ball:ballMomentCache()};
}

function tracePolynomial(region) {
  if(region.trace!==undefined) return region.trace;
  const {block,forms}=region,{A,B}=block;
  // The trace of M^-1 times the missing mobile metric bounds its largest
  // generalized eigenvalue. The polynomial is common to every subcell.
  const trace=new Map();
  for(const owner of new Set([A,B])) if(owner.free) {
    if(!owner.inverseInertia) {
      try {
        const solve=factorSystem(owner.inertia);
        owner.inverseInertia=owner.modes.map((_,i)=>solve(owner.modes.map((__,j)=>Number(i===j))));
      } catch(error) {
        if(!(error instanceof RangeError)) throw error;
        region.trace=null;
        return null;
      }
    }
    const offset=block.forms.findIndex(f=>f.column===owner.offset);
    for(let i=0;i<owner.modes.length;i++) for(let j=0;j<=i;j++) {
      const weight=owner.inverseInertia[i][j]*(i===j ? 1 : 2);
      if(weight) for(const [u,c] of forms[offset+i]) for(const [v,d] of forms[offset+j])
        trace.set(u+v,(trace.get(u+v) ?? 0)+weight*c*d);
    }
  }
  region.trace=trace;
  return trace;
}

function offsetBounds(n,lo,hi) {
  function support(sign) {
    const v=n.map(x=>sign*x);
    const clamp=(x,i)=>Math.max(lo[i],Math.min(hi[i],x));
    const far=v.map((x,i)=>x===0 ? clamp(0,i) : x>0 ? hi[i] : lo[i]);
    if(length(far)<=1) return dot(v,far);
    // z_i=clamp(lambda*v_i) maximizes v·z-|z|²/(2 lambda).
    // Any positive lambda supplies a dual upper bound. Choose the one
    // giving unit length on a piece of this scalar, piecewise quadratic.
    const cuts=[0,...v.flatMap((x,i)=>x ? [lo[i]/x,hi[i]/x].filter(t=>t>0) : []).sort((a,b)=>a-b),Infinity];
    for(let j=1;j<cuts.length;j++) {
      const t=Number.isFinite(cuts[j]) ? (cuts[j-1]+cuts[j])/2 : cuts[j-1]+1;
      let constant=0,square=0;
      for(let i=0;i<3;i++) {
        const value=v[i]*t;
        if(value<lo[i] || value>hi[i]) constant+=clamp(value,i)**2;
        else square+=v[i]**2;
      }
      if(!square || constant>=1) continue;
      const lambda=Math.sqrt((1-constant)/square);
      if(lambda<cuts[j-1] || lambda>cuts[j]) continue;
      const z=v.map((x,i)=>clamp(lambda*x,i));
      return Math.min(1,dot(v,far),dot(v,z)+(1-dot(z,z))/(2*lambda));
    }
    return Math.min(1,dot(v,far));
  }
  return [-support(-1),support(1)];
}

function integratedFamily(region,polynomial,ball,previous) {
  const factor=region.block.weight*region.radius**3, integrals=new Map();
  return momentMetric(region.forms,key=>{
    if(integrals.has(key)) return integrals.get(key);
    const x=key%125,p=digits(Math.floor(key/125));
    let sum=0;
    for(const [m,c] of polynomial[x]) {
      const k=[m%8,Math.floor(m/8)%8,Math.floor(m/64)];
      sum+=c*ball(p.map((v,i)=>v+k[i]));
    }
    const value=factor*(sum-(previous ? previous[x]*ball(p) : 0));
    integrals.set(key,value);
    return value;
  });
}

// If every change of clipping incidence within the interaction ball is
// angular, the only cuts needed are planes through its center. A nonzero
// offset or unresolved narrow cone leaves the bounded Cartesian refinement.
export function sectorMetric(region) {
  const queue=octants(), cells=[];
  for(let i=0;i<queue.length;i++) {
    const sector=ballSector(queue[i]);
    if(!sector) return null;
    const faces=movingFamily(region,null,null,sector);
    if(!faces) return null;
    if(faces.split) {
      if(queue.length>=192) return null;
      const sides=splitSector(queue[i],faces.split);
      if(!sides) return null;
      queue.push(...sides);
    } else cells.push({faces,sector});
  }
  const sum=region.forms.map(()=>new Float64Array(region.forms.length));
  for(const {faces,sector} of cells) {
    const metric=integratedFamily(region,familyMoments(region.block,faces),sector.moment);
    metric.forEach((row,i)=>row.forEach((v,j)=>{sum[i][j]+=v;}));
  }
  return {metric:sum,sectors:cells.length};
}

export function measureFiber(region,lo,hi,previous) {
  const {block,radius,forms}=region;
  if(lo.some((v,i)=>v>=hi[i]) || Math.hypot(...lo.map((v,i)=>Math.max(0,v,-hi[i])))>=1) return null;
  let outer=block.a.polygons,inner=outer;
  for(const {point,normal} of region.planes) {
    const [min,max]=offsetBounds(normal,lo,hi);
    const cut=(poly,offset)=>clipHull(poly,{points:[point.map((v,i)=>v-radius*offset*normal[i])],normal},0);
    const oldOuter=outer;
    outer=cut(oldOuter,min);
    if(!outer.length) return null;
    if(inner.length) inner=oldOuter===inner && max===min ? outer : cut(inner,max);
  }
  const clipped=region.ball(lo,hi), uncertainBall=clipped.illConditioned;
  const ball=uncertainBall ? cartesianMoments(lo,hi) : clipped, angular=new Map();
  function angularMoment(key) {
    if(!angular.has(key)) angular.set(key,block.weight*radius**3*ball(digits(key)));
    return angular.get(key);
  }
  if(!uncertainBall && outer!==inner) {
    const faces=movingFamily(region,lo,hi);
    if(faces) return {delta:integratedFamily(region,familyMoments(block,faces),ball,previous),partial:false};
  }
  const low=uncertainBall ? (previous ?? new Float64Array(51))
    : inner===block.a.polygons ? block.a.moments : secondMoments(inner,block.A);
  const partial=uncertainBall || outer!==inner;
  const high=!partial ? low : outer===block.a.polygons ? block.a.moments : secondMoments(outer,block.A);
  // Parent lower fibers already appear in the assembled metric. On each
  // child only the additional guaranteed shell is new.
  const delta=low[0] && (!previous || low!==previous) ? momentMetric(forms,k=>
    angularMoment(Math.floor(k/125))*(low[k%125]-(previous?.[k%125] ?? 0))) : null;
  function remainder(motion) {
    const terms=new Map();
    forms.forEach((form,i)=>{
      const q=motion[block.forms[i].column];
      if(q) for(const [k,c] of form) terms.set(k,(terms.get(k) ?? 0)+q*c);
    });
    const present=[...terms].filter(([,c])=>c!==0);
    let energy=0,magnitude=0;
    for(const [k,c] of present) for(const [j,d] of present) {
      const key=k+j,x=key%125, weight=c*d*angularMoment(Math.floor(key/125));
      energy+=weight*(high[x]-low[x]);
      magnitude+=Math.abs(weight)*(Math.abs(high[x])+Math.abs(low[x]));
    }
    return Math.max(0,energy)+magnitude*Number.EPSILON*(2+present.length**2);
  }
  let massTrace=0,scaleTrace=0;
  const trace=partial && tracePolynomial(region);
  if(trace) for(const [key,c] of trace) {
    const weight=c*angularMoment(Math.floor(key/125)), x=key%125;
    massTrace+=weight*(high[x]-low[x]);
    scaleTrace+=Math.abs(weight)*(Math.abs(high[x])+Math.abs(low[x]));
  }
  massTrace=trace ? Math.max(0,massTrace)+scaleTrace*Number.EPSILON*(2+trace.size) : Infinity;
  return {delta,partial,region,lo,hi,low,remainder,massTrace};
}

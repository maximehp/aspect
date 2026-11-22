// For an affine velocity difference on one carrier, each component is
// c·v with v=(1,x,y,z) in carrier coordinates. Its mean square is cᵀGc.
// Cauchy-Schwarz gives |du(p)|² <= (vᵀG⁻¹v) times the vector mean square.
import { contains, scale, sub } from './geometry.js';
import { coordinate } from './volume-moments.js';
import { factorSystem } from './section-linear.js';

const inverseMoments=new WeakMap();
function pointMetric(o) {
  if(inverseMoments.has(o)) return inverseMoments.get(o);
  const monomials=[0,...coordinate],gram=monomials.map(i=>monomials.map(j=>
    o.blocks.reduce((s,b)=>s+b.moments[i+j],0)*o.density/o.mass));
  let metric;
  try {
    const solve=factorSystem(gram);
    const columns=gram.map((_,i)=>solve(gram.map((__,j)=>Number(i===j))));
    let residual=0,norm=0;
    for(const [i,row] of gram.entries()) {
      let sum=0;
      for(const [j,col] of columns.entries()) {
        let v=Number(i===j),size=v;
        row.forEach((x,k)=>{ const term=x*col[k]; v-=term; size+=Math.abs(term); });
        sum+=Math.abs(v)+16*Number.EPSILON*size;
      }
      residual=Math.max(residual,sum);
      norm=Math.max(norm,columns.reduce((s,c)=>s+Math.abs(c[i]),0));
    }
    if(residual<1) metric={columns,error:norm*(residual/(1-residual)+32*Number.EPSILON)};
  } catch(error) { if(!(error instanceof RangeError)) throw error; }
  inverseMoments.set(o,metric);
  return metric;
}

function amplification(o,point) {
  const metric=pointMetric(o);
  if(!metric) return Infinity;
  const v=[1,...scale(sub(point,o.center),1/o.length)];
  const value=metric.columns.reduce((s,c,i)=>s+v[i]*c.reduce((sum,x,j)=>sum+x*v[j],0),0);
  const absolute=v.map(Math.abs),error=metric.error*Math.max(...absolute)*absolute.reduce((a,b)=>a+b,0);
  return Math.sqrt(Math.max(0,value)+error);
}

export function waterTraces(owners,point) {
  if(!Array.isArray(point) || point.length!==3 || !point.every(Number.isFinite))
    throw RangeError('Expected a finite three-dimensional water velocity probe.');
  return owners.filter(o=>o.water && o.shapes.some(s=>contains(s,point)));
}

export function pointError(owners,point,rmsBounds) {
  const wet=waterTraces(owners,point);
  if(!wet.length) return null;
  return Math.max(...wet.map(o=>{
    const rms=rmsBounds.get(o.id);
    return rms===0 ? 0 : rms*amplification(o,point);
  }));
}

export function probeLimits(owners,probes,tolerance) {
  if(!Array.isArray(probes)) throw RangeError('Expected an array of water velocity probes.');
  const limits=owners.map(()=>tolerance);
  for(const probe of probes) {
    if(!probe || !(Number.isFinite(probe.tolerance) && probe.tolerance>=0))
      throw RangeError('Expected a nonnegative finite velocity probe tolerance.');
    for(const o of waterTraces(owners,probe.point))
      limits[o.id]=Math.min(limits[o.id],probe.tolerance/amplification(o,probe.point));
  }
  return limits;
}

export function finerProbeBound(coarse,fine,point,rmsBounds) {
  const before=waterTraces(coarse,point);
  if(!before.length) return 0;
  const massNorm=Math.max(...before.map(o=>rmsBounds.get(o.id)*Math.sqrt(o.mass)));
  if(!massNorm) return 0;
  const after=waterTraces(fine,point);
  if(!after.length) return Infinity;
  return massNorm*Math.max(...after.map(o=>amplification(o,point)/Math.sqrt(o.mass)));
}

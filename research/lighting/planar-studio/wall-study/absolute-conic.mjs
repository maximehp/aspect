// Replace locally with a coupled, illuminated contact solution plus a smooth
// remote return. Full primary visibility remains evaluated independently.
import {compileIncidence,bindIncidence} from '../../../../src/optical-incidence.js';
import {conicFrame,conicFeatures} from './paired-conic.mjs';import {contactFlux} from './contact-flux.mjs';
// A sheet point at radial offset tR from the common ring sees the sphere
// horizon retreat by acos(R/|x-C|). The source/receiver fit uses this same
// geometric taper on both sides of the nonlocal transfer.
export function horizonGate(mu,height,angle){
 if(!angle)return 1;
 const t=height*(2*Math.sqrt((1-mu)*(1+mu))+height);
 return Math.max(0,1-t/((1+t)*Math.sin(angle)**2))**3;
}
function participation(z,law){
 if(!law)return 1;
 const r=Math.sqrt(z.height),h=r/(.11+r),p=(1+z.phase)/2,B=x=>[(1-x)**2,2*x*(1-x),x*x];
 const H=law.layout==='phase'?[1]:B(h),P=law.layout==='distance'?[1]:B(p);
 let sum=0,i=0;for(const a of H)for(const b of P)sum+=a*b*law.coeff[i++];return sum;
}
export function bindAbsoluteConic(P,w,position){
 if(!P.absoluteConics?.length)return null;
 const lamp=bindIncidence(compileIncidence(w.shapes),w.room.lightPosition),by=new Map();
 for(const q of P.absoluteConics)for(const id of [q.sphere,q.sheet]){if(!by.has(id))by.set(id,[]);by.get(id).push(q);}
 function evaluate(c,u,v,old){
  const models=by.get(c.owner);if(!models)return old??1;
  const [p,n]=position(w,c,u,v),total=[0,0,0];let weight=0,free=1;
  for(const q of models){const z=conicFrame(w,q,c.owner,p,n);if(!z)continue;const law=q.laws[z.side%2];if(!law)continue;
   const g=z.gate*law.gain*participation(z,law.participation)*horizonGate(q.mu,z.height,law.horizon)*(law.sourcePhase?z.phase*z.phase:1);if(!g||Math.abs(q.mu+(z.side%2?1:-1)*z.height)>=1)continue;
   free*=1-g;if(!old)continue;
   const side=z.side>=2?0:1,A=conicFeatures(z.az,z.height,z.phase,law.order),D=contactFlux(w,q,z,lamp).field[side],co=law.coeff[side];
   for(let k=0;k<3;k++){let v=D[k];for(let j=0;j<A.length;j++)v+=A[j]*co[j][k];total[k]+=g*v;}weight+=g;
  }
  if(!old)return free;return weight?old.map((v,k)=>v*free+(1-free)*total[k]/weight):old;
 }return evaluate;
}

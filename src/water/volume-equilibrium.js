// A nonnegative pressure is a dual witness for rest if every wet free face
// has zero head and each remaining face is supported. Its virtual work
// balances uniform gravity for any divergence-free velocity in the interior.
import { cross, dot, length, sub } from './geometry.js';
import { isExposed } from './volume-support.js';
import { factorSystem } from './section-linear.js';
import { addQ, exact, mulQ, subQ } from '../authored-scalar.js';

function headSign(g,x,y) {
  const terms=g.map((v,i)=>v*(x[i]-y[i])),value=terms.reduce((a,b)=>a+b,0);
  if(Math.abs(value)>8*Number.EPSILON*terms.reduce((s,v)=>s+Math.abs(v),0)) return Math.sign(value);
  if(g.every((v,i)=>v===0 || x[i]===y[i])) return 0;
  const sum=g.reduce((s,v,i)=>v ? addQ(s,mulQ(exact(v),subQ(exact(x[i]),exact(y[i])))) : s,exact(0));
  return sum.n>0n ? 1 : sum.n<0n ? -1 : 0;
}

export function equilibriumPressure(owners,topology,gravity) {
  const {parts,patches,contacts}=topology, magnitude=length(gravity);
  if(!magnitude || !contacts.length) return null;
  const pools=new Map();
  for(const p of parts) if(p.owner.water && !pools.has(p)) {
    const queue=[p], pool={density:p.owner.density,top:p.shape.vertices[0]};
    pools.set(p,pool);
    for(const q of queue) {
      if(q.owner.density!==pool.density) return null;
      for(const x of q.shape.vertices) if(headSign(gravity,x,pool.top)<0) pool.top=x;
      for(const other of q.adjacent) if(other.owner.water && !pools.has(other)) {
        pools.set(other,pool); queue.push(other);
      }
    }
  }
  // A wet boundary can transmit this pressure wherever occupied material
  // supports it. A solid receives only the integral on its wet patches.
  // Stationarity below decides whether that force and torque hold it still.
  for(const [p,pool] of pools) {
    const neighbors=p.adjacent;
    const faces=neighbors.flatMap(q=>q.shape.hull);
    const eps=p.shape.tolerance+Math.max(p.shape.tolerance,...neighbors.map(q=>q.shape.tolerance));
    for(const face of p.shape.hull) {
      if(face.points.every(x=>headSign(gravity,x,pool.top)===0)) continue;
      if(isExposed(face,faces,eps)) return null;
    }
  }

  // On a triangle the exact integral of affine head times the i-th
  // barycentric coordinate is area*(2*p_i+p_j+p_k)/12.
  const weights=new Float64Array(contacts.length);
  let offset=0;
  for(const {left,right,polygon} of patches) {
    const pool=pools.get(left) ?? pools.get(right);
    if(pool) {
      const head=polygon.map(x=>pool.density*dot(gravity,sub(x,pool.top)));
      const eps=magnitude*pool.density*(left.shape.tolerance+right.shape.tolerance);
      if(head.some(p=>p < -eps)) return null;
      for(let i=1;i+1<polygon.length;i++) {
        const ids=[0,i,i+1];
        const area=length(cross(sub(polygon[i],polygon[0]),sub(polygon[i+1],polygon[0])))/2;
        const sum=ids.reduce((s,k)=>s+Math.max(0,head[k]),0);
        for(const k of ids) weights[offset+k]+=area*(sum+Math.max(0,head[k]))/12;
      }
    }
    offset+=polygon.length;
  }
  // Remaining zero-area constraints carry zero hydrostatic traction.

  // Verify stationarity against the actual inertial and contact rows. A
  // residual in an available mode invalidates the witness even if all the
  // face coverage predicates succeeded.
  let dualError2=0,mobileMass=0;
  for(const o of owners) if(o.free) {
    const residual=o.modes.map((_,k)=>{
      const target=dot(o.inertia[k].slice(0,3),gravity);
      return target-contacts.reduce((s,c,i)=>s+c.row[o.offset+k]*weights[i],0);
    });
    const scale=o.mass*magnitude+contacts.reduce((s,c,i)=>s+((c.left===o.id || c.right===o.id) ? weights[i] : 0),0);
    if(residual.some(v=>Math.abs(v)>128*Number.EPSILON*scale)) return null;
    let correction;
    try { correction=factorSystem(o.inertia)(residual); }
    catch(error) { if(error instanceof RangeError) return null; throw error; }
    dualError2+=Math.max(0,residual.reduce((s,v,k)=>s+v*correction[k],0));
    mobileMass+=o.mass;
  }
  return {weights,dualError:Math.sqrt(dualError2),mobileMass};
}
